# Copy settled history explicitly. Source directories, running jobs and frozen
# requests are never edited. Each published job is an independently usable unit.
workspace_regular_files <- function(paths, allow_missing = FALSE) {
  links <- Sys.readlink(paths)
  links[is.na(links)] <- ""
  valid <- !nzchar(links) & (file_test("-f", paths) | (allow_missing & !file.exists(paths)))
  if (anyNA(valid) || !all(valid)) stop("Workspace files must be regular files without symbolic links.")
  invisible(paths)
}

workspace_copy_file <- function(from, to) {
  workspace_regular_files(from)
  workspace_regular_files(to, allow_missing = TRUE)
  hash <- unname(tools::md5sum(from))
  if (file.exists(to)) {
    if (is.na(hash) || !identical(hash, unname(tools::md5sum(to)))) stop("Existing workspace file differs: ", basename(to))
    return(invisible(NULL))
  }
  tmp <- tempfile(".copy-", tmpdir = dirname(to))
  on.exit(unlink(tmp), add = TRUE)
  if (!file.copy(from, tmp, copy.mode = TRUE) || is.na(hash) ||
      !identical(hash, unname(tools::md5sum(tmp))) || !file.rename(tmp, to))
    stop("Could not copy and verify workspace file: ", basename(from))
}

workspace_copy_tree <- function(from, to) {
  link <- Sys.readlink(from)
  if ((!is.na(link) && nzchar(link)) || !dir.exists(from) || file.access(from, 5L) != 0L) stop("Cannot copy a linked or unreadable workspace directory.")
  if (!dir.exists(to) && !dir.create(to, mode = "0700")) stop("Cannot create private copy directory.")
  for (name in list.files(from, all.files = TRUE, no.. = TRUE)) {
    entry <- file.path(from, name)
    if (dir.exists(entry)) workspace_copy_tree(entry, file.path(to, name)) else workspace_copy_file(entry, file.path(to, name))
  }
}

workspace_recover_profile <- function(from, target, jobs, app_dir) {
  from <- data_source_private_dir(from)
  config <- readRDS(workspace_regular_files(file.path(from, "profile.rds")))
  id <- basename(from)
  if (!identical(config$schema, "regshiny-source-profile-v1") || !identical(config$id, id) ||
      !identical(config$owner_uid, data_source_uid())) stop("Previous profile identity is invalid.")
  to <- data_source_private_dir(file.path(target, "profiles", id), create = TRUE)
  lock <- data_source_lock(file.path(to, ".prepare.lock"), app_dir)
  on.exit(try(lock$kill(), silent = TRUE), add = TRUE)
  file_names <- basename(names(config$file_md5))
  source_manifests <- data_source_private_dir(file.path(from, "manifests"))
  if (!length(file_names) || anyDuplicated(file_names) || any(!grepl("^[A-Za-z0-9_.-]+[.](tsv|json|rds)$", file_names)) ||
      !identical(unname(tools::md5sum(workspace_regular_files(file.path(source_manifests, file_names)))), unname(config$file_md5)))
    stop("Previous manifest checksum mismatch. The original workspace is untouched.")
  saved <- file.path(to, "profile.rds")
  workspace_regular_files(saved, allow_missing = TRUE)
  manifest_dir <- data_source_private_dir(file.path(to, "manifests"), create = !file.exists(saved))
  if (file.exists(saved)) {
    workspace_regular_files(file.path(manifest_dir, file_names))
    existing <- readRDS(saved)
    if (!identical(existing$spec, config$spec) || !identical(existing$source_identity, config$source_identity) ||
        !identical(existing$id, id) || !identical(existing$owner_uid, config$owner_uid) ||
        !identical(unname(tools::md5sum(file.path(manifest_dir, file_names))), unname(config$file_md5)))
      stop("A different profile already uses this identifier in the destination.")
  } else {
    for (name in file_names) workspace_copy_file(file.path(from, "manifests", name), file.path(manifest_dir, name))
    names(config$file_md5) <- file.path(manifest_dir, file_names)
    for (field in c("vcf_manifest", "sample_manifest", "bam_choices"))
      config[[field]] <- file.path(manifest_dir, basename(config[[field]]))
    if (!nzchar(config$spec$annotation_db) && nzchar(config$annotation_db)) {
      index <- basename(dirname(config$annotation_db))
      if (!grepl("^gencode48-[0-9a-f]+$", index)) stop("Unrecognized private GENCODE index location.")
      config$annotation_db <- file.path(target, "resources", index, "annotation.sqlite")
    }
    data_source_private_dir(file.path(to, "jobs"), create = TRUE)
    data_source_atomic_rds(config, saved)
  }

  for (kind in c("single-bam", "wgs-preview")) {
    archived <- file.path(from, "snapshots", kind)
    if (!dir.exists(archived)) next
    data_source_private_dir(dirname(archived))
    data_source_private_dir(archived)
    snapshots <- data_source_private_dir(file.path(to, "snapshots"), create = TRUE)
    target_kind <- data_source_private_dir(file.path(snapshots, kind), create = TRUE)
    for (name in list.files(archived, pattern = "^[A-Za-z0-9_.-]+\\.rds$"))
      workspace_copy_file(file.path(archived, name), file.path(target_kind, name))
  }
  uid <- paste0("uid-", data_source_uid())
  source_jobs <- file.path(from, "jobs", uid)
  counts <- c(copied = 0L, existing = 0L, skipped = 0L)
  if (!dir.exists(source_jobs)) return(counts)
  data_source_private_dir(dirname(source_jobs))
  data_source_private_dir(source_jobs)
  data_source_private_dir(file.path(to, "jobs"))
  target_jobs <- data_source_private_dir(file.path(to, "jobs", uid), create = TRUE)
  for (run in list.files(source_jobs, pattern = "^run-[A-Za-z0-9_-]+$", full.names = TRUE)) {
    data_source_private_dir(run)
    state <- jobs$job_read_json(workspace_regular_files(file.path(run, "state.json"), allow_missing = TRUE))
    if (!isTRUE(state$result_ready) || !isTRUE(state$status %in% c("COMPLETE", "COMPLETE_WITH_FAILURES")) ||
        !isTRUE(state$accounting$failed == 0L) || !isTRUE(state$accounting$exit_status == 0L)) {
      counts["skipped"] <- counts["skipped"] + 1L
      next
    }
    files <- c("result.rds", "request.rds", "application_receipt.json")
    workspace_regular_files(file.path(run, files))
    if (!jobs$job_result_valid(run)) stop("Previous completed job failed its result checksum: ", basename(run))
    destination <- file.path(target_jobs, basename(run))
    if (dir.exists(destination)) {
      data_source_private_dir(destination)
      workspace_regular_files(file.path(destination, c(files, "state.json")))
      if (!jobs$job_result_valid(destination) || !identical(unname(tools::md5sum(file.path(run, files))),
          unname(tools::md5sum(file.path(destination, files))))) stop("Conflicting saved job: ", basename(run))
      counts["existing"] <- counts["existing"] + 1L
    } else {
      tmp <- tempfile(".recover-", tmpdir = target_jobs)
      tryCatch({
        workspace_copy_tree(run, tmp)
        if (!jobs$job_result_valid(tmp) || !file.rename(tmp, destination)) stop("Could not publish recovered job.")
      }, finally = unlink(tmp, recursive = TRUE))
      counts["copied"] <- counts["copied"] + 1L
    }
  }
  counts
}

data_source_recover_history <- function(previous, state_root, app_dir, progress = NULL) {
  old <- data_source_workspace_path(previous)
  if (!dir.exists(old)) stop("Previous output workspace does not exist.")
  from <- data_source_private_dir(file.path(normalizePath(old), paste0("uid-", data_source_uid())))
  target <- data_source_state_root(app_dir, state_root)
  if (identical(from, target) || startsWith(from, paste0(target, "/")) || startsWith(target, paste0(from, "/"))) stop("Open the destination workspace first, then enter the previous workspace as the source.")
  lock <- data_source_lock(file.path(target, ".recover-history.lock"), app_dir)
  on.exit(try(lock$kill(), silent = TRUE), add = TRUE)
  jobs <- new.env(parent = environment())
  sys.source(file.path(app_dir, "src", "variant_jobs.R"), envir = jobs)
  source_profiles <- data_source_private_dir(file.path(from, "profiles"))
  profiles <- list.files(source_profiles, pattern = "^(custom|fhs)-[0-9a-f]{20}$", full.names = TRUE)
  profiles <- profiles[file.exists(file.path(profiles, "profile.rds"))]
  if (!length(profiles)) stop("The previous workspace contains no published profiles for this account.")
  # Only complete, content-addressed SQLite files are reusable. An incomplete
  # builder directory is left in place. Standard preparation uses the same lock.
  source_resources <- data_source_private_dir(file.path(from, "resources"))
  for (dir in list.files(source_resources, pattern = "^gencode[0-9]+-[0-9a-f]+$", full.names = TRUE)) {
    data_source_private_dir(dir)
    source_db <- file.path(dir, "annotation.sqlite")
    if (!file.exists(source_db)) next
    dest <- data_source_private_dir(file.path(target, "resources", basename(dir)), create = TRUE)
    index_lock <- data_source_lock(file.path(dest, ".build.lock"), app_dir)
    tryCatch(workspace_copy_file(source_db, file.path(dest, "annotation.sqlite")), finally = try(index_lock$kill(), silent = TRUE))
  }
  counts <- c(copied = 0L, existing = 0L, skipped = 0L)
  for (i in seq_along(profiles)) {
    data_source_progress(progress, "COPYING", "Recovering history", sprintf("Profile %d of %d", i, length(profiles)))
    counts <- counts + workspace_recover_profile(profiles[i], target, jobs, app_dir)
  }
  sprintf("%d profile(s) available. Completed jobs copied: %d, already present: %d. Other jobs retained in the original workspace: %d.",
    length(profiles), counts["copied"], counts["existing"], counts["skipped"])
}
