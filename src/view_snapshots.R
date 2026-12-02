# Interactive views use the same private source profile as scheduled jobs.
# Store the data and submitted controls together, since the next session's form
# may show a different variant, target or filter.
snapshot_store <- function(profile_dir, kind) {
  if (is.null(profile_dir) || !dir.exists(profile_dir)) return(NULL)
  file.path(profile_dir, "snapshots", kind)
}

snapshot_directory <- function(store, create = FALSE) {
  owner <- file.info(dirname(dirname(store)))$uid
  for (directory in c(dirname(store), store)) {
    link <- Sys.readlink(directory)
    if (!is.na(link) && nzchar(link)) stop("Snapshot directories cannot be symbolic links.")
    if (create && !dir.exists(directory))
      dir.create(directory, mode = "0700", showWarnings = FALSE)
    info <- file.info(directory)
    if (!isTRUE(info$isdir) || !identical(info$uid, owner) || bitwAnd(as.integer(info$mode), 63L) != 0L)
      stop("The private snapshot directory is unavailable.")
  }
  store
}

snapshot_save <- function(result, store, source_id, label, settings) {
  if (is.null(store)) return(result)
  tryCatch({
    snapshot_directory(store, create = TRUE)
    label <- substr(gsub("[^A-Za-z0-9_.-]", "_", label), 1L, 80L)
    prefix <- paste(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), label, sep = "_")
    destination <- tempfile(paste0(prefix, "_"), tmpdir = store, fileext = ".rds")
    tmp <- tempfile(".saving-", tmpdir = store)
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(list(schema = "regshiny-view-1", source_id = source_id, kind = basename(store),
      result = result, settings = settings), tmp)
    Sys.chmod(tmp, "0600")
    if (!file.link(tmp, destination)) stop("Cannot publish the snapshot.")
    attr(result, "snapshot_file") <- basename(destination)
    result
  }, error = function(e) {
    attr(result, "snapshot_error") <- conditionMessage(e)
    result
  })
}

snapshot_read <- function(store, name, source_id) {
  snapshot_directory(store)
  if (length(name) != 1L || is.na(name) ||
      !name %in% list.files(store, pattern = "^[A-Za-z0-9_.-]+\\.rds$")) stop("Choose a saved analysis.")
  file <- file.path(store, name)
  link <- Sys.readlink(file)
  if ((!is.na(link) && nzchar(link)) || !isTRUE(file_test("-f", file))) stop("Invalid snapshot file.")
  saved <- readRDS(file)
  if (!identical(saved$schema, "regshiny-view-1") || !identical(saved$kind, basename(store)) ||
      !identical(saved$source_id, source_id) || is.null(saved$result) || !is.list(saved$settings))
    stop("The saved analysis belongs to another profile or has an unsupported format.")
  saved
}

snapshot_controls <- function(input, output, session, store, source_id, task, active, restore) {
  if (is.null(store)) return(invisible(NULL))
  shiny::observeEvent(task$status(), {
    if (isTRUE(active()) && identical(task$status(), "success")) {
      error <- attr(task$result(), "snapshot_error")
      if (!is.null(error)) shiny::showNotification(paste("Interactive analysis could not be saved:", error),
        type = "error", duration = 15)
    }
  })
  output$workspace_history <- shiny::renderUI({
    shiny::req(active())
    state <- task$status()
    last <- if (identical(state, "success")) task$result()
    files <- if (!dir.exists(store)) character() else rev(sort(list.files(snapshot_directory(store), pattern = "^[A-Za-z0-9_.-]+\\.rds$")))
    if (!length(files) && is.null(attr(last, "snapshot_error"))) return(NULL)
    shiny::tagList(
      if (!is.null(attr(last, "snapshot_error"))) shiny::p(class = "text-danger",
        "Could not save the latest analysis: ", attr(last, "snapshot_error")),
      if (length(files)) shiny::tagList(
        shiny::selectInput(session$ns("saved_view"), "Saved interactive analyses in this workspace",
          choices = files, selected = files[[1L]]),
        shiny::actionButton(session$ns("restore_view"), "Open saved analysis")))
  })
  shiny::observeEvent(input$restore_view, {
    shiny::req(active())
    tryCatch(restore(snapshot_read(store, input$saved_view, source_id)),
      error = function(e) shiny::showNotification(conditionMessage(e), type = "error"))
  })
}
