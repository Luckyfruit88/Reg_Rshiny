# Variant sets use the same 1-based VCF and GENCODE contracts as the single-record view.
# input_row identifies every supplied row; variant_id identifies a resolved VCF record;
# run_id identifies a saved RNA analysis and is never collapsed across attempts.
batch_value <- function(x, default = NA_character_) if (length(x) == 1L) x else default

batch_table <- function(parts, empty = data.frame()) {
  parts <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, parts)
  if (!length(parts)) return(empty)
  fields <- unique(unlist(lapply(parts, names), use.names = FALSE))
  parts <- lapply(parts, function(x) {
    for (name in setdiff(fields, names(x))) x[[name]] <- NA
    x[, fields, drop = FALSE]
  })
  do.call(rbind, unname(parts))
}

batch_parse_input <- function(lines, build, parse_query, subset = "all", source_table = NULL) {
  if (is.null(source_table)) {
    lines <- sub("^\uFEFF", "", lines)
    lines <- lines[nzchar(trimws(lines)) & !startsWith(trimws(lines), "##")]
    if (!length(lines)) stop("Enter at least one variant.")
    header <- tolower(trimws(strsplit(sub("^#", "", lines[1L]), "[,\t]")[[1L]]))
  } else header <- tolower(names(source_table))
  chrom_names <- c("chrom", "chr", "chromosome")
  pos_names <- c("pos1", "pos", "position", "bp")
  key_names <- c("variant", "query", "variant_id", "variant_key", "snp")
  is_table <- !is.null(source_table) || any(header %in% c(key_names, chrom_names, "chrom_hg38", "chrom_hg38_normalized"))
  if (is_table) {
    if (!is.null(source_table)) {
      tab <- source_table
    } else {
      sep <- if (grepl("\t", lines[1L])) "\t" else ","
      lines[1L] <- sub("^#", "", lines[1L])
      tab <- utils::read.table(text = lines, sep = sep, header = TRUE, comment.char = "", quote = "\"",
        colClasses = "character", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())
    }
    if (!nrow(tab)) stop("The table has a header but no variant rows.")
    fields <- tolower(trimws(names(tab)))
    if (anyDuplicated(fields)) stop("Column names must be unique.")
    pick <- function(aliases) { i <- match(aliases, fields, nomatch = 0L); i <- i[i > 0L]; if (length(i)) tab[[i[1L]]] }
    normalized <- all(c("chrom_hg38_normalized","pos_hg38_normalized","ref_hg38_normalized","alt_hg38_normalized") %in% fields)
    native <- normalized || all(c("chrom_hg38","pos_b38","ea","nea") %in% fields)
    chrom <- pick(chrom_names); pos <- pick(pos_names); ref <- pick("ref"); alt <- pick("alt")
    if (native) {
      chrom <- if (normalized) pick("chrom_hg38_normalized") else pick("chrom_hg38")
      pos <- if (normalized) pick("pos_hg38_normalized") else pick("pos_b38")
      # This table declares bare GRCh38 chromosome names and GWAS effect /
      # non-effect alleles. VCF verification determines their genomic orientation.
      chrom <- sub("^chr", "", chrom); chrom[chrom == "MT"] <- "M"
      chrom[chrom %in% c(as.character(1:22),"X","Y","M")] <- paste0("chr",chrom[chrom %in% c(as.character(1:22),"X","Y","M")])
      ref <- if (normalized) pick("ref_hg38_normalized")
      alt <- if (normalized) pick("alt_hg38_normalized")
    }
    if (!is.null(chrom) && !is.null(pos)) {
      if (xor(is.null(ref), is.null(alt))) stop("Supply both REF and ALT columns or omit both.")
      query <- paste(chrom, pos, sep = ":")
      if (!is.null(ref)) {
        alleles <- nzchar(ref) | nzchar(alt)
        query[alleles] <- paste(chrom[alleles], pos[alleles], ref[alleles], alt[alleles], sep = ":")
      }
    } else {
      query <- pick(key_names)
      if (is.null(query)) stop("Use CHROM and POS columns or a variant column.")
    }
    declared <- if (native) pick("gencode_assembly") else pick(c("build", "assembly", "genome_build"))
    original_row <- seq_len(nrow(tab))
    keep <- rep(TRUE,nrow(tab))
    if (subset != "all") {
      if (!native || is.null(pick("has_splice_window_hit"))) stop("The GLGC source-window filter requires a GLGC table with has_splice_window_hit.")
      keep <- tolower(pick("has_splice_window_hit")) %in% c("true","1")
      if (subset == "source_snv") {
        allele1 <- if (normalized) ref else pick("ea"); allele2 <- if (normalized) alt else pick("nea")
        keep <- keep & grepl("^[ACGT]$",toupper(allele1)) & grepl("^[ACGT]$",toupper(allele2))
      }
    }
    effect <- if (native && !is.null(pick("ea"))) toupper(pick("ea"))[keep] else NA_character_
    non_effect <- if (native && !is.null(pick("nea"))) toupper(pick("nea"))[keep] else NA_character_
    src_release <- if (native && !is.null(pick("gencode_release"))) pick("gencode_release")[keep] else NA_character_
    inclusion <- if (normalized && !is.null(pick("canonical_universe_inclusion_status"))) pick("canonical_universe_inclusion_status")[keep] else NULL
    original_row <- original_row[keep]; query <- query[keep]; declared <- declared[keep]; tab <- tab[keep,,drop=FALSE]
  } else {
    query <- trimws(lines[!startsWith(trimws(lines), "#")])
    if (!length(query)) stop("Enter at least one variant.")
    tab <- data.frame(query = query, stringsAsFactors = FALSE)
    declared <- NULL; native <- normalized <- FALSE; inclusion <- NULL
    effect <- non_effect <- src_release <- NA_character_; original_row <- seq_along(query)
    if (subset != "all") stop("The source-window filter requires a GLGC table.")
  }
  if (!length(query)) stop("No input rows meet the selected source filter.")
  # Arbitrary table fields (e.g. credible set, PIP and trait) keep their input
  # row in a separate table; none are used to infer REF or ALT.
  rows <- data.frame(input_row = original_row, input_query = query, chrom = NA_character_,
    pos1 = NA_integer_, ref = NA_character_, alt = NA_character_, input_status = "VALID",
    input_note = "", source_effect_allele = effect, source_non_effect_allele = non_effect,
    source_gencode_release = src_release, input_build = if (length(declared)) declared else build,
    stringsAsFactors = FALSE)
  for (i in seq_along(query)) {
    q <- tryCatch(parse_query(query[i]), error = identity)
    if (inherits(q, "error")) {
      rows$input_status[i] <- "INVALID_INPUT"; rows$input_note[i] <- conditionMessage(q)
      if (grepl("^rs[0-9]+$", query[i], ignore.case = TRUE))
        rows$input_note[i] <- "Provide a GRCh38 coordinate or the GLGC source row for this rsID; the VCF index is keyed by position."
    } else {
      rows$chrom[i] <- q$chrom; rows$pos1[i] <- q$pos1
      rows$ref[i] <- batch_value(q$ref); rows$alt[i] <- batch_value(q$alt)
    }
  }
  if (native && !normalized) {
    invalid <- !grepl("^[ACGTN]+$",rows$source_effect_allele) | !grepl("^[ACGTN]+$",rows$source_non_effect_allele) |
      rows$source_effect_allele == rows$source_non_effect_allele
    rows$input_status[invalid] <- "INVALID_SOURCE_ALLELES"
  }
  if (!is.null(inclusion)) {
    excluded <- !(inclusion %in% "INCLUDED_CANONICAL_VARIANT")
    rows$input_status[excluded] <- "EXCLUDED_BY_SOURCE"
    rows$input_note[excluded] <- inclusion[excluded]
  }
  if (!is.null(declared)) {
    assembly <- if (native) sub("^GRCh38\\.p[0-9]+$", "GRCh38", declared) else declared
    mismatch <- !is.na(assembly) & nzchar(assembly) & assembly != build
    rows$input_status[mismatch] <- "BUILD_MISMATCH"
    rows$input_note[mismatch] <- paste("Input assembly:", declared[mismatch])
  }
  names(tab) <- paste0("source_", names(tab))
  list(rows = rows, source = cbind(input_row = original_row, tab))
}

batch_resolve_records <- function(rows, resources, backend) {
  rows$vcf_status <- ifelse(rows$input_status == "VALID", "VCF_UNAVAILABLE", "NOT_QUERIED")
  rows$variant_id <- rows$rs_id <- rows$vcf_filter <- rows$candidates <- NA_character_
  rows$vcf_note <- ""
  rows$effect_allele_literal_match <- rows$strand_alignment <- NA_character_
  usable <- rows$input_status == "VALID"
  if (!any(usable) || inherits(resources, "error") || is.null(resources)) return(rows)
  backend$variant_check_resources(resources)
  for (chrom in unique(rows$chrom[usable])) {
    indices <- which(usable & rows$chrom == chrom)
    registry <- resources$vcf_registry
    # GLGC has its own documented bare chromosome convention. Only its rows
    # may use an unambiguous alternate spelling in the configured VCF manifest.
    vcf_chrom <- chrom
    if (all(!is.na(rows$source_effect_allele[indices]))) {
      candidates <- unique(c(chrom,sub("^chr","",chrom),if (chrom=="chrM") "MT"))
      match_contigs <- intersect(candidates, registry$chrom)
      if (length(match_contigs) > 1L) {
        rows$vcf_status[indices] <- "AMBIGUOUS_CONTIG"; next
      }
      if (length(match_contigs)) vcf_chrom <- match_contigs
    }
    vcf <- registry$vcf[registry$chrom == vcf_chrom]
    if (length(vcf) != 1L) { rows$vcf_status[indices] <- "CONTIG_UNCONFIGURED"; next }
    found <- tryCatch({
      info <- backend$variant_vcf_info(vcf, vcf_chrom)
      pos <- sort(unique(rows$pos1[indices]))
      regions <- tempfile("regshiny-regions-", fileext = ".tsv")
      on.exit(unlink(regions), add = TRUE)
      utils::write.table(data.frame(vcf_chrom, pos, pos), regions, sep = "\t", quote = FALSE,
                         col.names = FALSE, row.names = FALSE)
      x <- backend$variant_run(c("query", "--regions-overlap", "0", "-R", regions,
        "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%FILTER\n", vcf), timeout = 180)
      records <- if (nzchar(x$text)) utils::read.delim(text = x$text, header = FALSE, quote = "",
        colClasses = "character", col.names = c("chrom", "pos1", "id", "ref", "alt", "filter")) else
        data.frame(chrom = character(), pos1 = character(), id = character(), ref = character(),
                   alt = character(), filter = character())
      if (!identical(info$state, backend$variant_file_state(info$state$path)))
        stop("VCF or index changed during the query.")
      records[records$chrom == vcf_chrom, , drop = FALSE]
    }, error = identity)
    if (inherits(found, "error")) {
      rows$vcf_status[indices] <- "VCF_ERROR"; rows$vcf_note[indices] <- conditionMessage(found); next
    }
    keys <- paste(found$chrom, found$pos1, found$ref, found$alt, sep = ":")
    positions <- split(seq_len(nrow(found)), found$pos1)
    for (i in indices) {
      hits <- positions[[as.character(rows$pos1[i])]]
      if (!is.na(rows$ref[i])) hits <- hits[found$ref[hits] == rows$ref[i] & found$alt[hits] == rows$alt[i]]
      ea <- rows$source_effect_allele[i]; nea <- rows$source_non_effect_allele[i]
      if (!is.na(ea) && is.na(rows$ref[i])) hits <- hits[(found$ref[hits] == ea & found$alt[hits] == nea) |
                                    (found$ref[hits] == nea & found$alt[hits] == ea)]
      rows$vcf_status[i] <- if (!length(hits)) "NO_EXACT_RECORD" else if (length(hits) == 1L) "RESOLVED" else "AMBIGUOUS"
      if (length(hits) == 1L) {
        rows$variant_id[i] <- keys[hits]; rows$rs_id[i] <- found$id[hits]; rows$vcf_filter[i] <- found$filter[hits]
        if (!is.na(ea)) {
          rows$effect_allele_literal_match[i] <- if (ea == found$alt[hits]) "ALT" else if (ea == found$ref[hits]) "REF" else "NO_LITERAL_MATCH"
          palindromic <- paste(sort(c(ea,nea)),collapse="") %in% c("AT","CG")
          rows$strand_alignment[i] <- if (palindromic) "PALINDROMIC_UNRESOLVED" else "SOURCE_STRAND_UNVERIFIED"
        }
      } else if (length(hits)) rows$candidates[i] <- paste(keys[hits], collapse = ";")
    }
  }
  backend$variant_check_resources(resources)
  rows
}

batch_sites <- function(rows, annotation, build, window, app_dir) {
  out <- data.frame(chrom = character(), pos1 = integer(), gene_id = character(), gene_name = character(),
    transcript_id = character(), strand = character(), intron_number = integer(), intron_start1 = integer(),
    intron_end1 = integer(), site_type = character(), site_pos1 = integer(), distance_bp = integer())
  rows$annotation_status <- ifelse(rows$input_status == "VALID", "UNAVAILABLE", "NOT_QUERIED")
  rows$annotation_note <- ""
  good <- rows$input_status == "VALID"
  rows$site_count <- NA_integer_; rows$genes <- NA_character_; rows$nearest_site_bp <- NA_integer_
  note <- NULL
  if (inherits(annotation, "error")) note <- conditionMessage(annotation)
  if (!is.null(annotation) && !inherits(annotation, "error") && !identical(build, annotation$build))
    note <- "Different annotation and input assemblies"
  if (is.null(annotation) || !is.null(note)) {
    rows$annotation_note[good] <- batch_value(note, "No active annotation index")
    return(list(rows = rows, sites = out))
  }
  supported <- good & rows$chrom %in% annotation$metadata$contigs
  rows$annotation_status[good & !supported] <- "UNKNOWN_CONTIG"
  if (!any(supported)) return(list(rows = rows, sites = out))
  positions <- unique(rows[supported, c("chrom", "pos1")])
  variant_path <- tempfile(fileext = ".tsv"); result_path <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(variant_path, result_path)))
  utils::write.table(positions, variant_path, sep = "\t", quote = FALSE, row.names = FALSE)
  attempt <- tryCatch({
    state <- function() { s <- file.info(annotation$db); list(path=annotation$db, size_bytes=unname(s$size), mtime=as.numeric(s$mtime)) }
    if (!identical(state(), annotation$source_state)) stop("GENCODE index changed since dataset preparation.")
    python <- Sys.getenv("REGSHINY_PYTHON", ""); if (!nzchar(python)) python <- Sys.which("python3")
    processx::run(python, c(file.path(app_dir, "scripts", "batch_splice_windows.py"), "--db", annotation$db,
      "--build", build, "--release", annotation$release, "--window", as.character(window),
      "--queries", variant_path, "--output", result_path), timeout = 900)
    if (!identical(state(), annotation$source_state)) stop("GENCODE index changed during analysis.")
    utils::read.delim(result_path, quote = "", colClasses = c("character","integer",rep("character",4),
      rep("integer",3),"character","integer","integer"), na.strings = character())
  }, error=identity)
  if (inherits(attempt,"error")) {
    rows$annotation_status[supported] <- "ANNOTATION_ERROR"
    rows$annotation_note[supported] <- conditionMessage(attempt)
    return(list(rows = rows, sites = out))
  }
  out <- attempt
  by_pos <- split(seq_len(nrow(out)), paste(out$chrom, out$pos1, sep = ":"))
  for (i in which(supported)) {
    k <- by_pos[[paste(rows$chrom[i], rows$pos1[i], sep = ":")]]
    rows$site_count[i] <- if (length(k)) length(unique(paste(out$site_type[k], out$strand[k], out$site_pos1[k], sep = ":"))) else 0L
    rows$annotation_status[i] <- if (length(k)) "SITES_FOUND" else "NO_SITE_IN_WINDOW"
    if (length(k)) {
      rows$genes[i] <- paste(sort(unique(out$gene_name[k])), collapse = ";")
      rows$nearest_site_bp[i] <- min(out$distance_bp[k])
    }
  }
  list(rows = rows, sites = out)
}

batch_saved_evidence <- function(rows, bundle, api, models) {
  rows$saved_runs <- NA_integer_; rows$ready_runs <- NA_integer_
  rows$rna_status <- "UNRESOLVED_VARIANT"
  tables <- list(jobs = list(), groups = list(), junctions = list(), bases = list(),
                 junction_model = list(), bin_model = list())
  requested <- rows$variant_id
  requested[rows$vcf_status != "RESOLVED"] <- NA_character_
  index <- tryCatch(api$list_variant_job_statuses(bundle$job_root), error = identity)
  if (inherits(index, "error")) {
    rows$rna_status[!is.na(requested)] <- "JOB_INDEX_UNAVAILABLE"
    return(c(list(rows = rows, job_index_note = conditionMessage(index)), lapply(tables, batch_table)))
  }
  # A profile-specific root can also contain results predating source IDs.
  # Validate those against the manifest fingerprints before using any result.
  legacy <- is.na(index$source_id) | index$source_id == ""
  index <- index[(index$source_id %in% bundle$id | legacy) & index$variant %in% requested, , drop = FALSE]
  scalar <- function(x) as.character(batch_value(x))
  for (j in seq_len(nrow(index))) {
    job <- index[j, ]; run <- basename(job$job_dir)
    old_job <- is.na(job$source_id) || !nzchar(job$source_id)
    job_row <- data.frame(run_id = run, variant_id = job$variant, batch = job$batch, status = job$status,
      data_state = if (old_job) "SOURCE_UNVERIFIED" else "RESULT_PENDING", completed = job$completed,
      successful = job$success, failed = job$failed, start1 = NA_integer_, end1 = NA_integer_,
      bin_gencode_release = NA_character_, analysis_parameters = NA_character_, model_note = "", stringsAsFactors = FALSE)
    if (isTRUE(job$result_ready)) {
      tryCatch({
        r <- api$load_variant_job_result(job$job_dir, bundle$job_root)
        v <- r$variant; cfg <- r$provenance$config
        if (!identical(paste(v$chrom, v$pos1, v$ref, v$alt, sep = ":"), as.character(job$variant)) ||
            !identical(as.character(v$build), as.character(bundle$variant_resources$build)))
          stop("Saved allele or assembly differs from the active record.")
        if (old_job) {
          fields <- c("vcf_manifest_md5", "sample_manifest_md5")
          if (!all(vapply(fields, function(k) {
            value <- r$provenance[[k]]
            length(value) == 1L && identical(value, bundle$variant_resources$provenance[[k]])
          }, logical(1)))) stop("Legacy job lacks matching dataset manifest fingerprints.")
        }
        job_row$data_state <- "READ"
        job_row$start1 <- batch_value(cfg$start1, NA_integer_)
        job_row$end1 <- batch_value(cfg$end1, NA_integer_)
        bin <- r$bin_ratio
        if (!is.null(bin) && !isTRUE(bin$disabled) && NROW(bin$sites))
          job_row$bin_gencode_release <- scalar(bin$annotation_release)
        settings <- cfg[intersect(c("chrom","start1","end1","mapq","baseq","anchor","min_intron","max_intron",
          "strand_mode","exclude_duplicates","nh1_only","source_fingerprint","min_mapq","min_baseq"), names(cfg))]
        settings$bin_settings <- if (!is.null(bin)) bin[setdiff(names(bin), "sites")]
        job_row$analysis_parameters <- as.character(jsonlite::toJSON(settings, auto_unbox = TRUE, na = "null"))
        tag <- function(x) {
          if (!is.data.frame(x) || !nrow(x)) return(NULL)
          data.frame(run_id = run, variant_id = job$variant, x, check.names = FALSE, stringsAsFactors = FALSE)
        }
        tables$groups[[run]] <- tag(r$group_summary)
        tables$junctions[[run]] <- tag(r$junctions)
        tables$bases[[run]] <- tag(r$rna_bases)
        if (models) {
          model_funcs <- list(junction_model = api$variant_genotype_association, bin_model = api$variant_bin_ratio_association)
          for (name in names(model_funcs)) {
            fit <- tryCatch(model_funcs[[name]](r), error = identity)
            if (inherits(fit, "error")) {
              job_row$model_note <- trimws(paste(job_row$model_note, name, conditionMessage(fit)))
            } else {
              job_row[[paste0(name, "_fitted")]] <- sum(fit$status == "OK", na.rm = TRUE)
              tables[[name]][[run]] <- tag(fit)
            }
          }
        }
      }, error = function(e) {
        job_row$data_state <<- "RESULT_ERROR"; job_row$model_note <<- conditionMessage(e)
      })
    }
    tables$jobs[[run]] <- job_row
  }
  tables <- lapply(tables, batch_table)
  for (i in which(!is.na(requested))) {
    hits <- which(tables$jobs$variant_id == requested[i])
    read <- sum(tables$jobs$data_state[hits] == "READ")
    rows$saved_runs[i] <- length(hits); rows$ready_runs[i] <- read
    rows$rna_status[i] <- if (!length(hits)) "NO_SAVED_JOB" else if (read == length(hits)) "AVAILABLE" else if (read) "PARTIAL" else "SEE_JOBS"
  }
  c(list(rows = rows, job_index_note = ""), tables)
}

batch_files <- function() c("variants","source_rows","sites","jobs","groups","junctions","bases","junction_model","bin_model")

batch_run <- function(lines, bundle, annotation, build, window, models, app_dir, subset = "all", previous = NULL) {
  api <- new.env(parent = globalenv())
  for (file in c("backend.R","variant_backend.R","variant_jobs.R"))
    sys.source(file.path(app_dir, "src", file), envir = api)
  if (!is.null(previous)) {
    frozen <- batch_check_snapshot(previous, bundle, paste0(batch_files(), ".tsv"))
    build <- frozen$build; window <- frozen$window_bp; subset <- frozen$source_filter
    old_release <- frozen$gencode_release
    if (length(old_release) && !is.na(old_release)) {
      if (inherits(annotation,"error") || !identical(annotation$release,old_release))
        stop("Select the saved GENCODE release (v",old_release,") before refreshing.")
      if (!is.null(frozen$annotation_sha256) && !identical(annotation$metadata$source_sha256,frozen$annotation_sha256))
        stop("The active annotation checksum differs from the saved comparison.")
    } else annotation <- simpleError("The original comparison had no active GENCODE index.")
    raw <- batch_read_result(previous, "source_rows", bundle)
    original_ids <- as.integer(raw$input_row)
    if (anyNA(original_ids) || anyDuplicated(original_ids) || any(original_ids < 1L)) stop("Invalid saved source row identifiers.")
    raw$input_row <- NULL; names(raw) <- sub("^source_", "", names(raw))
    parsed <- batch_parse_input(NULL, build, api$parse_variant_query, source_table = raw)
    parsed$rows$input_row <- original_ids; parsed$source$input_row <- original_ids
    if (is.null(models)) models <- isTRUE(frozen$models_included)
  } else {
    parsed <- batch_parse_input(lines, build, api$parse_variant_query, subset)
  }
  window <- api$int_scalar(window, "Splice-site window (bp)", 0, 125000)
  if (!identical(build, bundle$variant_resources$build)) stop("Input assembly must match the active dataset.")
  rows <- batch_resolve_records(parsed$rows, bundle$variant_resources, api)
  a <- batch_sites(rows, annotation, build, window, app_dir)
  saved <- batch_saved_evidence(a$rows, bundle, api, models)
  tables <- c(list(variants = saved$rows, source_rows = parsed$source, sites = a$sites),
    saved[setdiff(names(saved), c("rows","job_index_note"))])
  release <- if (inherits(annotation,"error")) NA_character_ else batch_value(annotation$release)
  tables$variants$build <- build; tables$variants$gencode_release <- release; tables$variants$window_bp <- window
  base <- file.path(bundle$profile_dir, "comparisons")
  if (batch_linked(base) || batch_linked(bundle$profile_dir)) stop("Comparison directories must not be symbolic links.")
  if (!dir.exists(base) && !dir.create(base, mode = "0700") && !dir.exists(base)) stop("Cannot create comparison directory.")
  staging <- tempfile(".partial-", tmpdir = base)
  if (!dir.create(staging, mode = "0700")) stop("Cannot create a private comparison directory.")
  on.exit(unlink(staging, recursive = TRUE))
  meta <- list(schema = "regshiny-batch-comparison-v1", dataset = bundle$id, build = build,
    gencode_release = release, annotation_sha256 = if (!inherits(annotation,"error")) annotation$metadata$source_sha256,
    window_bp = window, annotation_coordinates = "1-based inclusive first or last intronic base",
    refreshed_from = if (!is.null(previous)) basename(previous), source_filter = subset, models_included = models, model_scope = "BH within each run and model; no cross-variant correction",
    allele_matching = "EA and NEA are compared as supplied strings; strand and effect direction are not harmonized. No sign changes are applied.",
    model_code_md5 = unname(tools::md5sum(file.path(app_dir,"src","variant_backend.R"))),
    job_index_note = saved$job_index_note, created_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
  for (name in batch_files()) {
    tab <- tables[[name]]
    if (!ncol(tab)) tab <- data.frame(run_id = character(), variant_id = character())
    utils::write.table(tab, file.path(staging, paste0(name, ".tsv")), sep = "\t", row.names = FALSE,
      quote = TRUE, qmethod = "double", na = "NA", fileEncoding = "UTF-8")
  }
  filenames <- paste0(batch_files(), ".tsv")
  meta$files <- as.list(stats::setNames(unname(tools::md5sum(file.path(staging,filenames))),filenames))
  jsonlite::write_json(meta, file.path(staging, "metadata.json"), pretty = TRUE, auto_unbox = TRUE, na = "null")
  path <- tempfile(paste0("comparison-", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz="UTC"), "-"), tmpdir = base)
  if (!file.rename(staging, path)) stop("Could not publish comparison.")
  path
}

batch_linked <- function(path) {
  target <- Sys.readlink(path)
  !is.na(target) & nzchar(target)
}

batch_check_snapshot <- function(path, bundle = NULL, verify = character()) {
  base <- dirname(path)
  if (length(path) != 1L || !grepl("^comparison-[0-9TZ]+-[a-zA-Z0-9]+$", basename(path)) ||
      !dir.exists(path) || any(batch_linked(c(path, base, dirname(base))))) stop("Invalid comparison directory.")
  if (!is.null(bundle) && !identical(normalizePath(base),normalizePath(file.path(bundle$profile_dir,"comparisons"))))
    stop("Comparison is outside the active dataset.")
  tables <- paste0(batch_files(), ".tsv")
  files <- file.path(path,c("metadata.json",tables))
  if (any(batch_linked(files)) || !all(file_test("-f",files))) stop("Comparison contains linked or missing files.")
  meta <- jsonlite::read_json(files[1L],simplifyVector=TRUE)
  if (!identical(meta$schema,"regshiny-batch-comparison-v1") ||
      length(meta$dataset) != 1L || !setequal(names(meta$files),tables) ||
      (!is.null(bundle) && !identical(meta$dataset,bundle$id))) stop("Invalid comparison receipt or dataset.")
  if (length(verify)) {
    expected <- unname(unlist(meta$files[verify],use.names=FALSE))
    actual <- unname(tools::md5sum(file.path(path, verify)))
    if (!all(verify %in% tables) || !identical(actual,expected)) stop("Comparison content differs from its receipt.")
  }
  invisible(meta)
}

batch_saved_paths <- function(bundle) {
  if (is.null(bundle$profile_dir)) return(character())
  base <- file.path(bundle$profile_dir,"comparisons")
  if (!dir.exists(base) || batch_linked(base) || batch_linked(bundle$profile_dir)) return(character())
  dirs <- list.dirs(base, recursive = FALSE, full.names = TRUE)
  ok <- vapply(dirs,function(path) tryCatch({ batch_check_snapshot(path,bundle); TRUE }, error=function(e) FALSE),logical(1))
  sort(dirs[ok], decreasing = TRUE)
}

batch_read_result <- function(path, name, bundle = NULL) {
  if (!name %in% batch_files()) stop("Unknown comparison table.")
  batch_check_snapshot(path,bundle,paste0(name,".tsv"))
  utils::read.delim(file.path(path, paste0(name, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE,
    colClasses = if (name == "source_rows") "character" else NA, na.strings = if (name == "source_rows") character() else "NA")
}

batch_ready_queries <- function(rows) {
  unique(rows$variant_id[rows$vcf_status == "RESOLVED" & rows$rna_status == "NO_SAVED_JOB" & !is.na(rows$variant_id)])
}

batch_compare_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(shiny::h3("Compare variant sets"),
    shiny::p("Compare a credible set against splice boundaries and saved RNA results. Each input row keeps its original order."),
    shiny::fluidRow(
      shiny::column(7,
        shiny::radioButtons(ns("mode"), "Variant input", c("Paste"="paste", "Upload"="upload", "SCC file"="scc"), inline=TRUE),
        shiny::uiOutput(ns("input_ui")),
        shiny::selectInput(ns("subset"), "Input rows", c("All supplied rows"="all",
          "GLGC source splice-window hits"="source", "GLGC source splice-window hits · SNPs only"="source_snv")),
        shiny::helpText("Use one CHROM:POS or CHROM:POS:REF:ALT per line, or a TSV/CSV with chrom, pos and optional ref and alt. GLGC tables can use normalized GRCh38 variant fields or chrom_hg38, pos_b38, nea and ea. Include build when available. Coordinates are 1-based.")),
      shiny::column(5, shiny::uiOutput(ns("context")),
        shiny::selectInput(ns("build"), "Input assembly", c("GRCh38","GRCh37")),
        shiny::numericInput(ns("window"), "Distance from annotated splice boundary (± bp)", 50, min=0, max=125000, step=1),
        shiny::checkboxInput(ns("models"), "Include dosage models for verified saved runs (slower)", FALSE))),
    # Shiny debounces text input. Flush the focused list/path before the task
    # button event so an immediate paste-and-click submits the visible value.
    bslib::input_task_button(ns("compare"), "Compare variants",
      `data-text`=ns("text"), `data-path`=ns("path"),
      onclick="for (const id of [this.dataset.text, this.dataset.path]) { const field = document.getElementById(id); if (field) Shiny.setInputValue(id, field.value, {priority:'event'}); }"),
    shiny::uiOutput(ns("status"), role="status", `aria-live`="polite"),
    shiny::tags$details(shiny::tags$summary("Reopen a saved comparison"), shiny::selectInput(ns("saved"), "Saved comparisons", character()),
      shiny::actionButton(ns("refresh"), "Refresh list"), shiny::actionButton(ns("open"), "Open comparison")),
    shiny::uiOutput(ns("results")))
}

batch_compare_server <- function(id, bundle, annotation, job_api = NULL,
                                 is_active = shiny::reactive(TRUE), on_queue = NULL, on_record = NULL) {
  app_dir <- normalizePath(".", mustWork = TRUE)
  shiny::moduleServer(id, function(input, output, session) {
    current <- shiny::reactiveVal(NULL); problem <- shiny::reactiveVal(NULL)
    generation <- shiny::reactiveVal(0L)
    get_bundle <- shiny::reactive({ if (is.function(bundle)) bundle() else bundle })
    get_annotation <- shiny::reactive({ if (is.function(annotation)) annotation() else annotation })
    update_paths <- function(chosen=NULL) {
      paths <- batch_saved_paths(get_bundle())
      shiny::updateSelectInput(session, "saved", choices = stats::setNames(paths,basename(paths)), selected = chosen)
    }
    profile <- shiny::reactive(list(id=get_bundle()$id, directory=get_bundle()$profile_dir))
    shiny::observeEvent(profile(), {
      generation(generation()+1L); current(NULL); problem(NULL); update_paths()
    }, ignoreNULL=FALSE)
    shiny::observeEvent(input$refresh, update_paths())
    output$context <- shiny::renderUI({
      b <- get_bundle(); a <- get_annotation()
      shiny::tags$p(if (is.null(b$profile_dir)) "Connect a WGS dataset in Data sources." else
        paste(b$label, "·", if (inherits(a,"error") || is.null(a$release)) "GENCODE unavailable" else paste("GENCODE v",a$release,sep="")))
    })
    output$input_ui <- shiny::renderUI({
      switch(input$mode, paste = shiny::textAreaInput(session$ns("text"), "Variant list", rows=4,
          placeholder="chr1:1000:A:G\nchr2:2000:C:T"),
        upload = shiny::fileInput(session$ns("upload"), "Variant list file", accept=c(".txt",".tsv",".csv",".gz")),
        scc = shiny::textInput(session$ns("path"), "Variant list on this server", placeholder="/project/.../variants.tsv.gz"))
    })
    launch_generation <- shiny::reactiveVal(NULL)
    task <- shiny::ExtendedTask$new(function(lines, b, a, build, window, models, root, subset, previous = NULL) {
      promises::future_promise({
        worker <- new.env(parent=globalenv()); sys.source(file.path(root, "src", "batch_compare.R"), worker)
        worker$batch_run(lines, b, a, build, window, models, root, subset, previous)
      }, seed=TRUE)
    }) |> bslib::bind_task_button("compare")
    shiny::observeEvent(input$compare, {
      problem(NULL)
      tryCatch({
        b <- get_bundle()
        if (is.null(b$profile_dir) || inherits(b$variant_resources,"error")) stop("Connect a WGS dataset in Data sources.")
        if (identical(task$status(),"running")) stop("A comparison is running.")
        if (identical(input$mode, "paste")) {
          lines <- strsplit(batch_value(input$text,""), "\n", fixed=TRUE)[[1L]]
        } else {
          path <- if (identical(input$mode, "upload")) input$upload$datapath else path.expand(input$path)
          if (length(path) != 1L || !file_test("-f", path)) stop("Select a readable variant list file.")
          filename <- if (identical(input$mode,"upload")) input$upload$name else path
          if (!grepl("\\.(txt|tsv|csv|list)(\\.gz)?$", filename, ignore.case=TRUE)) stop("Choose a TXT, LIST, TSV or CSV variant list (optionally gzipped).")
          con <- if (grepl("\\.gz$",filename,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
          on.exit(close(con)); lines <- readLines(con,warn=FALSE)
        }
        launch_generation(generation()); current(NULL)
        task$invoke(lines,b,get_annotation(),input$build,input$window,isTRUE(input$models),app_dir,batch_value(input$subset,"all"))
      }, error=function(e) {
        problem(conditionMessage(e)); bslib::update_task_button("compare",state="ready",session=session)
      })
    })
    shiny::observeEvent(task$status(), {
      if (!identical(launch_generation(),generation())) return()
      if (identical(task$status(),"success")) {
        path <- task$result(); current(path); problem(NULL); update_paths(path)
      } else if (identical(task$status(),"error")) {
        problem(tryCatch(task$result(),error=conditionMessage))
      }
    })
    shiny::observeEvent(input$open, {
      tryCatch({
        if (length(input$saved) != 1L || !input$saved %in% batch_saved_paths(get_bundle())) stop("Select a complete comparison in this dataset.")
        batch_check_snapshot(input$saved,get_bundle(),paste0(batch_files(),".tsv"))
        current(input$saved); problem(NULL)
      }, error=function(e) { current(NULL); problem(conditionMessage(e)) })
    })
    shiny::observeEvent(input$refresh_evidence, {
      shiny::req(current(), is_active())
      tryCatch({
        if (identical(task$status(),"running")) stop("A comparison is already running.")
        b <- get_bundle(); old <- current()
        if (is.null(b$profile_dir) || inherits(b$variant_resources,"error")) stop("Connect the original WGS dataset.")
        problem(NULL); launch_generation(generation())
        task$invoke(NULL,b,get_annotation(),NULL,NULL,isTRUE(input$refresh_models),app_dir,NULL,old)
      }, error=function(e) problem(conditionMessage(e)))
    })
    output$status <- shiny::renderUI({
      if (!is.null(problem())) shiny::div(class="alert alert-warning", problem()) else
        if (identical(task$status(),"running")) shiny::p("Comparing variants. A complete snapshot will be saved in the selected workspace.")
    })
    result_rows <- shiny::reactive(batch_read_result(shiny::req(current()), "variants", get_bundle()))
    queue <- shiny::reactive(batch_ready_queries(result_rows()))
    output$results <- shiny::renderUI({
      shiny::req(current()); x <- result_rows(); meta <- batch_check_snapshot(current(),get_bundle())
      shiny::tagList(shiny::h4("Comparison results"), shiny::p(nrow(x)," input rows · ",
        length(unique(stats::na.omit(x$variant_id)))," resolved VCF records · ",
        sum(x$ready_runs > 0,na.rm=TRUE)," rows with saved RNA results"),
        shiny::p("Snapshot ",shiny::code(basename(current()))," · GENCODE ",batch_value(x$gencode_release[1L])," · ±",x$window_bp[1L]," bp"),
        shiny::tags$details(shiny::tags$summary("Update this comparison after jobs finish"),
          shiny::checkboxInput(session$ns("refresh_models"), "Include dosage models in the refreshed snapshot", isTRUE(meta$models_included)),
          shiny::actionButton(session$ns("refresh_evidence"), "Refresh evidence"),
          shiny::helpText("Reads the original rows with the saved assembly, annotation and window, then saves a new snapshot.")),
        shiny::selectInput(session$ns("table"), "View", c("Variant summary"="variants","Input fields"="source_rows",
          "Transcript splice boundaries"="sites","Saved runs and settings"="jobs","Genotype groups"="groups",
          "Observed junctions"="junctions","RNA bases"="bases","Junction dosage model"="junction_model","Bin dosage model"="bin_model")),
        DT::DTOutput(session$ns("grid")),
        shiny::div(class="regshiny-actions",
          if (is.function(on_record)) shiny::actionButton(session$ns("record"),"Open selected variant details"),
          shiny::downloadButton(session$ns("download"),"Variant summary TSV"),
          shiny::downloadButton(session$ns("archive"),"All comparison tables (.zip)"),
          if (is.function(on_queue) && length(queue())) shiny::actionButton(session$ns("queue"),
            paste("Review",length(queue()),"missing variants in Jobs"))),
        shiny::helpText("Splice sites use the first/last intronic base. GLGC effect-allele labels are literal matches with unverified strand. Saved runs keep their own windows and filters. Dosage-model q-values apply within each saved run and model. All downloads contain the complete snapshot."))
    })
    output$grid <- DT::renderDT({
      shiny::req(current(), input$table)
      d <- if (input$table == "variants") result_rows() else batch_read_result(current(),input$table,get_bundle())
      if (identical(input$table, "variants")) {
        shown <- c("input_row","input_query","variant_id","vcf_status","genes","site_count","nearest_site_bp",
                   "annotation_status","rna_status","ready_runs","saved_runs","input_note","vcf_note","annotation_note")
        d <- d[, shown, drop=FALSE]
      }
      DT::datatable(d, rownames=FALSE, filter="top",
        selection=if (identical(input$table, "variants") && is.function(on_record)) "single" else "none",
        options=list(pageLength=15, scrollX=TRUE))
    }, server=TRUE)
    shiny::observeEvent(input$record, {
      shiny::req(is_active(), is.function(on_record))
      # DT's server-side rows_selected contains source indices after filtering/sorting.
      i <- input$grid_rows_selected; rows <- result_rows()
      if (!identical(input$table, "variants") || length(i) != 1L || !i %in% seq_len(nrow(rows)) ||
          !identical(rows$vcf_status[i], "RESOLVED")) {
        shiny::showNotification("Select one resolved row in Variant summary.", type="message")
        return()
      }
      on_record(rows$variant_id[i])
    })
    shiny::observeEvent(input$queue, {
      shiny::req(is_active(), is.function(on_queue), length(queue()) > 0)
      on_queue(queue())
    })
    output$download <- shiny::downloadHandler(function() paste0(basename(shiny::req(current())), "-variants.tsv"),
      function(file) {
        path <- shiny::req(current()); batch_check_snapshot(path,get_bundle(),"variants.tsv")
        if (!file.copy(file.path(path,"variants.tsv"),file,overwrite=TRUE)) stop("Download failed.")
      })
    output$archive <- shiny::downloadHandler(function() paste0(basename(shiny::req(current())), ".zip"),
      function(file) {
        path <- shiny::req(current())
        files <- c(paste0(batch_files(),".tsv"),"metadata.json")
        batch_archive(path, file, files, get_bundle())
      }, contentType="application/zip")
    invisible(list(current=current, task=task))
  })
}

batch_archive <- function(path, destination, files = c(paste0(batch_files(), ".tsv"), "metadata.json"), bundle = NULL) {
  if (!setequal(files,c(paste0(batch_files(),".tsv"),"metadata.json"))) stop("Expected the complete comparison archive.")
  batch_check_snapshot(path,bundle,paste0(batch_files(),".tsv"))
  archive <- tempfile("regshiny-comparison-", fileext = ".zip")
  on.exit(unlink(archive))
  processx::run("zip", c("-q", "-j", archive, files), wd = path)
  if (!file.copy(archive, destination, overwrite = TRUE)) stop("Could not deliver the comparison archive.")
}
