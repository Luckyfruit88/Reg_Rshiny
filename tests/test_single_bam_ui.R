# Native synthetic demo through the session-scoped Single BAM module.
# This checks that namespacing/resource isolation did not alter the old metrics.
source("src/runtime_setup.R")
regshiny_runtime_setup(strict_native = TRUE)
suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(bslib))
source("src/plot_hover.R")
source("src/annotation_module.R")
backend_file <- normalizePath("src/backend.R", mustWork = TRUE)
backend <- new.env(parent = globalenv()); sys.source(backend_file, envir = backend)
annotation_file <- normalizePath("src/annotation_backend.R", mustWork = TRUE)
annotation_backend <- new.env(parent = globalenv()); sys.source(annotation_file, envir = annotation_backend)
source("src/single_bam_module.R")
future::plan(future::sequential)
unavailable <- simpleError("Synthetic profile has no DNA or GENCODE resource")
bundle <- list(id = "synthetic-demo-profile", label = "Synthetic demo profile", bam_choices = character(),
  variant_resources = unavailable, annotation_resources = unavailable)
bundle$profile_dir <- tempfile("bam-workspace-")
dir.create(bundle$profile_dir, mode = "0700")
enabled <- reactiveVal(TRUE)
stopifnot(grepl("demo_test-source", as.character(single_bam_ui("demo_test")), fixed = TRUE))
shiny::testServer(single_bam_server, args = list(bundle = bundle, is_active = reactive(enabled())), {
  session$setInputs(source = "demo", chrom = "chrDemo", roi_start = 101, roi_end = 450,
    mapq = 20, baseq = 0, anchor = 8, min_intron = 70, max_intron = 500000,
    strand_mode = "XS", exclude_dup = FALSE, nh1 = FALSE,
    target_start = 201, target_end = 300, delta = 5)
  session$flushReact()
  session$setInputs(run = 1)
  for (i in seq_len(160L)) {
    later::run_now(.05); session$flushReact()
    if (isolate(task$status()) %in% c("success", "error")) break
  }
  stopifnot(isolate(task$status()) == "success")
  m <- isolate(metrics())
  stopifnot(m$denominator_reads == 4L, m$junction_exact_count == 2L,
    m$junction_near_count == 1L, m$junction_per_100_reads == 50)
  stopifnot(isolate(result())$config$data_source_id == bundle$id)
  files <- list.files(file.path(bundle$profile_dir, "snapshots", "single-bam"))
  stopifnot(length(files) == 1L)
  session$setInputs(saved_view = files[[1L]], restore_view = 1)
  stopifnot(identical(isolate(restored_view())$config$data_source_id, bundle$id),
    identical(isolate(metrics())$denominator_reads, m$denominator_reads))
  enabled(FALSE); session$flushReact()
  session$setInputs(run = 2)
  stopifnot(isolate(task$status()) == "success")
  hidden <- tryCatch({isolate(result()); FALSE}, error = function(e) inherits(e, "shiny.silent.error"))
  stopifnot(hidden)
})
unlink(bundle$profile_dir, recursive = TRUE)
cat("SINGLE_BAM_SESSION_UI_TESTS_OK\n")
