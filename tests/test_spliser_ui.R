# Called with the synthetic request produced by test_spliser_modules.py.
args <- commandArgs(trailingOnly = TRUE)
source("src/spliser_module.R")
dir <- dirname(args[1])
spec <- jsonlite::read_json(args[1], simplifyVector = TRUE)
Sys.setenv(REGSHINY_SPLISER_PYTHON = args[2])
jobs <- file.path(dir, "ui-profile", "jobs")
dir.create(jobs, recursive = TRUE, mode = "0700")
anno <- structure(list(build = spec$build, release = spec$release, metadata = list(
  source_path = spec$gtf, source_sha256 = spec$gtf_sha256,
  reference_contig_lengths = setNames(list(spec$contig_length), spec$chromosome))),
  class = "regshiny_annotation_resources")
b <- list(id = "synthetic", label = "UI fixture", config = list(spec = list(build = spec$build)),
  job_root = jobs, annotation_releases = list("50" = anno), bam_choices = setNames(spec$samples$bam, spec$samples$sample))
app <- normalizePath(".")
stopifnot(grepl("Splice-site usage", as.character(spliser_ui("test"))))
shiny::testServer(spliser_server, args = list(bundle = function() b, release = function() "50", app_dir = app), {
  session$flushReact()
  session$setInputs(samples = unname(b$bam_choices), chrom = spec$chromosome, protocol = "fr", new = 1)
  finish <- function() {
    for (i in seq_len(150L)) {
      if (is.null(worker())) break
      Sys.sleep(0.05)
      session$elapse(600)
    }
    stopifnot(is.null(worker()), startsWith(feedback(), "Completed"))
  }
  finish()
  session$setInputs(run = current(), stage = "process", go = 1)
  finish()
  session$setInputs(stage = "combine", combine_mode = "stream", go = 2)
  finish()
  session$setInputs(stage = "export", reads = 4L, members = 1L, go = 3)
  finish()
  tsv <- file.path(active(), "export-r4-n1", "phenotypes.tsv")
  stopifnot(tsv %in% products(), file.exists(tsv))
  session$setInputs(product = tsv)
  stopifnot(grepl("coverage_status", output$preview))
  copy <- output$download
  stopifnot(file.exists(copy), identical(readLines(copy), readLines(tsv)))
})
cat("SpliSER Shiny inputs, workers, persisted run, preview and full download passed.\n")
