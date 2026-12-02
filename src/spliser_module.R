# Independent SpliSER stages operate on a private run under the active profile.
spliser_unlinked <- function(path) {
  link <- Sys.readlink(path)
  !is.na(link) & !nzchar(link)
}

spliser_run_root <- function(bundle) {
  if (is.null(bundle$job_root) || !dir.exists(bundle$job_root)) return(NULL)
  root <- file.path(dirname(bundle$job_root), "spliser")
  if (file.exists(root) && (!dir.exists(root) || !spliser_unlinked(root))) return(NULL)
  root
}

spliser_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Splice-site usage"),
    shiny::p("Measure how often an RNA splice site is used across samples. SpliSER counts reads supporting use (alpha) and non-use (beta1 and beta2)."),
    bslib::layout_columns(
      bslib::card(bslib::card_header("Create a run"),
        shiny::selectizeInput(ns("samples"), "RNA samples", choices = NULL, multiple = TRUE,
          options = list(placeholder = "Search the connected dataset")),
        shiny::textInput(ns("chrom"), "Reference chromosome (or All)", value = "chr22"),
        shiny::selectInput(ns("protocol"), "Library strand protocol",
          choices = c("Choose the library protocol" = "", "Unstranded" = "unstranded", "First strand (RF)" = "rf", "Second strand (FR)" = "fr")),
        shiny::uiOutput(ns("reference")),
        shiny::actionButton(ns("new"), "Validate inputs and create run")),
      bslib::card(bslib::card_header("Saved runs"),
        shiny::selectInput(ns("run"), "Run in this output directory", choices = character()),
        shiny::actionButton(ns("refresh"), "Refresh runs"),
        shiny::verbatimTextOutput(ns("status"))),
      col_widths = c(6, 6)),
    bslib::card(bslib::card_header("Run a stage"),
      shiny::selectInput(ns("stage"), "Stage", choices = c(
        "Validate inputs (retry preparation)" = "prepare",
        "Discover shared introns (optional, before counting)" = "introns",
        "Count splice-site reads per sample" = "process",
        "Combine samples and recover evidence at missing sites" = "combine",
        "Export SSE phenotypes and differential counts" = "export",
        "Test differential usage between two groups" = "diff"), selected = "introns"),
      shiny::conditionalPanel("input.stage === 'combine'",
        shiny::selectInput(ns("combine_mode"), "Combine strategy", choices = c(
          "Stream files" = "stream", "Fewer open files, higher memory (combineShallow)" = "shallow")), ns = ns),
      shiny::conditionalPanel("input.stage === 'export' || input.stage === 'diff'",
        shiny::fluidRow(
          shiny::column(6, shiny::numericInput(ns("reads"), "Minimum evidence reads per sample and site", 10, min = 1)),
          shiny::column(6, shiny::numericInput(ns("members"), "Minimum passing samples per phenotype site", 1, min = 1))), ns = ns),
      shiny::conditionalPanel("input.stage === 'diff'",
        shiny::textInput(ns("targets"), "SCC targets TSV path (Sample, Group, Library_size)"),
        shiny::helpText("Use independent biological replicates in two groups. The model fits an unadjusted group-by-read-type contrast."), ns = ns),
      shiny::actionButton(ns("go"), "Run selected stage"),
      shiny::div(role = "status", shiny::textOutput(ns("message")))),
    bslib::card(bslib::card_header("Result tables"),
      shiny::selectInput(ns("product"), "Table", choices = character()),
      shiny::tableOutput(ns("preview")),
      shiny::downloadButton(ns("download"), "Download selected TSV"),
      shiny::helpText("The preview shows the first 10 records. Complete tables and stage receipts are saved in the run directory on the analysis host.")),
    shiny::tags$details(shiny::tags$summary("Input formats and method"),
      shiny::p("Input is coordinate-sorted, indexed RNA BAM. Reg_Shiny verifies the chosen chromosome length against the connected reference and fingerprints the GENCODE GTF against the selected index. This SpliSER revision reads junctions directly from BAM."),
      shiny::p("Site identifies the boundary following the indicated 1-based reference base. Each run keeps its original release and strand protocol. Low-coverage phenotype values are NA."),
      shiny::tags$a(href = "https://doi.org/10.1093/nargab/lqab041", "Dent et al., 2021"),
      " · ", shiny::tags$a(href = "https://github.com/CraigIDent/SpliSER/tree/544320060416d0287bcd58b2215efe4342e39358", "SpliSER v1.0.5 source")))
}

spliser_server <- function(id, bundle, release, app_dir) {
  shiny::moduleServer(id, function(input, output, session) {
    worker <- shiny::reactiveVal(NULL)
    feedback <- shiny::reactiveVal("")
    generation <- shiny::reactiveVal(0L)
    current <- shiny::reactiveVal(NULL)
    touch <- function() generation(shiny::isolate(generation()) + 1L)
    root <- shiny::reactive(spliser_run_root(bundle()))
    guard <- function(expr) tryCatch(expr, error = function(e) feedback(conditionMessage(e)))
    shiny::observeEvent(bundle(), {
      shiny::updateSelectizeInput(session, "samples", choices = bundle()$bam_choices, selected = character(), server = TRUE)
      current(NULL)
      feedback("")
      touch()
    })
    shiny::observeEvent(input$refresh, touch())
    output$reference <- shiny::renderUI({
      b <- bundle()
      shiny::helpText(if (is.null(root())) "Connect a dataset with BAMs and a reference in Data sources." else
        paste("New run uses", b$label, "·", b$config$spec$build, "· GENCODE v", release(), sep = " "))
    })
    runs <- shiny::reactive({
      generation()
      if (is.null(root()) || !dir.exists(root())) return(character())
      paths <- list.dirs(root(), full.names = FALSE, recursive = FALSE)
      dirs <- file.path(root(), paths)
      files <- file.path(dirs, "request.json")
      ok <- startsWith(paths, "run-") & spliser_unlinked(dirs) & spliser_unlinked(files) & file_test("-f", files)
      rev(sort(paths[ok]))
    })
    shiny::observe({
      choices <- runs()
      chosen <- current()
      if (is.null(chosen) || !chosen %in% choices) chosen <- head(choices, 1L)
      shiny::updateSelectInput(session, "run", choices = choices, selected = chosen)
    })
    active <- shiny::reactive({
      shiny::req(!is.null(root()), length(input$run) == 1L, input$run %in% runs())
      run <- file.path(root(), input$run)
      request <- file.path(run, "request.json")
      shiny::validate(shiny::need(spliser_unlinked(run) && spliser_unlinked(request) &&
          identical(jsonlite::read_json(request)$profile, bundle()$id),
          "Saved run does not match the active data profile."))
      run
    })
    launch <- function(stage, run, args = character()) {
      if (!is.null(worker()) && worker()$p$is_alive()) stop("A stage is already running in this session.")
      python <- Sys.getenv("REGSHINY_SPLISER_PYTHON", unset = "")
      if (!nzchar(python)) python <- unname(Sys.which("python3"))
      if (!nzchar(python) || !file.exists(python)) stop("Set REGSHINY_SPLISER_PYTHON to the configured interpreter.")
      log <- tempfile(paste0(".log-", stage, "-"), tmpdir = run)
      p <- processx::process$new(python, c(file.path(app_dir, "scripts", "spliser_stages.py"),
        stage, run, args), stdout = log, stderr = "2>&1", cleanup = FALSE)
      worker(list(p = p, stage = stage, log = log, run = run))
      feedback(paste("Running", stage, "in", basename(run)))
    }
    shiny::observeEvent(input$new, guard({
      b <- bundle()
      if (is.null(root())) stop("Connect a data profile first.")
      if (!is.null(worker()) && worker()$p$is_alive()) stop("A stage is already running in this session.")
      a <- b$annotation_releases[[as.character(release())]]
      if (is.null(a) && identical(as.character(release()), "48")) a <- b$annotation_resources
      if (!inherits(a, "regshiny_annotation_resources") || !identical(a$release, as.character(release())) ||
          !identical(a$build, b$config$spec$build)) stop("The active release requires a matching GENCODE index and dataset assembly.")
      if (!input$protocol %in% c("unstranded", "rf", "fr")) stop("Select the RNA library strand protocol.")
      bam <- input$samples
      if (!length(bam) || !all(bam %in% b$bam_choices)) stop("Select at least one RNA sample from the active dataset.")
      chrom <- trimws(input$chrom)
      lengths <- unlist(a$metadata$reference_contig_lengths, use.names = TRUE)
      if (!inherits(b$splice_reference, "error")) {
        fallback <- b$splice_reference$contigs
        lengths <- c(lengths, fallback[setdiff(names(fallback), names(lengths))])
      }
      if (!length(lengths) || (!identical(chrom, "All") && !chrom %in% names(lengths)))
        stop("Chromosome length is unavailable. Use an exact contig name from the active reference, or All.")
      length_bp <- unname(lengths[chrom])
      labels <- names(b$bam_choices)[match(bam, b$bam_choices)]
      if (is.null(labels)) labels <- basename(bam)
      if (!dir.exists(root()) && !dir.create(root(), mode = "0700") && !dir.exists(root())) stop("Cannot create output directory.")
      run <- tempfile(paste0("run-", format(Sys.time(), "%Y%m%d-%H%M%S", tz = "UTC"), "-"), tmpdir = root())
      if (!dir.create(run, mode = "0700")) stop("Cannot create private run directory.")
      spec <- list(profile = b$id, build = a$build, release = a$release, gtf = a$metadata$source_path,
        gtf_sha256 = a$metadata$source_sha256, chromosome = chrom, contig_length = as.integer(length_bp),
        protocol = input$protocol, samples = data.frame(sample = labels, bam = unname(bam)))
      if (identical(chrom, "All")) spec$reference_lengths <- as.list(lengths)
      jsonlite::write_json(spec, file.path(run, "request.json"), auto_unbox = TRUE, pretty = TRUE)
      current(basename(run))
      touch()
      launch("prepare", run)
    }))
    shiny::observeEvent(input$go, guard({
      stage <- input$stage
      args <- character()
      if (stage %in% c("export", "diff")) {
        limits <- c(input$reads, input$members)
        if (length(limits) != 2L || any(!is.finite(limits) | limits != floor(limits) | limits < 1))
          stop("Enter positive whole-number thresholds.")
        args <- c("--min-reads", as.character(limits[1]), "--min-samples", as.character(limits[2]))
      }
      if (stage == "combine") args <- c(args, "--combine-mode", input$combine_mode)
      if (stage == "diff") args <- c(args, "--rscript", file.path(R.home("bin"), "Rscript"), "--targets", path.expand(input$targets))
      current(input$run)
      launch(stage, active(), args)
    }))
    shiny::observe({
      w <- worker()
      if (is.null(w)) return()
      shiny::invalidateLater(600, session)
      if (w$p$is_alive()) return()
      ok <- identical(w$p$get_exit_status(), 0L)
      lines <- if (file.exists(w$log)) readLines(w$log, warn = FALSE) else character()
      if (identical(dirname(w$run), root())) feedback(paste(if (ok) "Completed" else "Failed", w$stage,
        "·", basename(w$run), "·", paste(tail(lines, 2L), collapse = " ")))
      worker(NULL)
      touch()
    })
    output$message <- shiny::renderText(feedback())
    output$status <- shiny::renderText({
      generation()
      run <- active()
      spec <- jsonlite::read_json(file.path(run, "request.json"))
      receipts <- Sys.glob(file.path(run, "*", "receipt.json"))
      complete <- basename(dirname(receipts[spliser_unlinked(receipts) & spliser_unlinked(dirname(receipts))]))
      paste(basename(run), paste(spec$build, paste0("GENCODE v", spec$release), spec$chromosome,
        spec$protocol, paste(length(spec$samples), "samples"), sep = " · "),
        paste("Completed stages:", paste(complete, collapse = ", ")), run, sep = "\n")
    })
    products <- shiny::reactive({
      generation()
      run <- active()
      receipts <- Sys.glob(file.path(run, "*", "receipt.json"))
      stages <- dirname(receipts[spliser_unlinked(receipts) & spliser_unlinked(dirname(receipts))])
      files <- unlist(lapply(stages, function(s) list.files(s, pattern = "\\.tsv$", full.names = TRUE)), use.names = FALSE)
      files <- as.character(files)
      files[!basename(files) %in% c("targets.tsv", "samples.tsv") & spliser_unlinked(files) & file_test("-f", files)]
    })
    shiny::observe({
      files <- products()
      shiny::updateSelectInput(session, "product", choices = stats::setNames(files,
        paste(basename(dirname(files)), basename(files), sep = "/")))
    })
    output$download <- shiny::downloadHandler(
      filename = function() basename(shiny::req(input$product)),
      content = function(file) {
        shiny::req(length(input$product) == 1L, input$product %in% products(),
          spliser_unlinked(input$product), spliser_unlinked(dirname(input$product)))
        if (!file.copy(input$product, file, overwrite = TRUE)) stop("Unable to export the selected table.")
      })
    output$preview <- shiny::renderTable({
      shiny::req(length(input$product) == 1L, input$product %in% products(),
          spliser_unlinked(input$product), spliser_unlinked(dirname(input$product)))
      if (!file.info(input$product)$size) return(NULL)
      header <- !endsWith(input$product, ".introns.tsv")
      tab <- utils::read.delim(input$product, nrows = 10, check.names = FALSE, header = header,
        quote = "", comment.char = "", colClasses = "character", na.strings = character())
      if (!header) names(tab) <- c("Region", "Left boundary", "Right boundary", "Strand")
      tab[, seq_len(min(ncol(tab), 10L)), drop = FALSE]
    }, striped = TRUE, spacing = "xs")
  })
}
