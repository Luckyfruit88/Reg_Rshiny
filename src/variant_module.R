source("src/view_snapshots.R", local = TRUE)

# Variant-centered interface inside Reg_Shiny. Preview workers share the app's
# future pool. Full comparisons use persistent SCC jobs and survive disconnects.

# GENCODE release that listed a result's bin-ratio sites. Results saved before
# the release option carry none; only v48 existed then.
variant_sites_release <- function(settings) {
  r <- settings$annotation_release
  paste0("GENCODE v", if (length(r) == 1L && !is.na(r) && nzchar(r)) r else "48")
}

# Splice-site bin ratio for one batch line: every GENCODE site within the search
# distance, unless the line ends with site=none. Bins outside the frozen
# interval stop this line before submission.
variant_batch_bin_ratio <- function(api, variant, spec, resolver, cfg, widths) {
  reject <- function(message) stop(structure(class = c("bin_ratio_rejected", "error", "condition"),
    list(message = paste(message, "No job submitted for this line."), call = NULL, status = "BIN_RATIO_REJECTED")))
  if (!is.function(api$variant_bin_ratio_config)) return(list(bin_ratio = NULL, label = "not available in this backend"))
  if (length(spec) == 1L && !is.na(spec) && nzchar(spec)) {
    if (!identical(tolower(spec), "none")) reject("Only site=none is accepted; splice sites are taken from GENCODE.")
    return(list(bin_ratio = NULL, label = "not computed (site=none)"))
  }
  if (is.null(widths)) return(list(bin_ratio = NULL, label = "not computed (switched off)"))
  if (is.null(resolver)) return(list(bin_ratio = NULL, label = "not computed (GENCODE unavailable)"))
  sites <- resolver(variant, widths)
  x <- tryCatch(api$variant_bin_ratio_config(sites, cfg, variant$pos1[[1L]], widths$intron_width, widths$exon_width,
    widths$min_exon_reads, note = if (nrow(sites)) "" else "No GENCODE splice site within the search distance.",
    annotation_release = attr(resolver, "release")),
    error = function(e) reject(conditionMessage(e)))
  list(bin_ratio = x, label = if (nrow(sites)) paste(nrow(sites), "GENCODE site(s):", paste(sites$site_id, collapse = "; ")) else
    "no GENCODE splice site within 50 bp")
}

# Batch variants that run at the same time (lanes); the others wait in the
# scheduler queue. REGSHINY_BATCH_LANES sets the default shown in the form.
variant_batch_lanes_default <- function() {
  x <- suppressWarnings(as.integer(Sys.getenv("REGSHINY_BATCH_LANES", "8")))
  if (length(x) != 1L || is.na(x) || x < 1L || x > 16L) 8L else x
}
variant_batch_id <- function() paste0("batch-", format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC"), "-",
  paste(sample(c(0:9, letters[1:6]), 6L, replace = TRUE), collapse = ""))

# One row per batch found in the jobs dashboard, newest first: how many of its
# jobs are finished, running, waiting for their lane, or need attention.
variant_batch_progress <- function(rows) {
  empty <- data.frame(batch = character(), jobs = integer(), complete = integer(), complete_with_failures = integer(),
    running = integer(), waiting = integer(), failed = integer(), resumable = integer(), stringsAsFactors = FALSE)
  if (!is.data.frame(rows) || !all(c("batch", "status") %in% names(rows))) return(empty)
  rows <- rows[!is.na(rows$batch) & nzchar(rows$batch), , drop = FALSE]
  if (!nrow(rows)) return(empty)
  status <- as.character(rows$status)
  group <- ifelse(status == "COMPLETE", "complete",
    ifelse(status == "COMPLETE_WITH_FAILURES", "complete_with_failures",
    ifelse(status %in% c("RUNNING", "ACCOUNTING_PENDING"), "running",
    ifelse(status %in% c("QUEUED", "SUBMITTING", "PREPARED", "PREPARING"), "waiting", "failed"))))
  ids <- sort(unique(rows$batch), decreasing = TRUE)
  count <- function(id, g) sum(rows$batch == id & group == g)
  out <- data.frame(batch = ids, jobs = vapply(ids, function(id) sum(rows$batch == id), integer(1)), stringsAsFactors = FALSE)
  for (g in c("complete", "complete_with_failures", "running", "waiting", "failed"))
    out[[g]] <- vapply(ids, count, integer(1), g = g)
  out$resumable <- vapply(ids, function(id) sum(rows$batch == id & status %in% c("FAILED", "INTERRUPTED")), integer(1))
  rownames(out) <- NULL
  out
}

# Resolve each requested record independently, then issue a separate persistent
# job submission. This orchestrates metadata work only, never a shared RNA job.
# Each submitted job takes the next of `lanes` lanes and waits there for the
# earlier jobs of that lane, so at most `lanes` batch variants run at once.
variant_batch_submit <- function(api, resources, lines, settings, source_identity,
                                 backend_file, variant_file, job_source, job_root, controls,
                                 site_resolver = NULL, lanes = variant_batch_lanes_default()) {
  widths <- settings$bin_ratio_settings; settings$bin_ratio_settings <- NULL
  outcomes <- list(); submitted_records <- character()
  batch_id <- variant_batch_id()
  for (i in seq_len(nrow(lines))) {
    row <- list(input_line = lines$input_line[[i]], query = lines$query[[i]], record_id = NA_character_,
      outcome = "LOOKUP_FAILED", job_id = NA_character_, job_dir = NA_character_, requested_cores = NA_integer_,
      batch = batch_id, lane = NA_integer_, candidates = "", bin_ratio = "", message = "")
    spec <- if ("site_spec" %in% names(lines)) lines$site_spec[[i]] else NA_character_
    records <- tryCatch(api$lookup_variants(resources, row$query), error = function(e) e)
    if (inherits(records, "error")) row$message <- conditionMessage(records) else if (!nrow(records)) {
      row$outcome <- "NOT_FOUND"; row$message <- "No exact VCF record; a reference genotype is not inferred."
    } else if (nrow(records) != 1L) {
      row$outcome <- "AMBIGUOUS_ALLELES"
      row$candidates <- paste(paste(records$chrom, records$pos1, records$ref, records$alt, sep = ":"), collapse = "; ")
      row$message <- "No job submitted. Specify one exact CHROM:POS:REF:ALT record."
    } else {
      variant <- records
      row$record_id <- as.character(variant$record_id[[1L]])
      if (row$record_id %in% submitted_records) {
        row$outcome <- "DUPLICATE_IN_BATCH"
        row$message <- "This exact record was already attempted in this batch; no duplicate submission."
      } else {
        # Mark attempted even when qsub is uncertain: never automatically retry
        # a possibly accepted submission later in the same batch.
        submitted_records <- c(submitted_records, row$record_id)
        attempt <- tryCatch({
          cfg <- settings
          flank <- cfg$flank; cfg$flank <- NULL
          cfg$chrom <- variant$chrom[[1L]]
          cfg$start1 <- max(1, variant$pos1[[1L]] - flank)
          cfg$end1 <- variant$pos1[[1L]] + flank
          if ("contig_length" %in% names(variant) && is.finite(variant$contig_length[[1L]]))
            cfg$end1 <- min(cfg$end1, variant$contig_length[[1L]])
          cfg <- api$validate_config(cfg)
          ratio <- variant_batch_bin_ratio(api, variant, spec, site_resolver, cfg, widths)
          cfg$bin_ratio <- ratio$bin_ratio
          if (!is.null(source_identity)) {
            cfg$data_source_id <- source_identity$id; cfg$data_source_label <- source_identity$label
          }
          frozen <- controls
          frozen$query <- row$query; frozen$record_id <- row$record_id; frozen$sampling_mode <- "all"
          frozen$sample_cap <- NULL; frozen$batch_input_line <- row$input_line
          api$submit_variant_job(resources, variant, cfg, backend_file = backend_file,
            variant_file = variant_file, job_source = job_source, job_root = job_root, ui_controls = frozen,
            lanes = lanes, batch_id = batch_id)
        }, error = function(e) e)
        if (inherits(attempt, "error")) {
          row$outcome <- "SUBMISSION_FAILED"
          row$message <- conditionMessage(attempt)
          if (length(attempt$job_dir) == 1L) row$job_dir <- as.character(attempt$job_dir)
          if (length(attempt$job_id) == 1L) row$job_id <- as.character(attempt$job_id)
          if (length(attempt$status) == 1L) row$outcome <- as.character(attempt$status)
        } else {
          row$outcome <- "SUBMITTED"; row$job_id <- as.character(attempt$job_id); row$bin_ratio <- ratio$label
          row$job_dir <- as.character(attempt$job_dir); row$requested_cores <- 16L
          if (length(attempt$lane) == 1L && !is.na(attempt$lane)) row$lane <- as.integer(attempt$lane)
          row$message <- "Independent full-cohort job submitted; it starts when its lane is free. Inspect its own status and logs."
        }
      }
    }
    outcomes[[i]] <- as.data.frame(row, stringsAsFactors = FALSE)
  }
  do.call(rbind, outcomes)
}

# Raw result tables (junctions, RNA bases and the sample/DNA-call audit). Kept as
# a function so the browser layout fixture renders exactly these production tables.
variant_result_tables_server <- function(output, result) {
  for (name in c("junctions", "samples", "genotypes", "rna_bases")) local({
    field <- name
    output[[field]] <- DT::renderDT(result()[[field]], rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE))
  })
}

# Shades each frozen splice-site bin on a coordinate plot (exon bin and intron
# bin), so the depth track shows where the bin ratio counts its reads.
variant_draw_bin_sites <- function(sites, top) {
  if (!is.data.frame(sites) || !nrow(sites)) return(invisible(FALSE))
  for (i in seq_len(nrow(sites))) {
    graphics::rect(sites$exon_start1[[i]] - .5, 0, sites$exon_end1[[i]] + .5, top,
                   col = grDevices::adjustcolor("#1b9e77", .18), border = NA)
    graphics::rect(sites$intron_start1[[i]] - .5, 0, sites$intron_end1[[i]] + .5, top,
                   col = grDevices::adjustcolor("#d95f02", .18), border = NA)
    graphics::abline(v = sites$splice_site_position[[i]], col = "#7570b3", lty = 3)
    graphics::text(sites$splice_site_position[[i]], top, paste(sites$splice_site_type[[i]], sites$strand[[i]]),
                   pos = 1, cex = .7, col = "#7570b3")
  }
  invisible(TRUE)
}

# Genotype-group mean RNA depth. normalized: optional variant_normalized_depth()
# table; when given, lines show depth per 1,000 interval reads (display only).
# NA (failed / unavailable) breaks the line instead of being drawn as zero, and
# all groups share one y axis. Returns the plotted values invisibly.
plot_variant_depth <- function(r, cfg, cols, normalized = NULL) {
  d <- r$depth
  if (!is.null(normalized)) d$mean_depth <- normalized$normalized_depth[match(paste(d$genotype, d$pos1),
                                                                            paste(normalized$genotype, normalized$pos1))]
  finite <- if (nrow(d)) is.finite(d$mean_depth) else logical()
  top <- if (any(finite)) max(d$mean_depth[finite]) else 1
  graphics::plot(NA, xlim = c(cfg$start1, cfg$end1), ylim = c(0, if (is.null(normalized)) max(1, top) else max(top, 1e-9)),
    xlab = paste0(r$variant$chrom[[1L]], " · 1-based position"),
    ylab = if (is.null(normalized)) "Mean read depth / successful sample" else
      if (is.null(attr(normalized, "label"))) "Mean depth per 1,000 interval reads" else attr(normalized, "label"))
  if (!is.null(normalized)) graphics::mtext(attr(normalized, "note"), side = 3, line = .4, cex = .75)
  ref <- attr(normalized, "reference")
  if (!is.null(ref)) {
    graphics::rect(ref$start1[[1L]] - .5, 0, ref$end1[[1L]] + .5, graphics::par("usr")[[4L]], col = grDevices::adjustcolor("gray50", .15), border = NA)
    graphics::abline(h = 1, lty = 3, col = "gray50")
  }
  if (!any(finite)) { graphics::text(mean(c(cfg$start1, cfg$end1)), .5, "No successfully analyzed RNA depth"); return(invisible(d)) }
  for (g in unique(d$genotype)) {
    x <- d[d$genotype == g, , drop = FALSE]; x <- x[order(x$pos1), , drop = FALSE]
    graphics::lines(x$pos1, x$mean_depth, col = cols[[g]], lwd = 1.8)
  }
  graphics::abline(v = r$variant$pos1[[1L]], lty = 2, col = "gray40")
  if (hover_recording()) {
    positions <- sort(unique(d$pos1)); groups <- unique(as.character(d$genotype))
    lines <- vapply(groups, function(g) paste0(g, ": ", hover_number(d$mean_depth[d$genotype == g][match(positions, d$pos1[d$genotype == g])])),
      character(length(positions)))
    hover_columns(positions, paste0(r$variant$chrom[[1L]], ":", hover_position(positions), "\n",
      apply(matrix(lines, nrow = length(positions)), 1L, paste, collapse = "\n")))
  }
  variant_draw_bin_sites(if (is.list(r$bin_ratio) && !isTRUE(r$bin_ratio$disabled)) r$bin_ratio$sites else NULL, graphics::par("usr")[[4L]])
  shown <- unique(as.character(d$genotype[finite]))
  graphics::legend("topright", legend = shown, col = cols[shown], lty = 1, lwd = 2, bty = "n", cex = .85)
  invisible(d)
}

# Panel subtitle that stays inside its panel: the text is shrunk (down to
# min_cex) when it is wider than the room around the plot centre, so
# neighbouring panels of a multi-panel plot never overlap. mtext() centres on
# the plot region and its sizes are absolute; strwidth() scales with
# par("cex"), hence the division.
variant_fit_mtext <- function(text, line, cex = .85, min_cex = .5, font = 1L) {
  if (!length(text) || !nzchar(text)) return(invisible(NA_real_))
  width <- graphics::strwidth(text, units = "inches", cex = cex / graphics::par("cex"), font = font)
  room <- .97 * (graphics::par("pin")[[1L]] + 2 * min(graphics::par("mai")[c(2L, 4L)]))
  if (width > room) cex <- max(min_cex, cex * room / width)
  graphics::mtext(text, side = 3, line = line, cex = cex, font = font)
  invisible(cex)
}

# Panels per row for the per-site and per-junction dosage plots.
variant_panel_columns <- function(n) min(3L, max(1L, as.integer(n)))

# Model 1 bin ratio, drawn from the same samples and values the model fits:
# per-sample ratio of the analysed samples by ALT dosage, their mean per dosage
# (mean_ratio_dosage*) and the fitted OLS line (beta). Points beyond the 1st-99th
# percentile range are drawn at the axis edge and counted in the subtitle.
plot_bin_ratio_by_dosage <- function(samples, association) {
  sites <- association$site_id
  n_perm <- attr(association, "permutation")$n_permutations
  if (!length(sites)) { graphics::plot.new(); graphics::text(.5, .5, "No splice-site bin ratio for this result"); return(invisible(NULL)) }
  # Per panel: the analysed samples, the dosage means and the y range.
  panels <- lapply(seq_along(sites), function(i) {
    a <- association[i, , drop = FALSE]
    s <- samples[samples$site_id == sites[[i]] & samples$in_model, , drop = FALSE]
    means <- c(a$mean_ratio_dosage0, a$mean_ratio_dosage1, a$mean_ratio_dosage2)
    lim <- if (nrow(s)) range(c(stats::quantile(s$ratio, c(.01, .99), names = FALSE), means), na.rm = TRUE) else c(0, 1)
    if (diff(lim) == 0) lim <- lim + c(-.5, .5)
    list(a = a, s = s, means = means, lim = lim, clipped = sum(s$ratio < lim[[1L]] | s$ratio > lim[[2L]]))
  })
  # Lines above each panel: site, model result, its caveats and, only when some
  # panel needs it, a line for clipped points and the depth-drop flag.
  no_drop <- if ("bin_check" %in% names(association)) grepl("NO_DEPTH_DROP_AT_SITE", association$bin_check, fixed = TRUE) else
    rep(FALSE, length(sites))
  extra <- vapply(seq_along(sites), function(i) paste(c(
    if (panels[[i]]$clipped) paste(panels[[i]]$clipped, "beyond axis"),
    if (no_drop[[i]]) "NO_DEPTH_DROP_AT_SITE"), collapse = " · "), character(1))
  up <- if (any(nzchar(extra))) 1.05 else 0
  cols <- variant_panel_columns(length(sites))
  old <- graphics::par(mfrow = c(ceiling(length(sites) / cols), cols), mar = c(4.1, 4.1, 4.6 + up, 1.1)); on.exit(graphics::par(old))
  for (i in seq_along(sites)) {
    a <- panels[[i]]$a; s <- panels[[i]]$s; means <- panels[[i]]$means; lim <- panels[[i]]$lim
    if (!nrow(s)) { graphics::plot.new(); variant_fit_mtext(sites[[i]], 2.6 + up, 1, font = 2L)
      graphics::text(.5, .5, "No sample passed the exon-read threshold"); next }
    y <- pmin(pmax(s$ratio, lim[[1L]]), lim[[2L]])
    graphics::plot(NA, xlim = c(-.5, 2.5), ylim = lim, xaxt = "n", xlab = "ALT dosage (analysed samples)",
      ylab = "1 - intron reads / exon reads")
    variant_fit_mtext(sites[[i]], 2.6 + up, 1, font = 2L)
    graphics::axis(1, at = 0:2, labels = paste0(0:2, "\nn=", c(a$n_dosage0, a$n_dosage1, a$n_dosage2)), padj = .5)
    graphics::points(s$dosage + ((seq_len(nrow(s)) * .618034) %% 1 - .5) / 2, y, pch = 16, cex = .45,
                     col = grDevices::adjustcolor("gray30", .25))
    graphics::points(0:2, means, pch = 23, bg = "#d95f02", cex = 1.6)
    # Per-sample read-outs carry the value only, never a sample identifier.
    hover_points(s$dosage + ((seq_len(nrow(s)) * .618034) %% 1 - .5) / 2, y, paste0("ratio ", hover_number(s$ratio),
      ifelse(s$ratio != y, " (drawn at the axis edge)", "")))
    hover_points(0:2, means, paste0(sites[[i]], "\ndosage ", 0:2, " · mean ratio ", hover_number(means),
      " · n = ", c(a$n_dosage0, a$n_dosage1, a$n_dosage2)))
    if (is.finite(a$beta)) {
      xbar <- sum(c(0, 1, 2) * c(a$n_dosage0, a$n_dosage1, a$n_dosage2)) / a$n
      ybar <- sum(c(a$n_dosage0, a$n_dosage1, a$n_dosage2) * ifelse(is.na(means), 0, means)) / a$n
      graphics::abline(a = ybar - a$beta * xbar, b = a$beta, col = "#7570b3", lwd = 2)
    }
    variant_fit_mtext(paste0(a$status, if (is.finite(a$beta)) paste0(" · beta ", signif(a$beta, 3)) else "",
      if (is.finite(a$p_value)) paste0(" · p ", variant_format_p_label(a$p_value)) else ""), 1.4 + up)
    variant_fit_mtext(sub("^ · ", "", variant_perm_label(a, n_perm)), .3 + up)
    variant_fit_mtext(extra[[i]], .3)
  }
}

# Model 1 junction rate: mean rate per dosage (mean_rate_dosage*, reads per 100
# denominator reads) and the fitted OLS line for the OK pairs with the smallest p.
plot_junction_rate_by_dosage <- function(association, top = 6L) {
  n_perm <- attr(association, "permutation")$n_permutations
  a <- association[association$status == "OK", , drop = FALSE]
  a <- utils::head(a[order(a$log10_p_value), , drop = FALSE], top)
  if (!nrow(a)) { graphics::plot.new(); graphics::text(.5, .5, "No junction boundary pair was fitted (status OK)"); return(invisible(NULL)) }
  cols <- variant_panel_columns(nrow(a))
  old <- graphics::par(mfrow = c(ceiling(nrow(a) / cols), cols), mar = c(4.6, 4.6, 4.6, 1.1)); on.exit(graphics::par(old))
  for (i in seq_len(nrow(a))) {
    r <- a[i, , drop = FALSE]
    n <- c(r$n_dosage0, r$n_dosage1, r$n_dosage2); m <- c(r$mean_rate_dosage0, r$mean_rate_dosage1, r$mean_rate_dosage2)
    xbar <- sum(c(0, 1, 2) * n) / r$n; ybar <- sum(n * ifelse(is.na(m), 0, m)) / r$n
    fit <- ybar + r$beta * (c(0, 2) - xbar)
    lim <- range(c(m, fit), na.rm = TRUE); if (diff(lim) == 0) lim <- lim + c(-.5, .5)
    graphics::plot(0:2, m, xlim = c(-.5, 2.5), ylim = lim + c(-.08, .08) * diff(lim), pch = 23, bg = "#d95f02", cex = 1.6,
      xaxt = "n", xlab = "ALT dosage", ylab = "Exact reads per 100 denominator reads")
    variant_fit_mtext(paste0(r$intron_start1, "-", r$intron_end1, " (", r$strands, ")"), 2.6, 1, font = 2L)
    graphics::axis(1, at = 0:2, labels = paste0(0:2, "\nn=", n), padj = .5)
    hover_points(0:2, m, paste0(r$intron_start1, "-", r$intron_end1, " (", r$strands, ")\ndosage ", 0:2,
      " · mean ", hover_number(m), " exact reads per 100 denominator reads · n = ", n))
    graphics::abline(a = ybar - r$beta * xbar, b = r$beta, col = "#7570b3", lwd = 2)
    variant_fit_mtext(paste0("beta ", signif(r$beta, 3), " · p ", variant_format_p_label(r$p_value)), 1.4)
    variant_fit_mtext(sub("^ · ", "", variant_perm_label(r, n_perm)), .3)
  }
}

variant_format_p_label <- function(p) if (!is.finite(p)) "NA" else if (p < 1e-300) "< 1e-300" else format(signif(p, 3))

# Panel subtitle part for one association row: its permutation p-value and
# caution flags, when the row has them (older backends have neither column).
variant_perm_label <- function(row, n_permutations = NULL) {
  p <- row$p_permutation; flags <- row$caution
  # At the resolution limit no shuffle was as extreme as the data.
  at_limit <- isTRUE(n_permutations > 0) && length(p) == 1L && is.finite(p) && p <= (1 + 1e-9) / (n_permutations + 1)
  paste0(if (length(p) == 1L && is.finite(p)) paste0(" · perm p ", if (at_limit) "<= " else "", format(signif(p, 2))) else "",
         if (length(flags) == 1L && !is.na(flags) && nzchar(flags)) paste0(" · ", flags) else "")
}

variant_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    fillable = FALSE,
    sidebar = bslib::sidebar(width = 345,
      h5("1 · Find a WGS variant"),
      uiOutput(ns("resource_status")),
      textInput(ns("query"), "Variant coordinate (1-based)", placeholder = "Example: chr21:14288395:G:A"),
      helpText("Use the reference assembly shown above. Lookup matches the VCF record's exact POS; REF and ALT identify the record."),
      bslib::input_task_button(ns("lookup"), "Find variant"),
      selectInput(ns("record"), "Select the REF / ALT record", choices = character()),
      hr(), h5("2 · Compare matched RNA samples"),
      numericInput(ns("flank"), "Bases on each side of the variant", 1000, min = 50, max = 124999, step = 50),
      helpText("Widen the interval to inspect longer introns. Large / high-depth regions can reach the 100,000 candidate-alignment limit per sample; these failures are reported without subsampling."),
      radioButtons(ns("sampling_mode"), "RNA sample scope",
        c("All matched BAMs" = "all", "Optional exploratory preview" = "preview"), selected = "all"),
      conditionalPanel(sprintf("input['%s'] === 'preview'", ns("sampling_mode")),
        numericInput(ns("sample_cap"), "Preview: maximum RNA samples per genotype", 3, min = 1, max = 10),
        helpText("Preview only: first sample IDs in sorted order within each called genotype, up to this cap and 30 total. Selection does not depend on RNA outcomes.")),
      conditionalPanel(sprintf("input['%s'] === 'all'", ns("sampling_mode")),
        helpText("All matched BAMs with complete DNA genotype calls are processed. The SCC job and sample checkpoints persist after the browser is closed; open the Jobs tab to see progress or results.")),
      tags$details(open = NA, tags$summary("Splice-site bin ratio"),
        checkboxInput(ns("bin_ratio"), "Compute the splice-site bin ratio", TRUE),
        numericInput(ns("intron_bin"), "Intron bin width (bp)", 25, min = 1, max = 1000),
        numericInput(ns("exon_bin"), "Exon bin width (bp)", 25, min = 1, max = 1000),
        numericInput(ns("min_exon_reads"), "Minimum exon-bin reads per sample", 10, min = 1),
        uiOutput(ns("bin_sites_ui"))),
      tags$details(tags$summary("Read and junction filters"),
        numericInput(ns("mapq"), "Minimum MAPQ", 20, min = 0, max = 255),
        numericInput(ns("baseq"), "Minimum base quality (depth / RNA bases)", 0, min = 0, max = 93),
        numericInput(ns("anchor"), "RegTools minimum anchor (bp)", 8, min = 1, max = 1000),
        numericInput(ns("min_intron"), "Minimum intron length (bp)", 70, min = 1),
        numericInput(ns("max_intron"), "Maximum intron length (bp)", 500000, min = 1),
        selectInput(ns("strand_mode"), "Library strandedness", c("XS tags" = "XS", "RF / first-strand" = "RF", "FR / second-strand" = "FR")),
        checkboxInput(ns("exclude_dup"), "Exclude marked duplicates", FALSE),
        checkboxInput(ns("nh1"), "Require NH == 1 (exclude missing NH)", FALSE),
        helpText("Always exclude unmapped, secondary, supplementary and QC-failed alignments. Paired ends count separately.")),
      bslib::input_task_button(ns("run"), "Compare genotypes"),
      hr(),
      actionButton(ns("show_jobs"), "Batch submissions and saved jobs"),
      helpText("Use Jobs to review batch resources, reopen a result, or resume an interrupted job."),
      helpText("DNA GT defines each group. Missing and partial calls remain in the audit and are excluded from RNA comparison. RNA coverage and junctions are descriptive evidence; the Genotype association tab adds an unadjusted Model 1 test (nominal p-values, no covariates or relatedness).")
    ),
    uiOutput(ns("view_context"), role = "status", `aria-live` = "polite"),
    uiOutput(ns("lookup_status"), role = "status", `aria-live` = "polite"),
    uiOutput(ns("submission_status")),
    uiOutput(ns("resume_status")),
    uiOutput(ns("job_progress")),
    uiOutput(ns("status"), role = "status", `aria-live` = "polite"),
    uiOutput(ns("selected_variant")),
    radioButtons(ns("depth_scale"), "RNA depth display (Genotype comparison and RNA allele evidence plots)",
      c("Raw depth" = "raw", "Per 1,000 interval reads" = "normalized", "Relative to a reference exon" = "relative"),
      selected = "raw", inline = TRUE),
    conditionalPanel(sprintf("input['%s'] === 'normalized'", ns("depth_scale")),
      helpText("Interval reads are the sample's reads in this analysis interval, not its library size. The view shows the shape of coverage within the interval: a genotype difference in the overall expression of the region is divided out, and a loss at one exon appears as a gain elsewhere.")),
    conditionalPanel(sprintf("input['%s'] === 'relative'", ns("depth_scale")),
      textInput(ns("depth_reference"), "Reference region (1-based START-END inside the interval)",
        placeholder = "Blank: nearest GENCODE basic exon at least 50 bp from the variant"),
      helpText("Each genotype's depth is divided by its own mean depth over this region, so the region reads 1 for every genotype. Choose a region the variant should not affect.")),
    bslib::navset_card_tab(id = ns("result_tabs"),
      bslib::nav_panel("Genotype comparison",
        h5("Observed genotype groups and sample accounting"),
        DT::DTOutput(ns("groups")),
        tags$details(tags$summary("Sample accounting definitions and exclusions"),
          p("dna_n counts calls in the VCF; available_n counts calls linked to the RNA manifest. selected_n is the actual number requested, analyzed_n succeeded, and failed_n failed. Missing RNA links and incomplete DNA calls are separate, potentially overlapping exclusions. An unavailable BAM or index remains a recorded failure. A genotype absent from the VCF is not invented, and a missing call is not reference homozygous.")),
        bslib::card(bslib::card_header("Mean RNA read depth per successful sample"), plotOutput(ns("depth_plot"), height = 320),
          helpText("Shaded: splice-site bin-ratio bins (green exon bin, orange intron bin) at the dotted site. The bin ratio counts reads that overlap each bin; it is not computed from this mean depth.")),
        bslib::card(bslib::card_header("Junction support by genotype · mean exact reads per successful sample · top 20 per group"), uiOutput(ns("junction_chart")),
          helpText("Labels are raw reads per successful sample for each strand-specific junction, not library-normalized. Arc height is scaled to the largest mean across all genotypes. Model 1 (Genotype association tab) instead uses exact reads per 100 denominator reads with strands combined.")),
        annotation_track_ui(ns("annotation")),
        p("Depth includes zero-coverage positions. Junction means include successful samples with zero support; failed samples are excluded and shown above. These raw counts are not normalized for library size. Arcs are not transcript annotations.")),
      bslib::nav_panel("Jobs",
        bslib::layout_columns(col_widths = c(6, 6),
          bslib::card(bslib::card_header("Batch submission"),
            textAreaInput(ns("batch_queries"), "Batch variants (one per line)", rows = 5,
              placeholder = "chr21:14288395:G:A\nchr17:3156517:T:C"),
            numericInput(ns("batch_lanes"), "Variants running at the same time", variant_batch_lanes_default(), min = 1, max = 16, step = 1),
            bslib::input_task_button(ns("batch_submit"), "Review batch and resources"),
            uiOutput(ns("batch_review_status"), role = "status", `aria-live` = "polite"),
            helpText("Batch jobs always use all matched BAMs, even when the single-variant form is set to preview. The current interval and filters apply to every batch entry. Every variant is submitted at once; the scheduler runs at most the number above at the same time and starts the next one when a lane is free, also after this browser is closed. Review the maximum resource request before confirming; no jobs are submitted by the review button.")),
          bslib::card(bslib::card_header("Saved full-comparison jobs"),
            selectInput(ns("saved_job"), "Your recent jobs", choices = character()),
            div(class = "regshiny-actions",
              actionButton(ns("refresh_jobs"), "Refresh jobs"),
              actionButton(ns("open_job"), "Open saved job"),
              bslib::input_task_button(ns("resume_job"), "Resume interrupted job")),
            helpText("Opening shows the job's frozen variant and parameters. Resume reuses verified checkpoints; editing the analysis form never changes a saved job."))),
        h5("Batch progress"), uiOutput(ns("batch_progress"), role = "status", `aria-live` = "polite"),
        div(class = "regshiny-actions", bslib::input_task_button(ns("resume_batch"), "Resume all failed batch jobs")),
        uiOutput(ns("resume_batch_status"), role = "status", `aria-live` = "polite"),
        h5("Independent full-cohort jobs"),
        p("Every new full job requests 16 cores. A single submission starts as soon as the scheduler has resources; batch jobs take turns in their lane (column lane), so QUEUED also covers a job waiting for the one before it. Select a row and open that job's frozen result."),
        DT::DTOutput(ns("jobs_table")), actionButton(ns("open_dashboard_job"), "Open selected job"),
        h5("Latest batch outcomes"), uiOutput(ns("batch_status")), DT::DTOutput(ns("batch_outcomes")),
        downloadButton(ns("download_batch"), "Batch outcomes CSV"),
        helpText("Partial failures are retained per input line. Resolve ambiguous alleles before resubmitting only those lines. Inspect an uncertain submission's own receipt before retrying; successful jobs are never rolled back.")),
      bslib::nav_panel("Genotype association",
        h5("Splice-site bin ratio · 1 − intron reads / exon reads ~ ALT dosage"),
        uiOutput(ns("bin_ratio_status")),
        DT::DTOutput(ns("bin_ratio_table")),
        div(class = "regshiny-actions", downloadButton(ns("download_bin_ratio"), "Bin ratio CSV")),
        uiOutput(ns("bin_ratio_plot_ui")),
        tags$details(class = "regshiny-definitions", tags$summary("Bin ratio definitions, bin_check and status rules"),
          uiOutput(ns("bin_ratio_legend"))),
        hr(),
        h5("Model 1 · junction reads per 100 reads ~ additive ALT dosage"),
        uiOutput(ns("association_status")),
        DT::DTOutput(ns("association")),
        div(class = "regshiny-actions", downloadButton(ns("download_association"), "Association CSV")),
        uiOutput(ns("association_plot_ui")),
        p("Each observed intron boundary pair (strands combined) is tested separately by ordinary least squares across successful samples: rate = 100 × exact junction reads / denominator reads, where denominator reads are the sample's retained alignments overlapping the analysis interval. Dosage counts ALT alleles in a biallelic diploid DNA genotype; samples without a usable dosage or below the minimum denominator are excluded from every pair."),
        tags$details(class = "regshiny-definitions", tags$summary("Junction model status rules and column definitions"),
          uiOutput(ns("association_legend"))),
        p("Unadjusted model: no age, sex, batch, genetic PCs or relatedness. FHS participants are related, so p-values are nominal and may be anti-conservative. q_value_bh is Benjamini–Hochberg over the OK rows of this result only, not across batch variants. OK means the pair passed every gate and was fitted; it does not mean significant, and no significance cutoff is applied. This is not formal PSI or causal inference."),
        p("With few carriers or a junction seen in few samples, the t-test p-value can be far too small. p_permutation shuffles dosage across the analysed samples and does not rely on normality or equal variance; read it next to p_value, and treat rows with a caution flag by p_permutation. For a model with covariates or kinship, export the per-sample tables from Export and provenance.")),
      bslib::nav_menu("Molecular evidence",
        bslib::nav_panel("Junctions", DT::DTOutput(ns("junctions")),
          p("Intron boundaries are 1-based and inclusive. count_sum is total retained alignment support; count_mean is support per successful RNA sample under the submitted sample scope."),
          uiOutput(ns("junction_scope_note"))),
        bslib::nav_panel("Variant interpretation", interpretation_ui(ns("interpretation"))),
        bslib::nav_panel("GENCODE", annotation_detail_ui(ns("annotation"))),
        bslib::nav_panel("RNA allele evidence",
          uiOutput(ns("rna_status")),
          splice_evidence_ui(ns("splice")),
          h5("RNA base observations at the selected variant"),
          DT::DTOutput(ns("rna_bases")),
          p("Inspect the exclusion columns: no valid base observations can reflect lack of overlap, a skipped intron / deletion, low base quality, or missing sequence / quality. Missing RNA base data is distinguished from an observed zero."),
          p("Base observations use retained RNA alignments at the selected SNV position; this is not a variant caller. They describe RNA evidence and do not replace the DNA genotype call. Zero observations can reflect no RNA coverage and do not establish absence of a DNA mutation. Indel / symbolic-allele base comparison is unavailable."))
      ),
      bslib::nav_menu("Audit and exports",
        bslib::nav_panel("DNA calls and sample audit",
          h5("Selected RNA samples · successes and failures"), DT::DTOutput(ns("samples")),
          h5("All DNA calls at the selected record"), DT::DTOutput(ns("genotypes")),
          p("raw_gt preserves the VCF call, including phasing and missing alleles. Comparison groups combine allele order / phase while retaining haploid, multiallelic and incomplete calls as distinct labels.")),
        bslib::nav_panel("Export and provenance",
          uiOutput(ns("workspace_history")),
          downloadButton(ns("download_groups"), "Genotype counts CSV"),
          downloadButton(ns("download_junctions"), "Junctions CSV"),
          downloadButton(ns("download_depth"), "Depth TSV"),
          downloadButton(ns("download_rna"), "RNA bases CSV"),
          downloadButton(ns("download_samples"), "Sample audit CSV"),
          downloadButton(ns("download_genotypes"), "DNA calls CSV"),
          downloadButton(ns("download_sample_junctions"), "Per-sample junction counts CSV"),
          downloadButton(ns("download_sample_bins"), "Per-sample bin counts CSV"),
          downloadButton(ns("download_audit"), "Parameters / provenance JSON"),
          helpText("The two per-sample tables hold what Model 1 fits (one row per successful sample and junction pair or splice site, zeros included), for fitting a model with covariates or kinship outside the app."),
          hr(), uiOutput(ns("job_files")), verbatimTextOutput(ns("audit")),
          p("Exports include controlled sample metadata. Use them within the project's authorized data environment.")),
        bslib::nav_panel("Scope",
          p("This extends Reg_Shiny from a fixed candidate list to indexed WGS VCF coordinate lookup with explicitly matched RNA BAMs. Only records present in the configured VCFs can be found. No record found does not establish a reference genotype or absence of variation."),
          p("The declared assembly must match across VCFs, BAMs and sample manifests. The app checks available contig lengths; it does not perform liftOver or prove sequence-level reference identity."),
          p("The default processes all matched RNA BAMs with complete DNA genotype calls in a persistent SCC job. Optional preview uses a deterministic bounded subset. Missing and partial DNA calls remain in the audit with unavailable RNA evidence. An interval is limited to 249,999 bp in this interface and 100,000 candidate alignments per sample. Limit failures remain failures; they never trigger silent sample reduction."),
          p("Use the shared project launcher through SCC's authenticated environment. The app does not supply its own authentication and must not be exposed directly to the public internet. Input VCF and BAM files are read only."),
          p("The Single BAM / demo tab preserves direct interval exploration and exact / near target-junction metrics. Neither mode provides formal PSI or causal inference.")))
    )
  )
}

variant_server <- function(id, backend, resources, backend_file, variant_file,
                           job_api = NULL, job_source = NULL, job_root = NULL,
                           annotation_resources = NULL, annotation_file = NULL,
                           splice_reference = NULL, splice_file = NULL, interpretation_file = NULL,
                           source_identity = NULL, is_active = reactive(TRUE)) {
  force(resources); force(source_identity)
  shiny::moduleServer(id, function(input, output, session) {
    resource_ok <- !inherits(resources, "error")
    # The selected GENCODE release (value or function). It drives annotation
    # views and the sites listed for new comparisons; saved jobs keep theirs.
    annotation_now <- if (is.function(annotation_resources)) annotation_resources else {
      fixed <- annotation_resources; function() fixed }
    gencode_label <- reactive({ a <- annotation_now()
      if (is.list(a) && !inherits(a, "error") && length(a$release) == 1L) paste0("GENCODE v", a$release) else "GENCODE" })
    output$resource_status <- renderUI({
      if (!resource_ok) return(div(class = "alert alert-warning",
        "WGS resources are unavailable: ", conditionMessage(resources),
        " The Single BAM / demo tab remains available."))
      tagList(if (!is.null(source_identity)) helpText(paste("Dataset:", source_identity$label, "·", source_identity$id)),
        strong(paste("Declared assembly:", resources$build)),
        helpText(paste("Configured chromosomes:", paste(resources$vcf_registry$chrom, collapse = ", "))),
        helpText(paste("Explicit RNA sample mappings:", nrow(resources$samples))),
        helpText("Reference identity is declared in the resource manifests; available contig lengths are checked during analysis."))
    })
    lookup_query <- reactiveVal(NULL)
    lookup_revision <- reactiveVal(0L)
    lookup_task <- shiny::ExtendedTask$new(function(res, query, source_file, variant_source) {
      promises::future_promise({
        e <- new.env(parent = globalenv())
        sys.source(source_file, envir = e)
        sys.source(variant_source, envir = e)
        list(query = query, records = e$lookup_variants(res, query))
      }, seed = TRUE)
    }) |> bslib::bind_task_button("lookup")
    start_lookup <- function(query) {
      req(is_active())
      if (!resource_ok) {
        showNotification(conditionMessage(resources), type = "error", duration = 10)
        bslib::update_task_button("lookup", state = "ready", session = session)
        return()
      }
      query <- trimws(query)
      if (length(query) != 1L || !nzchar(query)) {
        showNotification("Enter a variant coordinate such as chr1:123456.", type = "error")
        bslib::update_task_button("lookup", state = "ready", session = session)
        return()
      }
      lookup_query(query)
      lookup_revision(lookup_revision() + 1L)
      updateSelectInput(session, "record", choices = character())
      lookup_task$invoke(resources, query, backend_file, variant_file)
    }
    observeEvent(input$lookup, start_lookup(input$query))
    records <- reactive({
      req(is_active())
      value <- lookup_task$result()
      req(identical(value$query, lookup_query()))
      value$records
    })
    observeEvent(lookup_task$status(), {
      req(is_active())
      if (lookup_task$status() != "success") return()
      rows <- records()
      labels <- if (nrow(rows)) paste0(rows$chrom, ":", rows$pos1, " ", rows$ref, " > ", rows$alt,
        " | ", rows$id, " | FILTER=", rows$filter) else character()
      # Multiple exact-position records require an explicit allele choice.
      values <- as.character(rows$record_id)
      choices <- if (length(values) > 1L) c("Select a REF / ALT record" = "", stats::setNames(values, labels)) else stats::setNames(values, labels)
      updateSelectInput(session, "record", choices = choices, selected = if (length(values) == 1L) values else "")
    }, ignoreInit = TRUE)
    output$lookup_status <- renderUI({
      s <- lookup_task$status()
      if (s == "initial") return(p("Search for a WGS coordinate to load the DNA variant record, then compare the matched RNA samples."))
      if (s == "running") return(div(class = "alert alert-info", "Looking up the submitted coordinate in indexed VCF data..."))
      if (s == "error") {
        msg <- tryCatch(lookup_task$result(), error = function(e) conditionMessage(e))
        return(div(class = "alert alert-danger", "Variant lookup failed: ", as.character(msg)))
      }
      rows <- records()
      if (!identical(trimws(input$query), lookup_query()))
        return(div(class = "alert alert-warning", "The coordinate input has changed. Run Find variant before comparing the new coordinate."))
      if (!nrow(rows)) return(div(class = "alert alert-warning", "No VCF record has this exact position / allele combination. This is not evidence of a reference genotype or absence of variation."))
      div(class = "alert alert-info", nrow(rows), " matching record(s). ",
        if (nrow(rows) > 1L) "Choose the intended REF / ALT record explicitly." else "The exact REF / ALT record is selected.")
    })
    selected_record <- reactive({
      rows <- records()
      req(length(input$record) == 1L, nzchar(input$record))
      out <- rows[as.character(rows$record_id) == input$record, , drop = FALSE]
      validate(need(nrow(out) == 1L, "Select exactly one REF / ALT record."))
      out
    })
    # Splice-site bin ratio: every GENCODE site near the selected record.
    ratio_supported <- is.function(backend$variant_bin_ratio_candidates)
    annotation_api <- if (ratio_supported && length(annotation_file) == 1L && file.exists(annotation_file)) {
      a <- new.env(parent = globalenv()); sys.source(annotation_file, envir = a); a
    } else NULL
    bin_widths <- function() {
      if (!isTRUE(input$bin_ratio)) return(NULL)
      list(intron_width = backend$int_scalar(input$intron_bin, "Intron bin width", 1, 1000),
           exon_width = backend$int_scalar(input$exon_bin, "Exon bin width", 1, 1000),
           min_exon_reads = backend$int_scalar(input$min_exon_reads, "Minimum exon-bin reads", 1, 1e6))
    }
    bin_candidates <- reactive({
      v <- selected_record()
      w <- tryCatch(bin_widths(), error = function(e) e)
      tryCatch({
        if (inherits(w, "error")) stop(conditionMessage(w))
        res <- annotation_now()
        if (is.null(annotation_api) || is.null(res) || inherits(res, "error"))
          stop(gencode_label(), " annotation is unavailable, so no splice sites can be listed and the bin ratio is not computed.",
               if (inherits(res, "error")) paste0(" ", conditionMessage(res)) else "")
        d <- backend$variant_bin_ratio_defaults()$max_site_distance
        reach <- d + max(if (is.null(w)) 25L else c(w$intron_width, w$exon_width))
        q <- annotation_api$query_annotation(res, v$chrom[[1L]], max(1, v$pos1[[1L]] - reach),
                                             v$pos1[[1L]] + reach, build = v$build[[1L]])
        if (is.null(w)) w <- backend$variant_bin_ratio_defaults()
        backend$variant_bin_ratio_candidates(q, v$chrom[[1L]], v$pos1[[1L]], w$intron_width, w$exon_width)
      }, error = function(e) e)
    })
    output$bin_sites_ui <- renderUI({
      req(ratio_supported)
      if (!isTRUE(input$bin_ratio)) return(helpText("Not computed for new comparisons."))
      cand <- tryCatch(bin_candidates(), error = function(e) NULL)
      d <- backend$variant_bin_ratio_defaults()$max_site_distance
      strand_note <- if (identical(input$strand_mode, "XS"))
        "XS mode: reads of all strands are counted, because XS tags exist only on spliced reads." else
        paste0(input$strand_mode, " mode: only reads inferred on the site's strand are counted; unknown strand (?) is excluded.")
      body <- if (is.null(cand)) paste0("Find and select a variant to list its ", gencode_label(), " splice sites.") else
        if (inherits(cand, "error")) conditionMessage(cand) else if (!nrow(cand))
          paste0("No ", gencode_label(), " splice site within ", d, " bp; the ratio will not be computed.") else {
          w <- tryCatch(bin_widths(), error = function(e) NULL)
          check <- if (is.null(w)) rep("", nrow(cand)) else backend$variant_bin_check(cand, w$intron_width, w$exon_width)
          tags$ul(class = "regshiny-site-list", lapply(seq_len(nrow(cand)), function(i) tags$li(sprintf("%s %s %d · %d bp away%s",
            cand$splice_site_type[[i]], cand$strand[[i]], cand$splice_site_position[[i]], cand$distance[[i]],
            if (nzchar(check[[i]]) && check[[i]] != "OK") paste0(" · ", check[[i]]) else ""))))
        }
      if (is.character(body)) body <- helpText(body)
      tagList(helpText(paste0("Every ", gencode_label(), " donor/acceptor within ", d,
        " bp is computed, one row per site. Reads are the retained reads used for depth, junctions and the denominator.")),
        body, helpText(strand_note))
    })
    bin_ratio_choice <- function(variant, cfg) {
      if (!ratio_supported) return(NULL)
      w <- bin_widths()
      if (is.null(w)) return(NULL)
      cand <- bin_candidates()
      if (inherits(cand, "error")) return(NULL)
      backend$variant_bin_ratio_config(cand, cfg, variant$pos1[[1L]], w$intron_width, w$exon_width, w$min_exon_reads,
        note = if (nrow(cand)) "" else "No GENCODE splice site within the search distance.",
        annotation_release = annotation_now()$release)
    }
    controls <- reactive(list(query = trimws(input$query), record_id = input$record, lookup_revision = lookup_revision(),
      data_source_id = if (!is.null(source_identity)) source_identity$id else NULL,
      sampling_mode = if (is.null(input$sampling_mode)) "all" else input$sampling_mode,
      flank = input$flank, sample_cap = if (identical(input$sampling_mode, "preview")) input$sample_cap else NULL, mapq = input$mapq,
      baseq = input$baseq, anchor = input$anchor, min_intron = input$min_intron,
      max_intron = input$max_intron, strand_mode = input$strand_mode,
      exclude_duplicates = input$exclude_dup, nh1_only = input$nh1,
      bin_ratio = input$bin_ratio, intron_bin = input$intron_bin, exon_bin = input$exon_bin,
      min_exon_reads = input$min_exon_reads))
    launched_controls <- reactiveVal(NULL)
    launched_config <- reactiveVal(NULL)
    active_mode <- reactiveVal(NULL)
    active_job <- reactiveVal(NULL)
    active_job_variant <- reactiveVal(NULL)
    restored_job <- reactiveVal(FALSE)
    full_result <- reactiveVal(NULL)
    full_result_error <- reactiveVal(NULL)
    loaded_job <- reactiveVal(NULL)
    view_revision <- reactiveVal(0L)
    single_revision <- reactiveVal(0L)
    single_submission <- reactiveVal(NULL)
    single_receipt <- reactiveVal(NULL)
    observeEvent(is_active(), {
      if (!isTRUE(is_active())) {
        # Release loaded full results and stop polling; the scheduler job itself
        # remains under its original immutable dataset and is never cancelled.
        full_result(NULL); full_result_error(NULL); active_job(NULL); loaded_job(NULL)
      }
    })
    results_stale <- reactive(!identical(controls(), launched_controls()))
    single_submit_task <- shiny::ExtendedTask$new(function(res, variant, cfg, frozen_controls,
      source_file, variant_source, jobs_source, root, serial, view_token) {
      promises::future_promise({
        outcome <- tryCatch({
          e <- new.env(parent = globalenv())
          sys.source(source_file, envir = e); sys.source(variant_source, envir = e); sys.source(jobs_source, envir = e)
          receipt <- e$submit_variant_job(res, variant, cfg, backend_file = source_file,
            variant_file = variant_source, job_source = jobs_source, job_root = root, ui_controls = frozen_controls)
          if (length(receipt$job_dir) != 1L || !nzchar(receipt$job_dir)) stop("Submission did not return an independent job directory.")
          list(ok = TRUE, receipt = receipt)
        }, error = function(e) list(ok = FALSE, message = conditionMessage(e),
          job_dir = e$job_dir, status = e$status))
        c(outcome, list(variant = variant, cfg = cfg, controls = frozen_controls,
          revision = serial, view_token = view_token))
      }, seed = TRUE)
    })
    observeEvent(single_submit_task$status(), {
      req(is_active())
      status <- single_submit_task$status()
      if (!status %in% c("success", "error")) return()
      bslib::update_task_button("run", state = "ready", session = session)
      if (status == "error") return()
      value <- single_submit_task$result()
      if (!identical(value$revision, single_revision())) return()
      single_receipt(value)
      refresh_job_list()
      # An A receipt cannot replace a B query, a manually opened result, or a
      # newer source/view intent that changed while matching/qsub was running.
      if (isTRUE(value$ok) && identical(controls(), value$controls) && identical(view_revision(), value$view_token)) {
        launched_controls(value$controls); launched_config(value$cfg); restored_job(FALSE)
        active_mode("all"); active_job(value$receipt$job_dir); active_job_variant(value$variant)
        full_result(NULL); full_result_error(NULL); loaded_job(NULL)
      }
    }, ignoreInit = TRUE)
    output$submission_status <- renderUI({
      pending <- single_submission()
      if (is.null(pending)) return(NULL)
      s <- single_submit_task$status()
      label <- paste(pending$variant$chrom, pending$variant$pos1, pending$variant$ref, pending$variant$alt, sep = ":")
      if (s == "running") return(div(class = "alert alert-info", "Submitting ", label,
        " as an independent 16-core full job. Its allele record and filters are frozen; other lookups remain available."))
      if (s == "error") {
        message <- tryCatch(single_submit_task$result(), error = function(e) conditionMessage(e))
        return(div(class = "alert alert-warning", "Submission failed for ", label, ": ", as.character(message)))
      }
      receipt <- single_receipt()
      if (is.null(receipt)) return(NULL)
      if (!isTRUE(receipt$ok)) return(div(class = "alert alert-warning", "Submission failed for ", label, ": ", receipt$message,
        if (!is.null(receipt$job_dir)) paste0(" Inspect its own receipt/logs: ", receipt$job_dir)))
      div(class = "alert alert-success", "Submitted ", label, " · job ", receipt$receipt$job_id,
        " · 16 cores requested for this variant. Open it from Jobs if another query or result is now selected.")
    })
    store <- snapshot_store(if (length(job_root) == 1L && dir.exists(job_root)) dirname(job_root), "wgs-preview")
    restored_preview <- reactiveVal(NULL)
    analysis_task <- shiny::ExtendedTask$new(function(res, variant, cfg, cap, source_file, variant_source, store, frozen_controls) {
      promises::future_promise({
        e <- new.env(parent = globalenv())
        sys.source(source_file, envir = e)
        sys.source(variant_source, envir = e)
        result <- e$analyze_variant(res, variant, cfg, max_per_group = cap, sampling_mode = "preview")
        label <- paste(variant$chrom, variant$pos1, variant$ref, variant$alt, sep = "-")
        snapshot_save(result, store, cfg$data_source_id, label, list(config = cfg, controls = frozen_controls))
      }, seed = TRUE)
    }) |> bslib::bind_task_button("run")
    snapshot_controls(input, output, session, store, source_identity$id, analysis_task, is_active, function(saved) {
      view_revision(view_revision() + 1L)
      launched_controls(saved$settings$controls)
      launched_config(saved$settings$config)
      restored_job(TRUE)
      active_mode("preview")
      active_job(NULL)
      loaded_job(NULL)
      restored_preview(saved$result)
    })
    observeEvent(input$run, {
      req(is_active())
      problem <- tryCatch({
        if (!resource_ok) stop(conditionMessage(resources))
        if (lookup_task$status() != "success" || !identical(trimws(input$query), lookup_query()))
          stop("Run Find variant for the current coordinate first.")
        rows <- records()
        if (length(input$record) != 1L || !nzchar(input$record)) stop("Select a REF / ALT record first.")
        variant <- rows[as.character(rows$record_id) == input$record, , drop = FALSE]
        if (nrow(variant) != 1L) stop("Select exactly one returned REF / ALT record.")
        flank <- backend$int_scalar(input$flank, "Flank", 50, 124999)
        mode <- if (is.null(input$sampling_mode)) "all" else input$sampling_mode
        if (!mode %in% c("all", "preview")) stop("Select All matched BAMs or the optional preview.")
        cap <- if (identical(mode, "preview")) backend$int_scalar(input$sample_cap, "Samples per genotype", 1, 10) else NULL
        end1 <- variant$pos1[[1L]] + flank
        if ("contig_length" %in% names(variant) && is.finite(variant$contig_length[[1L]]))
          end1 <- min(end1, variant$contig_length[[1L]])
        cfg <- list(demo = FALSE, bam = "", chrom = variant$chrom[[1L]],
          start1 = max(1, variant$pos1[[1L]] - flank), end1 = end1,
          mapq = input$mapq, baseq = input$baseq, anchor = input$anchor,
          min_intron = input$min_intron, max_intron = input$max_intron,
          strand_mode = input$strand_mode, exclude_duplicates = input$exclude_dup, nh1_only = input$nh1)
        cfg <- backend$validate_config(cfg)
        cfg$bin_ratio <- bin_ratio_choice(variant, cfg)
        if (!is.null(source_identity)) {
          cfg$data_source_id <- source_identity$id
          cfg$data_source_label <- source_identity$label
        }
        if (identical(mode, "all")) {
          if (is.null(job_api)) stop("Persistent SCC full-comparison jobs are not configured. No preview or sampling has been substituted.")
          single_revision(single_revision() + 1L); view_revision(view_revision() + 1L)
          single_submission(list(variant = variant, cfg = cfg, controls = controls(), revision = single_revision()))
          single_receipt(NULL)
          bslib::update_task_button("run", state = "busy", session = session)
          single_submit_task$invoke(resources, variant, cfg, controls(), backend_file, variant_file,
            job_source, job_root, single_revision(), view_revision())
        } else {
          view_revision(view_revision() + 1L)
          launched_controls(controls()); launched_config(cfg); restored_job(FALSE)
          active_mode("preview")
          active_job(NULL)
          restored_preview(NULL)
          analysis_task$invoke(resources, variant, cfg, cap, backend_file, variant_file, store, controls())
        }
        NULL
      }, error = function(e) conditionMessage(e))
      if (!is.null(problem)) {
        showNotification(problem, type = "error", duration = 10)
        bslib::update_task_button("run", state = "ready", session = session)
      }
    })
    job_list <- reactiveVal(data.frame(job_dir = character(), label = character()))
    dashboard_revision <- reactiveVal(0L)
    dashboard_selected <- reactiveVal(NULL)
    selected_logs <- reactiveVal(NULL)
    batch_snapshot <- reactiveVal(NULL)
    batch_task <- shiny::ExtendedTask$new(function(res, lines, settings, identity, frozen_controls,
      source_file, variant_source, jobs_source, root, annotation_res = NULL, annotation_source = NULL,
      lanes = variant_batch_lanes_default()) {
      promises::future_promise({
        e <- new.env(parent = globalenv())
        sys.source(source_file, envir = e); sys.source(variant_source, envir = e); sys.source(jobs_source, envir = e)
        resolver <- if (length(annotation_source) == 1L && file.exists(annotation_source) &&
                        !is.null(annotation_res) && !inherits(annotation_res, "error")) {
          a <- new.env(parent = globalenv()); sys.source(annotation_source, envir = a)
          structure(function(v, widths) {
            reach <- e$variant_bin_ratio_defaults()$max_site_distance + max(widths$intron_width, widths$exon_width)
            q <- a$query_annotation(annotation_res, v$chrom[[1L]], max(1, v$pos1[[1L]] - reach), v$pos1[[1L]] + reach, build = v$build[[1L]])
            e$variant_bin_ratio_candidates(q, v$chrom[[1L]], v$pos1[[1L]], widths$intron_width, widths$exon_width)
          }, release = annotation_res$release)
        } else NULL
        variant_batch_submit(e, res, lines, settings, identity, source_file, variant_source, jobs_source, root, frozen_controls,
                             site_resolver = resolver, lanes = lanes)
      }, seed = TRUE)
    }) |> bslib::bind_task_button("batch_submit")
    batch_review <- reactiveVal(NULL)
    batch_review_error <- reactiveVal(NULL)
    batch_inputs <- function() {
      if (!resource_ok) stop(conditionMessage(resources))
      if (is.null(job_api)) stop("Persistent SCC jobs are not configured.")
      raw <- strsplit(if (is.null(input$batch_queries)) "" else input$batch_queries, "\n", fixed = TRUE)[[1L]]
      # Optional per-line "site=none" skips the splice-site bin ratio for that line.
      tokens <- strsplit(trimws(raw), "[[:space:]]+")
      site <- vapply(tokens, function(x) { hit <- grep("^site=", x, value = TRUE, ignore.case = TRUE)
        if (length(hit)) sub("^site=", "", hit[[1L]], ignore.case = TRUE) else NA_character_ }, character(1))
      query <- vapply(tokens, function(x) paste(x[!grepl("^site=", x, ignore.case = TRUE)], collapse = " "), character(1))
      rows <- data.frame(input_line = seq_along(raw), query = trimws(query), site_spec = site, stringsAsFactors = FALSE)
      rows <- rows[nzchar(rows$query), , drop = FALSE]
      if (!nrow(rows)) stop("Enter at least one variant coordinate, one per line.")
      flank <- backend$int_scalar(input$flank, "Flank", 50, 124999)
      settings <- list(demo = FALSE, bam = "", chrom = "validation", start1 = 1L, end1 = 101L,
        mapq = input$mapq, baseq = input$baseq, anchor = input$anchor, min_intron = input$min_intron,
        max_intron = input$max_intron, strand_mode = input$strand_mode,
        exclude_duplicates = input$exclude_dup, nh1_only = input$nh1)
      settings <- backend$validate_config(settings); settings$flank <- flank
      settings$bin_ratio_settings <- if (ratio_supported) bin_widths() else NULL
      frozen <- controls(); frozen$sampling_mode <- "all"; frozen$sample_cap <- NULL
      lanes <- backend$int_scalar(if (is.null(input$batch_lanes)) variant_batch_lanes_default() else input$batch_lanes,
        "Variants running at the same time", 1, 16)
      list(lines = rows, settings = settings, controls = frozen, lanes = lanes)
    }
    observeEvent(input$show_jobs, {
      req(is_active())
      bslib::nav_select("result_tabs", "Jobs", session = session)
    })
    observeEvent(input$batch_submit, {
      req(is_active())
      if (batch_task$status() == "running") return()
      batch_review(NULL); batch_review_error(NULL)
      tryCatch({
        snapshot <- batch_inputs()
        batch_review(snapshot)
        maximum_jobs <- length(unique(snapshot$lines$query))
        bslib::nav_select("result_tabs", "Jobs", session = session)
        showModal(modalDialog(title = "Review full-cohort batch resource request", size = "l", easyClose = FALSE,
          p(strong("No jobs have been submitted by this review.")),
          p("Dataset: ", if (is.null(source_identity)) "Current configured dataset" else source_identity$label,
            " · assembly: ", resources$build),
          p(nrow(snapshot$lines), " non-empty input lines; ", maximum_jobs, " unique query strings."),
          div(class = "alert alert-warning",
            strong(paste0("Up to ", maximum_jobs, " independent jobs × 16 cores = ", 16 * maximum_jobs, " requested cores.")),
            p(paste0("At most ", snapshot$lanes, " of them run at the same time (", 16 * min(snapshot$lanes, maximum_jobs),
              " cores in use); the others wait in the scheduler queue and start automatically when a lane is free. Lanes are shared with your earlier batches that are still running.")),
            p("This is an upper bound, not a validated variant count or a promise of simultaneous allocation. Exact VCF lookup, allele ambiguity, record-level deduplication and source checks run after confirmation; they can reduce the submitted job count.")),
          p("All matched BAMs with complete DNA calls. Analysis flank: ±", snapshot$settings$flank, " bp."),
          tags$details(tags$summary("Review query lines and frozen filters"),
            tags$pre(paste(snapshot$lines$query, collapse = "\n")),
            tags$pre(paste(capture.output(str(snapshot$settings)), collapse = "\n"))),
          p("Each accepted job persists independently of this browser. Previously submitted jobs are not cancelled or rolled back. This review does not detect duplicates in your earlier batches."),
          footer = tagList(actionButton(session$ns("batch_cancel"), "Back without submitting"),
            actionButton(session$ns("batch_confirm"), "Confirm and submit full jobs", class = "btn-primary"))))
      }, error = function(e) batch_review_error(conditionMessage(e)))
      bslib::update_task_button("batch_submit", state = "ready", session = session)
    })
    observeEvent(input$batch_cancel, {
      req(is_active())
      batch_review(NULL); batch_review_error(NULL)
      removeModal()
    })
    observeEvent(is_active(), {
      if (!isTRUE(is_active()) && !is.null(batch_review())) {
        batch_review(NULL)
        removeModal()
      }
    })
    observeEvent(input$batch_confirm, {
      req(is_active())
      # The server, not just the confirmation dialog, prevents unreviewed,
      # stale and repeated submissions. Consume approval before any side effect.
      if (batch_task$status() == "running") return()
      snapshot <- batch_review()
      batch_review(NULL)
      removeModal()
      problem <- tryCatch({
        if (is.null(snapshot)) stop("Review the batch before confirming a submission.")
        if (!identical(snapshot, batch_inputs()))
          stop("Inputs changed after review. Review the batch and resources again; no new jobs were submitted.")
        batch_review_error(NULL)
        batch_snapshot(snapshot)
        bslib::update_task_button("batch_submit", state = "busy", session = session)
        batch_task$invoke(resources, snapshot$lines, snapshot$settings, source_identity, snapshot$controls,
          backend_file, variant_file, job_source, job_root, annotation_now(), annotation_file, snapshot$lanes)
        NULL
      }, error = function(e) conditionMessage(e))
      if (!is.null(problem)) {
        batch_review_error(problem)
        bslib::update_task_button("batch_submit", state = "ready", session = session)
      }
    })
    output$batch_review_status <- renderUI({
      if (!is.null(batch_review_error())) return(div(class = "alert alert-warning", batch_review_error()))
      if (!is.null(batch_review())) return(p("Resource review is open. No new jobs have been submitted; confirm or go back."))
      p("Review first, then confirm. Each resolved variant requests its own 16 cores and waits for a free lane.")
    })
    observeEvent(batch_task$status(), {
      req(is_active())
      if (batch_task$status() == "success") refresh_job_list()
    }, ignoreInit = TRUE)
    batch_outcomes <- reactive({req(is_active()); batch_task$result()})
    output$batch_status <- renderUI({
      s <- batch_task$status()
      if (s == "initial") return(p("Enter multiple coordinates in Batch variants to submit independent full jobs."))
      if (s == "running") return(div(class = "alert alert-info", "Resolving and submitting the frozen batch. Each successful line becomes a separate 16-core job in the next lane; jobs may start while later lines are being checked. Keep this session open until every line is submitted."))
      if (s == "error") {
        message <- tryCatch(batch_task$result(), error = function(e) conditionMessage(e))
        return(div(class = "alert alert-warning", "Batch orchestration failed: ", as.character(message), ". Inspect Jobs for any submissions already accepted before retrying."))
      }
      rows <- batch_outcomes(); ok <- sum(rows$outcome == "SUBMITTED"); duplicate <- sum(rows$outcome == "DUPLICATE_IN_BATCH")
      failed <- nrow(rows) - ok - duplicate
      div(class = if (failed) "alert alert-warning" else "alert alert-success",
        ok, " independent jobs submitted; ", duplicate, " duplicate records skipped; ", failed,
        " lines unresolved or failed. Each submitted variant has its own 16-core request and saved result; Batch progress shows how many are running and waiting.")
    })
    output$batch_outcomes <- DT::renderDT(batch_outcomes(), rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE))
    output$download_batch <- downloadHandler("variant_batch_outcomes.csv", function(file)
      utils::write.csv(batch_outcomes(), file, row.names = FALSE, na = "NA"))
    output$batch_progress <- renderUI({
      req(is_active())
      x <- variant_batch_progress(job_dashboard())
      if (!nrow(x)) return(p("No batch jobs yet. Jobs submitted from Batch variants are grouped here."))
      shown <- utils::head(x, 5L)
      lines <- lapply(seq_len(nrow(shown)), function(i) {
        r <- shown[i, ]
        finished <- r$complete + r$complete_with_failures
        tags$li(strong(r$batch), ": ", finished, " of ", r$jobs, " finished",
          if (r$complete_with_failures) paste0(" (", r$complete_with_failures, " with failed samples)"),
          " · ", r$running, " running · ", r$waiting, " waiting",
          if (r$failed) tagList(" · ", strong(paste(r$failed, "failed or not submitted"))),
          if (r$resumable) paste0(" (", r$resumable, " can be resumed)"))
      })
      attention <- sum(shown$failed) > 0
      div(class = paste("alert", if (attention) "alert-warning" else if (sum(shown$running + shown$waiting)) "alert-info" else "alert-success"),
        tags$ul(class = "mb-0", lines),
        if (nrow(x) > nrow(shown)) p(class = "mb-0", nrow(x) - nrow(shown), " older batches are listed in the table below."))
    })
    resume_batch_result <- reactiveVal(NULL)
    resume_batch_task <- shiny::ExtendedTask$new(function(paths, root, source_file, variant_source, jobs_source, identity) {
      promises::future_promise({
        e <- new.env(parent = globalenv())
        sys.source(source_file, envir = e); sys.source(variant_source, envir = e); sys.source(jobs_source, envir = e)
        do.call(rbind, lapply(paths, function(path) {
          problem <- tryCatch({
            state <- e$read_variant_job(path, job_root = root)
            if (!is.null(identity) && !identical(state$request$cfg$data_source_id, identity$id))
              stop("The saved job belongs to a different dataset.")
            e$resume_variant_job(path, job_root = root); NA_character_
          }, error = function(e) conditionMessage(e))
          data.frame(job_dir = path, resumed = is.na(problem), message = if (is.na(problem)) "" else problem, stringsAsFactors = FALSE)
        }))
      }, seed = TRUE)
    }) |> bslib::bind_task_button("resume_batch")
    observeEvent(input$resume_batch, {
      req(is_active())
      rows <- tryCatch(job_dashboard(), error = function(e) NULL)
      paths <- if (is.data.frame(rows) && all(c("batch", "status") %in% names(rows)))
        rows$job_dir[!is.na(rows$batch) & nzchar(rows$batch) & rows$status %in% c("FAILED", "INTERRUPTED")] else character()
      if (is.null(job_api) || !length(paths)) {
        resume_batch_result(data.frame(job_dir = character(), resumed = logical(), message = character()))
        bslib::update_task_button("resume_batch", state = "ready", session = session)
        return()
      }
      resume_batch_result(NULL)
      resume_batch_task$invoke(paths, job_root, backend_file, variant_file, job_source, source_identity)
    })
    observeEvent(resume_batch_task$status(), {
      req(is_active())
      if (resume_batch_task$status() != "success") return()
      resume_batch_result(resume_batch_task$result())
      refresh_job_list()
    }, ignoreInit = TRUE)
    output$resume_batch_status <- renderUI({
      state <- resume_batch_task$status()
      if (state == "running") return(div(class = "alert alert-info", "Resuming failed and interrupted batch jobs; each returns to its lane and reuses its verified checkpoints."))
      if (state == "error") {
        message <- tryCatch(resume_batch_task$result(), error = function(e) conditionMessage(e))
        return(div(class = "alert alert-warning", "Batch resume failed: ", as.character(message)))
      }
      x <- resume_batch_result()
      if (is.null(x)) return(NULL)
      if (!nrow(x)) return(p("No failed or interrupted batch job to resume."))
      bad <- x[!x$resumed, , drop = FALSE]
      div(class = if (nrow(bad)) "alert alert-warning" else "alert alert-success",
        sum(x$resumed), " batch jobs resumed.",
        if (nrow(bad)) tagList(" ", nrow(bad), " could not be resumed: ",
          tags$ul(class = "mb-0", lapply(seq_len(nrow(bad)), function(i) tags$li(basename(bad$job_dir[[i]]), ": ", bad$message[[i]])))))
    })
    # The choices last sent to the saved-job selector. With hundreds of jobs the
    # dashboard changes every few seconds (progress counts); the selector is
    # sent again only when a job appears, disappears or changes status.
    saved_job_choices <- reactiveVal(NULL)
    refresh_job_list <- function() {
      if (is.null(job_api) || !isTRUE(isolate(is_active()))) return(invisible(NULL))
      found <- tryCatch(job_api$list_variant_jobs(job_root), error = function(e) e)
      if (inherits(found, "error")) {
        showNotification(paste("Cannot list saved jobs:", conditionMessage(found)), type = "error")
        return(invisible(NULL))
      }
      job_list(found)
      dashboard_revision(isolate(dashboard_revision()) + 1L)
      choices <- if (nrow(found)) stats::setNames(found$job_dir, found$label) else character()
      saved_job_choices(choices)
      updateSelectInput(session, "saved_job", choices = choices,
        selected = if (!is.null(active_job()) && active_job() %in% found$job_dir) active_job() else NULL)
      invisible(found)
    }
    observeEvent(input$refresh_jobs, refresh_job_list())
    observeEvent(TRUE, refresh_job_list(), once = TRUE)
    dashboard_cache <- new.env(parent = emptyenv())
    dashboard_cache$value <- data.frame(job_dir = character(), label = character())
    job_dashboard <- reactivePoll(10000, session,
      checkFunc = function() {
        dashboard_revision()
        if (!isTRUE(is_active()) || is.null(job_api)) {
          dashboard_cache$value <- data.frame(job_dir = character(), label = character())
          return(NULL)
        }
        rows <- tryCatch({
          if (is.function(job_api$list_variant_job_statuses)) job_api$list_variant_job_statuses(job_root) else
            job_api$list_variant_jobs(job_root)
        }, error = function(e) data.frame(job_dir = character(), label = character()))
        dashboard_cache$value <- rows
        jsonlite::toJSON(rows, dataframe = "rows", na = "null")
      }, valueFunc = function() dashboard_cache$value)
    observeEvent(job_dashboard(), {
      req(is_active())
      rows <- job_dashboard()
      job_list(rows[, c("job_dir", "label"), drop = FALSE])
      choices <- stats::setNames(rows$job_dir, rows$label)
      if (identical(choices, isolate(saved_job_choices()))) return()
      saved_job_choices(choices)
      current <- isolate(input$saved_job)
      selected <- if (length(current) == 1L && current %in% rows$job_dir) current else
        if (!is.null(active_job()) && active_job() %in% rows$job_dir) active_job() else NULL
      updateSelectInput(session, "saved_job", choices = choices, selected = selected)
    }, ignoreNULL = TRUE)
    output$jobs_table <- DT::renderDT({
      req(is_active())
      rows <- job_dashboard()
      columns <- setdiff(names(rows), c("job_dir", "label", "source_id"))
      if (!length(columns)) columns <- "label"
      selected <- match(dashboard_selected(), rows$job_dir)
      # stateSave keeps the page, sort order and search box when the table is
      # redrawn with new progress counts; without it a long job list jumps back
      # to its first page on every update.
      DT::datatable(rows[, columns, drop = FALSE], rownames = FALSE,
        selection = list(mode = "single", selected = selected[!is.na(selected)]),
        options = list(pageLength = 10, scrollX = TRUE, stateSave = TRUE, stateDuration = -1))
    })
    observeEvent(input$jobs_table_rows_selected, {
      req(is_active())
      index <- input$jobs_table_rows_selected; rows <- job_dashboard()
      if (length(index) == 1L && index >= 1L && index <= nrow(rows)) dashboard_selected(rows$job_dir[[index]])
    })
    poll_cache <- new.env(parent = emptyenv())
    poll_cache$value <- NULL
    job_state <- reactivePoll(2000, session,
      checkFunc = function() {
        path <- active_job()
        if (!isTRUE(is_active()) || is.null(path) || is.null(job_api)) { poll_cache$value <- NULL; return(NULL) }
        state <- tryCatch(job_api$read_variant_job(path, job_root = job_root), error = function(e)
          list(status = "STATUS_UNAVAILABLE", error = conditionMessage(e), result_ready = FALSE))
        poll_cache$value <- state
        jsonlite::toJSON(state, auto_unbox = TRUE, null = "null", na = "null")
      },
      valueFunc = function() poll_cache$value)
    open_saved_job <- function(path) {
      req(is_active())
      if (is.null(job_api)) stop("Persistent SCC jobs are not configured.")
      if (length(path) != 1L || !nzchar(path) || !path %in% job_list()$job_dir)
        stop("Select one of your listed jobs first.")
      state <- job_api$read_variant_job(path, job_root = job_root)
      if (!is.null(source_identity) && !identical(state$request$cfg$data_source_id, source_identity$id))
        stop("This saved job belongs to a different or unidentified dataset. Reconnect its original prepared profile before opening it.")
      view_revision(view_revision() + 1L)
      selected_logs(NULL)
      active_mode("all"); active_job(path); restored_job(TRUE)
      full_result(NULL); full_result_error(NULL); loaded_job(NULL)
      launched_controls(state$request$ui_controls)
      if (!is.null(state$request$cfg)) launched_config(state$request$cfg)
      if (!is.null(state$request$variant)) active_job_variant(state$request$variant)
      # Reopening the same completed directory need not change the poll token.
      # Load it explicitly through the manager's validation gate in that case.
      if (isTRUE(state$result_ready)) {
        answer <- job_api$load_variant_job_result(path, job_root = job_root)
        full_result(answer); loaded_job(path)
        active_job_variant(answer$variant)
        if (!is.null(answer$provenance$config)) launched_config(answer$provenance$config)
      }
    }
    observeEvent(input$open_job, {
      req(is_active())
      tryCatch(open_saved_job(input$saved_job), error = function(e)
        showNotification(conditionMessage(e), type = "error", duration = 10))
    })
    observeEvent(input$open_dashboard_job, {
      req(is_active())
      tryCatch({
        open_saved_job(dashboard_selected())
        bslib::nav_select("result_tabs", "Genotype comparison", session = session)
      }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = 10))
    })
    resume_pending <- reactiveVal(NULL)
    resume_receipt <- reactiveVal(NULL)
    resume_task <- shiny::ExtendedTask$new(function(path, root, source_file, variant_source, jobs_source, identity, frozen_controls, token) {
      promises::future_promise({
        value <- tryCatch({
          e <- new.env(parent = globalenv())
          sys.source(source_file, envir = e); sys.source(variant_source, envir = e); sys.source(jobs_source, envir = e)
          state <- e$read_variant_job(path, job_root = root)
          if (!is.null(identity) && !identical(state$request$cfg$data_source_id, identity$id))
            stop("The saved job's source identity does not match this dataset.")
          list(ok = TRUE, receipt = e$resume_variant_job(path, job_root = root))
        }, error = function(e) list(ok = FALSE, message = conditionMessage(e)))
        c(value, list(job_dir = path, controls = frozen_controls, view_token = token))
      }, seed = TRUE)
    }) |> bslib::bind_task_button("resume_job")
    observeEvent(input$resume_job, {
      req(is_active())
      tryCatch({
        path <- input$saved_job
        if (is.null(job_api) || length(path) != 1L || !path %in% job_list()$job_dir)
          stop("Select one of your listed jobs first.")
        if (!is.null(source_identity)) {
          state <- job_api$read_variant_job(path, job_root = job_root)
          if (!identical(state$request$cfg$data_source_id, source_identity$id))
            stop("This saved job belongs to a different or unidentified dataset. Reconnect its original prepared profile before resuming it.")
        }
        view_revision(view_revision() + 1L)
        resume_pending(path); resume_receipt(NULL)
        resume_task$invoke(path, job_root, backend_file, variant_file, job_source, source_identity, controls(), view_revision())
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 10)
        bslib::update_task_button("resume_job", state = "ready", session = session)
      })
    })
    observeEvent(resume_task$status(), {
      req(is_active())
      if (resume_task$status() != "success") return()
      value <- resume_task$result(); resume_receipt(value)
      refresh_job_list()
      if (isTRUE(value$ok) && identical(view_revision(), value$view_token) && identical(controls(), value$controls))
        tryCatch(open_saved_job(value$job_dir), error = function(e) showNotification(conditionMessage(e), type = "error", duration = 10))
    }, ignoreInit = TRUE)
    output$resume_status <- renderUI({
      if (is.null(resume_pending())) return(NULL)
      state <- resume_task$status()
      if (state == "running") return(div(class = "alert alert-info", "Requesting a resume for ", basename(resume_pending()), ". Other queries remain available."))
      if (state == "error") {
        message <- tryCatch(resume_task$result(), error = function(e) conditionMessage(e))
        return(div(class = "alert alert-warning", "Resume failed: ", as.character(message)))
      }
      value <- resume_receipt(); if (is.null(value)) return(NULL)
      div(class = if (isTRUE(value$ok)) "alert alert-success" else "alert alert-warning",
        if (isTRUE(value$ok)) paste0("Resume submitted for ", basename(value$job_dir), "; its independent attempt is listed in Jobs.") else paste0("Resume failed: ", value$message))
    })
    observeEvent(job_state(), {
      req(is_active())
      state <- job_state()
      if (is.null(state)) return()
      if (!isTRUE(state$result_ready)) {
        full_result(NULL); loaded_job(NULL)
        return()
      }
      if (identical(loaded_job(), active_job())) return()
      answer <- tryCatch(job_api$load_variant_job_result(active_job(), job_root = job_root), error = function(e) e)
      if (inherits(answer, "error")) {
        full_result_error(conditionMessage(answer))
        return()
      }
      full_result(answer); full_result_error(NULL); loaded_job(active_job())
      active_job_variant(answer$variant)
      if (!is.null(answer$provenance$config)) launched_config(answer$provenance$config)
    }, ignoreNULL = TRUE)
    output$job_progress <- renderUI({
      if (!identical(active_mode(), "all")) return(NULL)
      state <- job_state()
      if (is.null(state)) return(div(class = "alert alert-info", "Reading the submitted SCC job..."))
      p <- state$progress
      num <- function(x) if (is.null(x) || length(x) != 1L || is.na(x)) "pending" else format(x, big.mark = ",", trim = TRUE)
      v <- active_job_variant()
      status_class <- if (!is.null(state$error) || !is.null(full_result_error())) "danger" else
        if (isTRUE(state$result_ready)) {
          if (!is.null(p$failed) && is.finite(p$failed) && p$failed > 0) "warning" else "success"
        } else if (grepl("FAIL|INTERRUPT|UNAVAILABLE|UNKNOWN", state$status)) "warning" else "info"
      tagList(div(class = paste("alert alert-", status_class, sep = ""),
        strong(paste0("All matched BAMs · ", state$status)),
        if (!is.null(state$job_id)) paste0(" · SCC job ", state$job_id),
        if (!is.null(state$request$cores)) paste0(" · ", state$request$cores, " dedicated cores; ", state$request$workers, " sample workers"),
        tags$br(), if (!is.null(v)) paste(v$chrom[[1L]], v$pos1[[1L]], v$ref[[1L]], v$alt[[1L]], sep = ":"),
        tags$br(), "Selected: ", num(p$total), " · completed: ", num(p$completed),
        " · succeeded: ", num(p$success), " · failed: ", num(p$failed),
        " · restored checkpoints: ", num(p$resumed),
        tags$br(), "Missing RNA link: ", num(p$missing_link_n),
        " · incomplete DNA call: ", num(p$incomplete_gt_n), " (exclusions may overlap)",
        tags$br(), "The saved SCC job continues independently of this browser. Results appear only after validation.",
        if (restored_job()) tags$p("Showing a saved job's submitted snapshot. The current search controls do not alter this job.") else
          if (results_stale()) tags$p("Current inputs differ from the submitted job. The running job retains its original variant and parameters.")),
        if (!is.null(p$group_summary) && is.null(full_result()))
          tagList(h5("Actual sample counts by genotype · job progress"), DT::DTOutput(session$ns("progress_groups"))),
        if (!is.null(state$error)) div(class = "alert alert-danger", state$error),
        if (!is.null(full_result_error())) div(class = "alert alert-danger", "Result validation failed: ", full_result_error()))
    })
    output$job_files <- renderUI({
      if (!identical(active_mode(), "all") || is.null(active_job())) return(NULL)
      tagList(h5("Selected job's independent files"), p(code(active_job())),
        p("Matching/preparation logs, each submission attempt's stdout/stderr, checkpoints and final results belong to this directory only."),
        actionButton(session$ns("refresh_job_logs"), "Read selected job log tails"),
        verbatimTextOutput(session$ns("job_log_tail")))
    })
    observeEvent(input$refresh_job_logs, {
      req(is_active(), !is.null(active_job()))
      path <- active_job()
      logs <- tryCatch({
        if (!is.function(job_api$read_variant_job_logs)) stop("Bounded log reading is unavailable in this backend; use the selected job directory above.")
        job_api$read_variant_job_logs(path, job_root = job_root, max_lines = 100L)
      }, error = function(e) list(job_dir = path, error = conditionMessage(e)))
      selected_logs(logs)
    })
    output$job_log_tail <- renderPrint({
      req(is_active())
      logs <- selected_logs()
      if (is.null(logs) || !identical(logs$job_dir, active_job())) {
        cat("Use Read selected job log tails to inspect this job's latest attempt.\n"); return(invisible(NULL))
      }
      if (!is.null(logs$error)) {cat(logs$error, "\n"); return(invisible(NULL))}
      cat("Job directory:", logs$job_dir, "\nAttempt:", logs$attempt, "\n")
      for (name in names(logs$logs)) {
        entry <- logs$logs[[name]]
        cat("\n", name, if (isTRUE(entry$truncated)) " (bounded tail)" else "", "\n", sep = "")
        if (!isTRUE(entry$exists)) cat("Not written for this attempt.\n") else cat(paste(entry$lines, collapse = "\n"), "\n")
      }
    })
    output$progress_groups <- DT::renderDT({
      req(identical(active_mode(), "all"))
      g <- job_state()$progress$group_summary
      req(!is.null(g))
      g
    }, rownames = FALSE, selection = "none", options = list(dom = "t", paging = FALSE, scrollX = TRUE))
    result <- reactive({
      req(is_active())
      if (identical(active_mode(), "all")) {
        req(!is.null(full_result()))
        full_result()
      } else if (!is.null(restored_preview())) restored_preview() else analysis_task$result()
    })
    result_mode <- reactive({
      mode <- result()$provenance$selection$mode
      if (is.null(mode)) active_mode() else mode
    })
    annotation_server("annotation", resources = annotation_now, annotation_file = annotation_file,
      region = reactive({
        r <- result(); cfg <- launched_config()
        list(chrom = cfg$chrom, start1 = cfg$start1, end1 = cfg$end1,
          build = r$variant$build[[1L]], demo = FALSE,
          build_basis = "Reference assembly declared by the matched DNA/RNA manifests.")
      }),
      display_range = reactive(c(launched_config()$start1, launched_config()$end1)),
      junctions = reactive(result()$junctions), marker = reactive(result()$variant$pos1[[1L]]))
    output$status <- renderUI({
      if (identical(active_mode(), "all")) {
        if (is.null(full_result())) return(NULL)
      } else if (is.null(restored_preview())) {
        s <- analysis_task$status()
        if (s == "initial") return(NULL)
        if (s == "running") return(div(class = "alert alert-info", "Analyzing the submitted exploratory preview. Samples run sequentially within this task; results appear after the audit completes."))
        if (s == "error") {
          msg <- tryCatch(analysis_task$result(), error = function(e) conditionMessage(e))
          return(div(class = "alert alert-danger", "Genotype comparison failed: ", as.character(msg)))
        }
      }
      r <- result()
      stale <- !restored_job() && results_stale()
      any_failed <- any(r$group_summary$failed_n > 0, na.rm = TRUE)
      any_success <- any(r$group_summary$analyzed_n > 0, na.rm = TRUE)
      full <- identical(result_mode(), "all")
      tagList(div(class = if (stale || any_failed || !any_success) "alert alert-warning" else "alert alert-success",
        if (stale) "Inputs have changed. Displayed results and downloads belong to the previous submitted variant / parameter snapshot. " else "",
        if (restored_job()) "Displaying the saved job's submitted variant and parameters. ",
        if (!any_success) "No RNA sample completed successfully; inspect the sample audit. " else
          if (full && any_failed) "All matched BAMs were attempted; RNA evidence is partial because some samples failed. " else
            if (full) "All matched BAMs completed successfully. " else "Exploratory subset analysis completed. ",
        if (any_failed) "Some selected samples failed and are excluded from group means; failures remain in the sample audit."),
        if (length(r$warnings)) div(class = "alert alert-warning", paste(unique(r$warnings), collapse = "; ")))
    })
    output$view_context <- renderUI({
      req(is_active())
      mode <- active_mode()
      if (is.null(mode)) return(div(class = "regshiny-context",
        strong("No analysis result selected"),
        p("Find a variant and compare matched RNA samples, or open an existing result in Jobs.")))
      cfg <- launched_config()
      variant <- if (identical(mode, "all")) active_job_variant() else
        tryCatch(result()$variant, error = function(e) NULL)
      label <- if (!is.null(variant)) paste(variant$chrom[[1L]], variant$pos1[[1L]],
        variant$ref[[1L]], variant$alt[[1L]], sep = ":") else
        if (!is.null(launched_controls())) launched_controls()$query else "Submitted analysis"
      state_label <- if (identical(mode, "all")) {
        state <- job_state()
        if (is.null(state)) "Reading job state" else state$status
      } else if (!is.null(restored_preview())) "Restored" else analysis_task$status()
      div(class = "regshiny-context",
        strong(paste("Viewing:", label)),
        p(if (!is.null(source_identity)) paste0(source_identity$label, " · "),
          if (!is.null(variant)) paste0(variant$build[[1L]], " · "),
          if (identical(mode, "all")) "Full cohort" else "Exploratory preview",
          " · ", state_label,
          if (!is.null(active_job())) paste0(" · ", basename(active_job()))),
        if (!is.null(cfg)) p("Frozen analysis interval: ", cfg$chrom, ":", cfg$start1, "–", cfg$end1),
        if (restored_job()) p("Saved snapshot. The form does not edit this job; plots and downloads belong to this snapshot.") else
          if (results_stale()) p(class = "regshiny-pending", "Unapplied form changes. The viewed analysis retains its submitted variant and parameters."))
    })
    output$selected_variant <- renderUI({
      r <- result(); v <- r$variant
      div(class = "alert alert-secondary", strong(paste0(v$chrom[[1L]], ":", v$pos1[[1L]], " · ", v$ref[[1L]], " > ", v$alt[[1L]])),
        if (!is.null(source_identity)) paste0(" · dataset ", source_identity$label, " [", source_identity$id, "]"),
        " · ", v$build[[1L]], " · FILTER=", v$filter[[1L]],
        " · RNA interval ", launched_config()$start1, "–", launched_config()$end1,
        if (identical(result_mode(), "all")) " · ALL MATCHED BAMs with complete DNA calls" else
          paste0(" · cap ", launched_controls()$sample_cap, " per observed genotype · exploratory subset"))
    })
    display_groups <- reactive({
      g <- result()$group_summary
      g$missing_rna_link_n <- g$dna_n - g$available_n
      g$incomplete_dna_call_n <- ifelse(g$call_status == "CALLED", 0L, g$dna_n)
      g
    })
    output$groups <- DT::renderDT(display_groups(), rownames = FALSE, selection = "none",
      options = list(dom = "t", scrollX = TRUE, paging = FALSE))
    variant_result_tables_server(output, result)
    bin_ratio_association <- reactive({
      r <- result()
      tryCatch({
        if (!ratio_supported) stop("The splice-site bin ratio is unavailable in this backend.")
        backend$variant_bin_ratio_association(r)
      }, error = function(e) e)
    })
    # Permutation p-values as text ("<= 1e-04" at the resolution limit); a
    # backend without the column or the formatter leaves the table unchanged.
    perm_display <- function(a) {
      if ("p_permutation" %in% names(a) && is.function(backend$variant_format_perm_p))
        a$p_permutation <- backend$variant_format_perm_p(a$p_permutation, attr(a, "permutation")$n_permutations)
      a
    }
    # Sentence for a status box: how many fitted rows carry a caution flag.
    caution_note <- function(a) {
      if (!"caution" %in% names(a)) return("")
      flagged <- sum(a$status == "OK" & nzchar(a$caution))
      n_perm <- attr(a, "permutation")$n_permutations
      paste0(if (flagged) paste0(" ", flagged, " fitted row(s) carry a caution flag (few samples in a dosage group, or a junction seen in few samples): use p_permutation for them.") else "",
        if (isTRUE(n_perm > 0)) paste0(" p_permutation uses ", format(n_perm, big.mark = ","), " shuffles of dosage and cannot go below ",
          format(signif(1 / (n_perm + 1), 2)), ".") else "")
    }
    signif_columns <- function(a, columns) intersect(columns, names(a))
    bin_ratio_display <- function(a) {
      floor <- attr(a, "gates")$p_display_floor
      for (name in c("p_value", "q_value_bh", "p_genotype_3level")) a[[name]] <- backend$variant_format_p(a[[name]], floor)
      perm_display(a)
    }
    output$bin_ratio_status <- renderUI({
      a <- bin_ratio_association()
      if (inherits(a, "error")) return(div(class = "alert alert-warning", conditionMessage(a)))
      x <- attr(a, "settings")
      if (isTRUE(x$disabled)) return(div(class = "alert alert-secondary",
        "The splice-site bin ratio was not requested for this result (switched off, site=none, or GENCODE unavailable)."))
      if (!nrow(a)) return(div(class = "alert alert-secondary", if (nzchar(paste(x$note, collapse = ""))) x$note else
        "No GENCODE splice site lay within the search distance, so no bin ratio was computed."))
      g <- attr(a, "gates")
      div(class = "alert alert-info",
        p(nrow(a), " ", variant_sites_release(x), " site(s); ", sum(a$status == "OK"), " tested (status OK). Bins: intron ", x$intron_width,
          " bp, exon ", x$exon_width, " bp; counted reads: ", x$strand_rule, "."),
        lapply(seq_len(nrow(a)), function(i) div(
          tags$code(a$site_id[[i]]), ": ", tags$strong(a$status[[i]]), "; ", a$n[[i]], " of ", a$n_successful[[i]],
          " successful samples analysed; ", a$n_below_min_exon[[i]], " had fewer than ", g$min_exon_reads,
          " exon-bin reads (", a$n_both_zero[[i]], " with no reads in either bin).",
          if (a$bin_check[[i]] != "OK") tags$span(class = "text-warning", " Bin check: ", a$bin_check[[i]], ".") else NULL,
          if (grepl("NO_DEPTH_DROP_AT_SITE", a$bin_check[[i]], fixed = TRUE)) tags$span(class = "text-warning",
            " Depth does not fall across this site in any dosage group, so its ratio reflects other splice sites inside its bins, not this site.") else NULL)),
        caution_note(a),
        if (!identical(result_mode(), "all")) " Exploratory preview subset: p-values describe only the capped samples." else "")
    })
    output$bin_ratio_legend <- renderUI({
      a <- bin_ratio_association()
      req(!inherits(a, "error"), nrow(a) > 0L, !is.null(g <- attr(a, "gates")))
      x <- attr(a, "settings")
      item <- function(code, rule) tags$li(tags$code(code), " — ", rule)
      div(class = "small",
        p("Reads are the alignments retained for depth, junctions and the denominator (same MAPQ, flag, duplicate and NH filters). ",
          "A read counts toward a bin when one of its aligned blocks (CIGAR M/=/X) overlaps the bin by at least 1 bp; intron skips (N) and deletions (D) do not count. ",
          "The intron bin is ", x$intron_width, " bp starting at the intronic base next to the splice site; the exon bin is the adjacent ", x$exon_width,
          " bp of exon. Strands: ", x$strand_rule, ". ratio = 1 − intron reads / exon reads; negative values are kept."),
        p("ratio_mean_all_dosage0/1/2 average every successful sample with a usable dosage; samples with no reads in either bin are coded 0 and samples with intron reads only are NA. They include samples below the exon-read threshold, whose per-sample ratios are unstable (for example 1 − 12/1 = −11), so they can differ from mean_ratio_dosage0/1/2. They are descriptive only and are not plotted. ",
          "The model uses samples with at least ", g$min_exon_reads, " exon-bin reads; mean_ratio_dosage0/1/2 and mean_exon_count_dosage0/1/2 describe those samples."),
        p("bin_check compares the bins with the release that listed the sites (", variant_sites_release(x), ") and lists every flag that applies (separated by ;). EXON_SHORTER_THAN_BIN or INTRON_SHORTER_THAN_BIN: the shortest bordering exon or intron in any transcript is shorter than the bin, so the bin reaches past it. EXON_NOT_ANNOTATED: no bordering exon was found. EXON_BIN_IN_OTHER_TRANSCRIPT_INTRON or INTRON_BIN_IN_OTHER_TRANSCRIPT_EXON: the exon bin overlaps an intron, or the intron bin an exon, of another same-strand transcript, so the ratio mixes isoforms. OTHER_TRANSCRIPTS_NOT_CHECKED: that overlap is unknown (result saved before the check; rerun to check). NO_DEPTH_DROP_AT_SITE: depth_drop is below ",
          g$caution_depth_drop, " in every dosage group, so the samples do not splice at this site and its bins count reads of neighbouring sites."),
        p("depth_drop_dosage0/1/2 = 1 − mean depth at the first intronic base / mean depth at the last exonic base, from the genotype-group mean depth (all strands). The two bases are adjacent, so the value belongs to this site alone: near 1 when almost every read leaves at the site, near 0 when reads run through it. A bin is wider: a read counts when it overlaps the bin by 1 bp, so annotated sites closer together than the bin width share most of their reads and give similar ratios. Compare the ratio with depth_drop before reading it as evidence for one site; for a per-sample model of close sites, rerun with bins narrower than the distance between them."),
        p(tags$strong("Status rules, in order (no p-value unless OK):")),
        tags$ul(
          item("TOO_FEW_SAMPLES", paste0("fewer than ", g$min_samples, " analysed samples.")),
          item("SINGLE_DOSAGE", "all analysed samples have the same ALT dosage."),
          item("LOW_MAC", paste0("mac < ", g$min_mac, ", or fewer than ", g$min_groups, " dosage groups with at least ",
            g$min_group_samples, " analysed samples each.")),
          item("CONSTANT_OUTCOME", "every analysed sample has the same ratio."),
          item("PERFECT_FIT", paste0("residual sum of squares ≤ ", format(g$perfect_fit_rel_tol), " × total sum of squares.")),
          item("OK", "fitted; not a significance call.")),
        p("beta is the change in ratio per ALT allele (OLS, two-sided t test on n − 2 df); ci_low and ci_high are its ", 100 * g$conf_level,
          "% confidence interval under the same assumptions. p_genotype_3level is a sensitivity F test with genotype as a factor (levels − 1 df), outside the BH family, and is reported only when every observed dosage group has at least ",
          g$min_group_samples, " analysed samples. q_value_bh adjusts the OK sites of this result, separately from the junction table."),
        p("p_permutation shuffles dosage across the analysed samples of the site (fixed seed, so it is reproducible) and counts how often the shuffled slope is at least as large as the observed one. It does not assume normal or equal-variance ratios, but still treats samples as unrelated. caution = SMALL_GROUP means the smallest dosage group has fewer than ",
          g$caution_group_samples, " analysed samples, where the t test and the interval are unreliable."))
    })
    output$bin_ratio_table <- DT::renderDT({
      a <- bin_ratio_association()
      req(!inherits(a, "error"), nrow(a) > 0L)
      DT::formatSignif(DT::datatable(bin_ratio_display(a), rownames = FALSE, selection = "none",
        options = list(dom = "t", scrollX = TRUE, paging = FALSE)),
        c("ratio_mean_all_dosage0", "ratio_mean_all_dosage1", "ratio_mean_all_dosage2",
          "mean_exon_count_dosage0", "mean_exon_count_dosage1", "mean_exon_count_dosage2",
          "mean_ratio_dosage0", "mean_ratio_dosage1", "mean_ratio_dosage2",
          "depth_drop_dosage0", "depth_drop_dosage1", "depth_drop_dosage2", "beta", "se", "ci_low", "ci_high",
          "t_value", "log10_p_value") |> signif_columns(a = a), 4)
    })
    bin_ratio_samples <- reactive({
      a <- bin_ratio_association()
      req(!inherits(a, "error"), nrow(a) > 0L, is.function(backend$variant_bin_ratio_samples))
      backend$variant_bin_ratio_samples(result())
    })
    output$bin_ratio_plot_ui <- renderUI({
      a <- bin_ratio_association()
      req(!inherits(a, "error"), nrow(a) > 0L)
      # At most three panels per row, about 480 px each, so a panel neither
      # stretches across the page nor gets too narrow for its labels.
      cols <- variant_panel_columns(nrow(a))
      bslib::card(class = "regshiny-figure", full_screen = TRUE,
        bslib::card_header("Bin ratio by ALT dosage · samples analysed by Model 1"),
        div(style = sprintf("max-width: %dpx;", 480L * cols),
            plotOutput(session$ns("bin_ratio_plot"), height = 360L * ceiling(nrow(a) / cols))),
        bslib::card_footer("Points: per-sample ratio of the samples Model 1 analyses (exon-bin reads at or above the threshold), jittered by ALT dosage. Diamonds: mean_ratio_dosage0/1/2. Line: fitted OLS slope (beta). Points beyond the 1st–99th percentile are drawn at the axis edge and counted above the panel. NO_DEPTH_DROP_AT_SITE: depth does not fall across that site, so its ratio reflects neighbouring sites (see bin_check)."))
    })
    output$bin_ratio_plot <- renderPlot(hover_send(session, "bin_ratio_plot",
      plot_bin_ratio_by_dosage(bin_ratio_samples(), bin_ratio_association())), execOnResize = TRUE)
    output$association_plot_ui <- renderUI({
      a <- association()
      req(!inherits(a, "error"))
      shown <- min(6L, sum(a$status == "OK"))
      bslib::card(class = "regshiny-figure", full_screen = TRUE,
        bslib::card_header("Junction rate by ALT dosage · up to six fitted pairs with the smallest p"),
        plotOutput(session$ns("association_plot"), height = if (shown > 3L) 600 else 320),
        bslib::card_footer("Diamonds: mean_rate_dosage0/1/2 (exact reads per 100 denominator reads) of the analysed samples. Line: fitted OLS slope (beta). Each panel has its own y axis; compare slopes with beta in the table."))
    })
    output$association_plot <- renderPlot({
      a <- association()
      req(!inherits(a, "error"))
      hover_send(session, "association_plot", plot_junction_rate_by_dosage(a))
    }, execOnResize = TRUE)
    output$download_bin_ratio <- downloadHandler("genotype_association_splice_site_bin_ratio.csv", function(file) {
      a <- bin_ratio_association()
      if (inherits(a, "error")) stop(conditionMessage(a))
      utils::write.csv(bin_ratio_display(a), file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    })
    association <- reactive({
      r <- result()
      tryCatch({
        if (!is.function(backend$variant_genotype_association))
          stop("Genotype association is unavailable in this backend.")
        backend$variant_genotype_association(r)
      }, error = function(e) e)
    })
    output$association_status <- renderUI({
      a <- association()
      if (inherits(a, "error")) return(div(class = "alert alert-warning", conditionMessage(a)))
      tested <- sum(a$status == "OK")
      acc <- attr(a, "sample_accounting"); g <- attr(a, "gates")
      gated <- table(factor(a$status, c("LOW_MAC", "LOW_SUPPORT")))
      div(class = "alert alert-info", tested, " of ", nrow(a), " junction boundary pairs tested (status OK); ",
        gated[["LOW_MAC"]], " LOW_MAC and ", gated[["LOW_SUPPORT"]], " LOW_SUPPORT without p-values. ",
        if (!is.null(acc)) paste0(acc$analysed, " of ", acc$successful, " successful samples analysed; ",
          acc$without_usable_dosage, " without a usable biallelic diploid dosage and ", acc$below_min_denominator,
          " below ", g$min_denominator_reads, " denominator reads were excluded.") else "",
        caution_note(a),
        if (!identical(result_mode(), "all")) " Exploratory preview subset: p-values describe only the capped samples." else "")
    })
    output$association_legend <- renderUI({
      a <- association()
      req(!inherits(a, "error"), !is.null(g <- attr(a, "gates")))
      item <- function(code, rule) tags$li(tags$code(code), " — ", rule)
      div(class = "small",
        p(tags$strong("Status rules, applied in this order (each failing row has no p-value and is outside the BH family):")),
        tags$ul(
          item("TOO_FEW_SAMPLES", paste0("fewer than ", g$min_samples, " analysed samples.")),
          item("SINGLE_DOSAGE", "all analysed samples have the same ALT dosage."),
          item("LOW_MAC", paste0("minor allele count (mac) < ", g$min_mac, ", or fewer than ", g$min_groups,
            " dosage groups with at least ", g$min_group_samples, " samples each.")),
          item("LOW_SUPPORT", paste0("fewer than ", g$min_nonzero_samples, " samples with exact junction reads (n_nonzero), or fewer than ",
            g$min_total_exact_reads, " exact reads in total (total_exact_reads).")),
          item("CONSTANT_OUTCOME", "every analysed sample has the same rate."),
          item("PERFECT_FIT", paste0("residual sum of squares ≤ ", format(g$perfect_fit_rel_tol),
            " × total sum of squares: the rates lie on a line, so no standard error exists.")),
          item("OK", "passed every gate and was fitted; not a significance call.")),
        p(paste0("Samples need at least ", g$min_denominator_reads, " denominator reads to enter any pair. ",
          "mean_denominator_dosage0/1/2 are the mean denominator reads of the analysed samples per dosage; mean_rate_dosage0/1/2 are unweighted means of per-sample rates. ",
          "p-values below ", format(g$p_display_floor), " are shown as \"< ", format(g$p_display_floor),
          "\"; log10_p_value keeps their magnitude.")),
        if ("p_permutation" %in% names(a)) tagList(
          p(paste0("ci_low and ci_high are the ", 100 * g$conf_level, "% confidence interval of beta under the OLS assumptions. ",
            "p_permutation shuffles dosage across the analysed samples (fixed seed, the same shuffles for every pair) and counts how often the shuffled slope is at least as large as the observed one; it does not assume normal or equal-variance rates, but still treats samples as unrelated. ",
            "caution lists SMALL_GROUP (the smallest dosage group has fewer than ", g$caution_group_samples,
            " analysed samples) and SPARSE_OUTCOME (fewer than ", 100 * g$caution_nonzero_fraction,
            "% of analysed samples have the junction): in both cases the t-test p-value can be far too small.")),
          p("usage_start_dosage0/1/2 is the pair's share of exact reads among all observed pairs with the same intron start, pooled over the analysed samples of each dosage group; usage_end_dosage0/1/2 is the same for pairs with the same intron end; shared_start_pairs and shared_end_pairs count those pairs. Unlike the rate, this share does not depend on the interval width. It is NA when no other observed pair shares the boundary. Pairs not saved in this result (for results saved under the earlier rule, any pair with an end outside the interval) are not in the denominator.")) else NULL)
    })
    output$association <- DT::renderDT({
      a <- association()
      req(!inherits(a, "error"))
      floor <- attr(a, "gates")$p_display_floor
      a$p_value <- backend$variant_format_p(a$p_value, floor); a$q_value_bh <- backend$variant_format_p(a$q_value_bh, floor)
      a <- perm_display(a)
      DT::formatSignif(DT::datatable(a, rownames = FALSE, selection = "none",
        options = list(pageLength = 10, scrollX = TRUE)),
        c("mean_denominator_dosage0", "mean_denominator_dosage1", "mean_denominator_dosage2",
          "mean_rate_dosage0", "mean_rate_dosage1", "mean_rate_dosage2",
          "usage_start_dosage0", "usage_start_dosage1", "usage_start_dosage2",
          "usage_end_dosage0", "usage_end_dosage1", "usage_end_dosage2",
          "beta", "se", "ci_low", "ci_high", "t_value", "log10_p_value") |> signif_columns(a = a), 4)
    })
    output$download_association <- downloadHandler("genotype_association_model1.csv", function(file) {
      a <- association()
      if (inherits(a, "error")) stop(conditionMessage(a))
      floor <- attr(a, "gates")$p_display_floor
      a$p_value <- backend$variant_format_p(a$p_value, floor); a$q_value_bh <- backend$variant_format_p(a$q_value_bh, floor)
      utils::write.csv(perm_display(a), file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    })
    group_colors <- reactive({
      groups <- as.character(result()$group_summary$genotype)
      stats::setNames(grDevices::hcl.colors(max(1L, length(groups)), palette = "Dark 3"), groups)
    })
    # Display-only depth scale shared by both depth plots; exports and models use raw depth.
    depth_scale <- reactive(if (isTRUE(input$depth_scale %in% c("normalized", "relative"))) input$depth_scale else "raw")
    # Full-cohort jobs keep per-sample depth only in their checkpoints: read and
    # verify them once per opened job; any failure falls back to the
    # ratio-of-means approximation and says why.
    checkpoint_sums <- reactive({
      r <- result(); job <- loaded_job()
      if (!identical(active_mode(), "all") || length(job) != 1L || !is.function(backend$variant_checkpoint_depth_sums)) return(NULL)
      shiny::withProgress(message = "Reading per-sample depth from job checkpoints", value = .5,
        tryCatch(backend$variant_checkpoint_depth_sums(job, r), error = function(e) e))
    })
    normalized_depth <- reactive({
      req(is.function(backend$variant_normalized_depth))
      cs <- checkpoint_sums()
      nd <- backend$variant_normalized_depth(result(), checkpoint_sums = if (inherits(cs, "error")) NULL else cs)
      if (inherits(cs, "error")) attr(nd, "note") <- paste0(attr(nd, "note"), " — checkpoints not used: ", conditionMessage(cs))
      nd
    })
    depth_reference <- reactive({
      r <- result(); cfg <- launched_config()
      text <- trimws(if (is.null(input$depth_reference)) "" else input$depth_reference)
      tryCatch({
        if (nzchar(text)) return(backend$variant_parse_reference_region(text, cfg$start1, cfg$end1))
        res <- annotation_now()
        if (is.null(annotation_api) || is.null(res) || inherits(res, "error"))
          stop(gencode_label(), " is unavailable; enter a reference region.")
        a <- annotation_api$query_annotation(res, cfg$chrom, cfg$start1, cfg$end1, build = r$variant$build[[1L]])
        backend$variant_reference_exon(a, cfg$chrom, cfg$start1, cfg$end1, r$variant$pos1[[1L]])
      }, error = function(e) e)
    })
    relative_depth <- reactive({
      req(is.function(backend$variant_relative_depth))
      ref <- depth_reference()
      out <- backend$variant_relative_depth(result(), if (inherits(ref, "error")) NULL else ref)
      if (inherits(ref, "error")) attr(out, "note") <- conditionMessage(ref)
      out
    })
    depth_display <- reactive(switch(depth_scale(), normalized = normalized_depth(), relative = relative_depth(), NULL))
    output$depth_plot <- renderPlot(hover_send(session, "depth_plot",
      plot_variant_depth(result(), launched_config(), group_colors(), depth_display())),
      width = function() {
        width <- session$clientData[[paste0("output_", session$ns("depth_plot"), "_width")]]
        req(length(width) == 1L, is.finite(width))
        validate(need(width >= 160L, "Widen the viewer to display RNA read depth."))
        width
      }, execOnResize = TRUE)
    output$junction_chart <- renderUI({
      n <- max(1L, nrow(result()$group_summary))
      plotOutput(session$ns("junction_plot"), height = max(260, 170 * n))
    })
    output$junction_plot <- renderPlot(hover_send(session, "junction_plot", {
      r <- result(); gs <- r$group_summary; cfg <- launched_config(); cols <- group_colors()
      if (!nrow(gs)) { plot.new(); text(.5, .5, "No linked RNA genotype groups"); return(invisible(NULL)) }
      old <- par(mfrow = c(nrow(gs), 1L), mar = c(2.8, 4.1, 2.2, 2.1))
      on.exit(par(old))
      for (i in seq_len(nrow(gs))) {
        g <- as.character(gs$genotype[[i]])
        plot(NA, xlim = c(cfg$start1, cfg$end1), ylim = c(0, 1.2), yaxt = "n", ylab = g,
          xlab = "1-based intron positions", main = paste0("Successful RNA samples: ", gs$analyzed_n[[i]], "; failed: ", gs$failed_n[[i]]))
        abline(v = r$variant$pos1[[1L]], lty = 2, col = "gray70")
        j <- r$junctions
        if (nrow(j)) j <- j[j$genotype == g & is.finite(j$count_mean) & j$count_sum > 0, , drop = FALSE]
        if (!nrow(j)) {
          text(mean(c(cfg$start1, cfg$end1)), .5,
            if (gs$analyzed_n[[i]] == 0) "Unavailable: no successful RNA samples" else "No supported junctions in this interval")
          next
        }
        j <- head(j[order(-j$count_sum, j$intron_start1), , drop = FALSE], 20L)
        for (k in seq_len(nrow(j))) {
          t <- seq(0, 1, length.out = 60L)
          h <- .15 + .65 * j$count_mean[[k]] / max(1, r$junctions$count_mean, na.rm = TRUE)
          x <- j$intron_start1[[k]] + t * (j$intron_end1[[k]] - j$intron_start1[[k]])
          lines(x, 4 * h * t * (1 - t), col = cols[[g]], lwd = 1.6)
          hover_arc(j$intron_start1[[k]], j$intron_end1[[k]], h, paste0(g, " · intron ", hover_position(j$intron_start1[[k]]), "-",
            hover_position(j$intron_end1[[k]]), " (", j$strand[[k]], ")\nmean ", hover_number(j$count_mean[[k]]),
            " reads per successful sample\ntotal ", hover_position(j$count_sum[[k]]), " reads / ", gs$analyzed_n[[i]], " samples"))
          # An arc that leaves the interval is cut at the plot edge: label the
          # visible part and name the boundary that lies outside.
          shown <- pmin(pmax(range(x), cfg$start1), cfg$end1); mid <- mean(shown)
          leaves <- c(if (j$intron_start1[[k]] < cfg$start1) paste0("from ", j$intron_start1[[k]]) else NULL,
                      if (j$intron_end1[[k]] > cfg$end1) paste0("to ", j$intron_end1[[k]]) else NULL)
          at <- (mid - j$intron_start1[[k]]) / (j$intron_end1[[k]] - j$intron_start1[[k]])
          text(mid, min(1.12, 4 * h * at * (1 - at) + .08), paste0(format(signif(j$count_mean[[k]], 3), trim = TRUE), " reads/sample ", j$strand[[k]],
            if (length(leaves)) paste0(" (", paste(leaves, collapse = ", "), ")") else ""), cex = .7)
        }
      }
    }), execOnResize = TRUE)
    output$rna_status <- renderUI({
      r <- result(); v <- r$variant
      is_snv <- identical(r$provenance$rna_evidence_status, "SNV_BASE_COUNTS")
      div(class = if (is_snv) "alert alert-info" else "alert alert-warning",
        if (is_snv) paste0("DNA REF: ", v$ref[[1L]], "; ALT: ", v$alt[[1L]], ". Tracks show mean RNA depth per successful sample; the base-observation table pools counts within each DNA genotype group.") else
          "RNA base comparison is unavailable for this non-SNV record. DNA calls, junctions and read depth remain available.")
    })
    splice_evidence_server("splice", result = result, reference = splice_reference,
      model_source = splice_file, annotation_resources = annotation_now,
      annotation_source = annotation_file, depth_scale = depth_scale, normalized_depth = depth_display)
    # Interpretation follows the open result; before one exists, the looked-up record.
    interpretation_variant <- reactive({
      r <- tryCatch(result(), error = function(e) NULL)
      if (!is.null(r)) return(r$variant)
      tryCatch(selected_record(), error = function(e) NULL)
    })
    if (!is.null(interpretation_file)) interpretation_server("interpretation", variant = interpretation_variant,
      annotation_resources = annotation_now, annotation_file = annotation_file, reference = splice_reference,
      splice_file = splice_file, interpretation_file = interpretation_file,
      bin_ratio = bin_ratio_association, junctions = association, is_active = is_active)
    output$audit <- renderPrint({
      r <- result()
      cat(if (identical(result_mode(), "all")) "All matched BAMs with complete DNA calls\n" else "Exploratory deterministic sample subset\n")
      cat("Submitted variant:", paste(r$variant$chrom, r$variant$pos1, r$variant$ref, r$variant$alt, sep = ":"), "\n")
      cat("Declared assembly:", r$variant$build[[1L]], "\n")
      cat("Successful samples:", sum(r$group_summary$analyzed_n), "; failed samples:", sum(r$group_summary$failed_n), "\n\n")
      print(r$provenance)
    })
    csv_export <- function(field, filename) downloadHandler(filename, function(file)
      utils::write.csv(result()[[field]], file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8"))
    output$download_groups <- downloadHandler("genotype_sample_counts.csv", function(file)
      utils::write.csv(display_groups(), file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8"))
    output$download_junctions <- csv_export("junctions", "genotype_junctions.csv")
    output$download_rna <- csv_export("rna_bases", "genotype_rna_bases.csv")
    output$download_samples <- csv_export("samples", "selected_rna_sample_audit.csv")
    output$download_genotypes <- csv_export("genotypes", "dna_genotype_calls.csv")
    table_export <- function(build, filename) downloadHandler(filename, function(file) {
      if (!is.function(build)) stop("This export is unavailable in this backend.")
      utils::write.csv(build(result()), file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    })
    output$download_sample_junctions <- table_export(backend$variant_sample_junction_table, "per_sample_junction_counts.csv")
    output$download_sample_bins <- table_export(backend$variant_sample_bin_table, "per_sample_bin_counts.csv")
    output$junction_scope_note <- renderUI({
      scoped <- !is.null(result()$provenance$junction_scope)
      p(if (scoped) "A junction is saved when the exonic base next to at least one of its boundaries lies inside the analysis interval, so a junction that leaves the interval is counted in full. One with both ends outside is absent, not zero." else
        "This result was saved under the earlier rule: only junctions with both boundaries inside the analysis interval were kept, so a junction that leaves the interval is absent, not zero. New comparisons also keep junctions with one boundary inside.")
    })
    output$download_depth <- downloadHandler("genotype_depth.tsv", function(file)
      utils::write.table(result()$depth, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"))
    output$download_audit <- downloadHandler("variant_parameters_and_provenance.json", function(file) {
      r <- result()
      sample_evidence <- lapply(seq_len(nrow(r$samples)), function(i) {
        z <- if (length(r$sample_results) >= i) r$sample_results[[i]] else NULL
        list(sample = as.list(r$samples[i, , drop = FALSE]),
          analysis = if (is.null(z)) NULL else list(config = z$config,
            candidate_alignments = z$candidate_alignments, retained_alignments = r$samples$retained_reads[[i]],
            span_only_excluded = z$span_only_excluded, native_audit_passed = z$native_audit_passed,
            versions = z$versions[setdiff(names(z$versions), "regtools_extract_help")],
            source_metadata = z$source_metadata, completed_at = z$completed_at,
            rna_bases = z$rna_bases, rna_base_exclusions = as.list(attr(z$rna_bases, "excluded")),
            warnings = z$warnings))
      })
      x <- list(variant = r$variant, config = launched_config(), controls = launched_controls(),
        group_summary = display_groups(), selected_samples = r$samples, provenance = r$provenance,
        sample_evidence = sample_evidence,
        warnings = r$warnings, definitions = list(selection = if (identical(result_mode(), "all")) "all linked RNA BAMs with complete DNA genotype calls" else "exploratory deterministic first n sorted sample IDs per observed genotype",
          dna_genotype = "VCF GT; raw phasing and missingness retained in DNA calls export",
          depth = "mean per successful sample at each position, including zero coverage",
          junction_mean = "retained alignment support / successful samples, including zero support",
          rna_bases = "retained RNA aligned-base observations at SNV; unavailable for other variant types",
          limitations = "descriptive RNA evidence; not library-size normalized, formal PSI or causal inference; failed and missing samples retain their states"))
      jsonlite::write_json(x, file, auto_unbox = TRUE, pretty = TRUE, na = "null")
    })
    invisible(list(result = result, lookup_task = lookup_task, analysis_task = analysis_task,
      results_stale = results_stale, selected_record = selected_record,
      active_mode = active_mode, active_job = active_job, job_state = job_state,
      single_submit_task = single_submit_task, resume_task = resume_task, batch_task = batch_task, batch_outcomes = batch_outcomes,
      job_dashboard = job_dashboard, association = association, bin_ratio_association = bin_ratio_association,
      open_saved_job = open_saved_job, full_result = full_result,
      show_from_set = function(keys, queue = FALSE) {
        req(is_active(), length(keys))
        if (queue) {
          updateTextAreaInput(session, "batch_queries", value = paste(keys, collapse = "\n"))
          bslib::nav_select("result_tabs", "Jobs", session = session)
        } else {
          updateTextInput(session, "query", value = keys[[1L]])
          bslib::nav_select("result_tabs", "Genotype comparison", session = session)
          start_lookup(keys[[1L]])
        }
      }))
  })
}
