# Known-direction, deterministic synthetic differential usage and sample-order guard.
script <- normalizePath("scripts/spliser_diff.R")
root <- tempfile(); dir.create(root)
on.exit(unlink(root, recursive = TRUE))
samples <- LETTERS[1:6]
n <- 80L
set.seed(17)
d <- data.frame(Region = "chrT", Site = seq_len(n), Strand = "+", Gene = "G")
for (i in seq_along(samples)) {
  alpha <- rbinom(n, 50L, if (i <= 3L) .3 else .7)
  z <- samples[i]
  d[[paste0(z, "_alpha")]] <- alpha
  d[[paste0(z, "_beta")]] <- 50L - alpha
  d[[paste0(z, "_SSE")]] <- alpha / 50
}
targets <- data.frame(Sample = samples, Group = rep(c("A", "B"), each = 3L), Library_size = rep(1e6, 6))
write_tsv <- function(x, p) write.table(x, p, sep = "\t", quote = FALSE, row.names = FALSE)
paths <- file.path(root, c("counts.tsv", "targets.tsv", "out.tsv"))
write_tsv(d, paths[1])
write_tsv(targets[c(6, 5, 3, 1, 2, 4), ], paths[2])
r <- file.path(R.home("bin"), "Rscript")
stopifnot(system2(r, shQuote(c(script, paths))) == 0L)
answer <- read.delim(paths[3])
stopifnot(nrow(answer) == n, median(answer$logFC) > 0, median(answer$delta_SSE) > .2,
  all(answer$group2 == "B"), all(answer$FDR >= answer$PValue))
targets$Sample[6] <- "different"
write_tsv(targets, paths[2])
stopifnot(system2(r, shQuote(c(script, paths)), stdout = FALSE, stderr = FALSE) != 0L)
cat("SpliSER differential test passed.\n")
