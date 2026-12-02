# Differential site usage following the two-group diffSpliSER edgeR model.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply counts TSV, targets TSV and destination.")
if (!requireNamespace("edgeR", quietly = TRUE)) stop("Install Bioconductor edgeR in the R library for this session.")
d <- read.delim(args[1L], check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
t <- read.delim(args[2L], check.names = FALSE, quote = "", comment.char = "", colClasses = "character")
if (!all(c("Sample", "Group", "Library_size") %in% names(t)) || anyNA(t$Sample) ||
    anyDuplicated(t$Sample) || any(!nzchar(trimws(t$Sample))) || anyNA(t$Group) ||
    any(!nzchar(trimws(t$Group)))) stop("Targets need unique Sample, Group and positive mapped Library_size.")
samples <- sub("_alpha$", "", names(d)[endsWith(names(d), "_alpha")])
if (!setequal(samples, t$Sample)) stop("Targets must match every sample in the evidence table exactly once.")
t <- t[match(samples, t$Sample), , drop = FALSE]
groups <- sort(unique(t$Group), method = "radix")
sizes <- suppressWarnings(as.numeric(t$Library_size))
if (length(groups) != 2L || any(table(t$Group) < 2L) ||
    any(!is.finite(sizes) | sizes <= 0 | sizes != floor(sizes)))
  stop("Supply two groups with at least two independent samples each and positive integer mapped library sizes.")
sse <- as.matrix(d[paste0(samples, "_SSE")])
sse_mean <- rowMeans(sse)
keep <- is.finite(sse_mean) & sse_mean > 0.05 & sse_mean < 0.95
if (!any(keep)) stop("No sites pass complete coverage and mean SSE between 0.05 and 0.95.")
counts <- as.matrix(d[keep, as.vector(rbind(paste0(samples, "_alpha"), paste0(samples, "_beta"))), drop = FALSE])
labels <- d[keep, c("Region", "Site", "Strand", "Gene"), drop = FALSE]
cell <- factor(paste(rep(match(t$Group, groups), each = 2L), c("alpha", "beta")),
               levels = c("1 alpha", "1 beta", "2 alpha", "2 beta"))
design <- model.matrix(~ 0 + cell)
y <- edgeR::DGEList(counts, lib.size = rep(sizes, each = 2L))
y <- edgeR::estimateDisp(y, design, trend = "none")
fit <- edgeR::glmFit(y, design)
# Positive logFC means higher alpha relative to beta in group 2.
lrt <- edgeR::glmLRT(fit, contrast = c(-1, 1, 1, -1))
tab <- lrt$table
tab$FDR <- p.adjust(tab$PValue, method = "BH")
labels$group1 <- groups[1L]
labels$group2 <- groups[2L]
labels$delta_SSE <- rowMeans(sse[keep, t$Group == groups[2L], drop = FALSE]) -
  rowMeans(sse[keep, t$Group == groups[1L], drop = FALSE])
write.table(cbind(labels, tab), args[3L], sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(tab), "sites tested using edgeR", as.character(utils::packageVersion("edgeR")), "\n")
