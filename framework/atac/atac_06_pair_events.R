# BURNER (22/12/2026, Gab): per-SAMPLE ATAC events from the single-cell pseudobulk, 100 kb bins.
# Mirrors atac_pair_events.R step for step (edgeR, TMM, GC loess offset, trended dispersion from the
# normals, per-pair GLM + LRT, BH within the pair, event = FDR < 0.05). Only the inputs differ:
#   pair      = the 14 samples with >=50 tumour AND >=50 benign epithelial nuclei in the SAME library;
#               "tumour" = that sample's tumour nuclei, "NAT" = that sample's benign epithelial nuclei.
#   dispersion= trended, from the 14 BENIGN EPITHELIAL columns, intercept-only design
#               (the analogue of "the normals of that study").
# --correct yes: the CNA-predicted shift is added to the TUMOUR column's offset, so the null absorbs
#   what the TCGA CNA frequencies explain and only the unexplained part can produce an event.
#   per pair: d[b] = log2 CPM ratio ; OLS d ~ ampl.frequency + del.frequency ; offset += log(2^fitted)
suppressMessages(library(edgeR))
args <- R.utils::commandArgs(trailingOnly = TRUE, asValues = TRUE)
base    <- if (is.null(args$base)) "/hpcnfs/scratch/MS/ieo7429/pseudobulk" else args$base
fdr_thr <- if (is.null(args$fdr)) 0.05 else as.numeric(args$fdr)
correct <- !is.null(args$correct) && args$correct == "yes"
outdir  <- args$out_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...))

counts <- read.delim(file.path(base, "edger/counts_100kb.tsv"), check.names = FALSE)
rownames(counts) <- counts$binID; counts$binID <- NULL
mat <- as.matrix(counts)
libs <- read.delim(file.path(base, "edger/library_sizes.tsv"))
meta <- read.delim(file.path(base, "edger/samples.tsv"))
cna  <- read.delim(file.path(base, "edger/cna_freq.tsv"))
gc   <- read.delim("/hpcnfs/scratch/MS/ieo7429/SelectionCaller/data/GC/hg38_binned_100000_0")
libsize <- setNames(libs$library_size, libs$sample)[colnames(mat)]
meta <- meta[match(colnames(mat), meta$sample), ]
msg("counts: %d bins x %d columns (%d tumour, %d benign epithelial); correct = %s",
    nrow(mat), ncol(mat), sum(meta$condition == "tumor"), sum(meta$condition == "NAT"), correct)

# ---- normalisation: TMM + per-column GC loess offset (same code as the bulk script) ----
nf <- calcNormFactors(DGEList(mat, lib.size = libsize))$samples$norm.factors
efflib <- libsize * nf
gc_vec <- gc$GC_content[match(rownames(mat), gc$binID)]
ok <- is.finite(gc_vec)
logy <- log(sweep(mat + 0.5, 2, efflib, "/"))
set.seed(1)
fit_idx <- which(ok); if (length(fit_idx) > 20000) fit_idx <- sort(sample(fit_idx, 20000))
gc_eval <- pmin(pmax(gc_vec[ok], min(gc_vec[fit_idx])), max(gc_vec[fit_idx]))
curves <- matrix(0, nrow(mat), ncol(mat), dimnames = dimnames(mat))
for (j in seq_len(ncol(mat))) {
  lo <- loess(y ~ x, data = data.frame(y = logy[fit_idx, j], x = gc_vec[fit_idx]), span = 0.3,
              degree = 1, family = "symmetric")
  curves[ok, j] <- predict(lo, newdata = data.frame(x = gc_eval))
}
gc_off <- curves - rowMeans(curves); gc_off[!ok, ] <- 0
OFF <- matrix(log(efflib), nrow(mat), ncol(mat), byrow = TRUE, dimnames = dimnames(mat)) + gc_off
msg("normalisation: TMM factors %s; GC offset on %d of %d bins",
    paste(range(round(nf, 3)), collapse = "-"), sum(ok), nrow(mat))

# ---- dispersion from the benign epithelial columns, intercept-only ----
nat <- meta$sample[meta$condition == "NAT"]
y <- DGEList(mat[, nat, drop = FALSE]); y$offset <- OFF[, nat, drop = FALSE]
DISP <- estimateGLMTrendedDisp(y, design = matrix(1, length(nat), 1))$trended.dispersion
msg("trended dispersion from %d benign epithelial columns: median %.4f (BCV %.3f)",
    length(nat), median(DISP), sqrt(median(DISP)))

# ---- per-pair test ----
donors <- unique(meta$donor)
open_n <- integer(nrow(mat)); close_n <- integer(nrow(mat)); rows <- list()
# NOTE (23/12/2026, Gab: "now write the null"): keep the PER-PAIR event indicators, not only their
# sum. atac_11_pair_null.py re-places each pair's own events, so it needs to know which bins that
# pair called. Nothing about the test changes - these are the same op / cl used below.
open_mat  <- matrix(0L, nrow(mat), length(donors), dimnames = list(rownames(mat), donors))
close_mat <- matrix(0L, nrow(mat), length(donors), dimnames = list(rownames(mat), donors))
ampl <- cna$ampl.frequency[match(rownames(mat), cna$binID)]
del  <- cna$del.frequency[match(rownames(mat), cna$binID)]
for (d in donors) {
  s_t <- meta$sample[meta$donor == d & meta$condition == "tumor"]
  s_n <- meta$sample[meta$donor == d & meta$condition == "NAT"]
  off <- OFF[, c(s_n, s_t)]
  if (correct) {
    cpm_t <- (mat[, s_t] + 0.5) / exp(OFF[, s_t]); cpm_n <- (mat[, s_n] + 0.5) / exp(OFF[, s_n])
    dlr <- log2(cpm_t / cpm_n)
    keep <- is.finite(dlr) & is.finite(ampl) & is.finite(del)
    fit <- lm(dlr[keep] ~ ampl[keep] + del[keep])
    pred <- rep(0, nrow(mat))
    pred[keep] <- as.numeric(cbind(1, ampl[keep], del[keep]) %*% coef(fit))
    off[, 2] <- off[, 2] + log(2^pred)          # tumour column: null absorbs the CNA-expected shift
  }
  yy <- DGEList(mat[, c(s_n, s_t)]); yy$offset <- off
  design <- cbind(intercept = 1, alt = c(0, 1))
  r <- glmLRT(glmFit(yy, design, dispersion = DISP), coef = 2)$table
  fdr <- p.adjust(r$PValue, "BH")
  op <- fdr < fdr_thr & r$logFC > 0; cl <- fdr < fdr_thr & r$logFC < 0
  open_n <- open_n + as.integer(op); close_n <- close_n + as.integer(cl)
  open_mat[, d] <- as.integer(op); close_mat[, d] <- as.integer(cl)
  rows[[d]] <- data.frame(donor = d, n_open = sum(op), n_close = sum(cl))
  msg("  %-16s open %6d  close %6d", d, sum(op), sum(cl))
}
ev <- data.frame(binID = rownames(mat), n_pairs = length(donors),
                 atac_open = open_n, atac_close = close_n)
write.table(ev, file.path(outdir, "bin_events.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, rows), file.path(outdir, "pair_summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
# per-pair indicators, one file per layer: rows = bins (binID first column), columns = the pairs.
for (lay in c("open", "close")) {
  M <- if (lay == "open") open_mat else close_mat
  gz <- gzfile(file.path(outdir, sprintf("pair_events_%s.tsv.gz", lay)), "w")
  write.table(data.frame(binID = rownames(mat), M, check.names = FALSE), gz,
              sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
}
msg("written per-pair indicators: pair_events_open.tsv.gz, pair_events_close.tsv.gz")
msg("TOTAL open %d close %d over %d bins x %d pairs -> share open %.4f close %.4f",
    sum(open_n), sum(close_n), nrow(mat), length(donors),
    sum(open_n)/(nrow(mat)*length(donors)), sum(close_n)/(nrow(mat)*length(donors)))
msg("written %s/bin_events.tsv", outdir)
