# BURNER (22/12/2026, Gab): extract cell barcodes per group from one HTAN breast snATAC .rds.
# Groups: "epithelial" = the three benign duct populations (both label vocabularies present in the
# cohort are harmonised here), "tumor" = the Tumor cluster. Barcodes in the Seurat object carry a
# "<sample>_" prefix, the fragments files do not, so the prefix is stripped.
# Usage: Rscript extract_barcodes.R <in.rds> <out_dir> <sample>
args <- commandArgs(trailingOnly = TRUE)
rds <- args[1]; out_dir <- args[2]; sample_id <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

x  <- suppressWarnings(readRDS(rds))
md <- attributes(x)[["meta.data"]]
if (is.null(md)) stop("no meta.data in ", rds)
if (!"cell_type" %in% colnames(md)) stop("no cell_type column in ", rds)

EPI <- c("Lum mature", "Luminal mature", "Lum progenitor", "Luminal progenitor", "Basal progenitor")
TUM <- c("Tumor")

ct <- as.character(md$cell_type)
bc <- rownames(md)
if (is.null(bc)) stop("meta.data has no rownames (barcodes) in ", rds)
# strip the "<sample>_" prefix: everything up to and including the first underscore that precedes
# the 16-base barcode. Done by regex so it works whatever the prefix text is.
bc_bare <- sub("^.*_([ACGTN]{10,}-[0-9]+)$", "\\1", bc)
n_unstripped <- sum(bc_bare == bc & !grepl("^[ACGTN]{10,}-[0-9]+$", bc))
if (n_unstripped > 0)
  warning(sample_id, ": ", n_unstripped, " barcodes did not match the expected pattern")

for (grp in c("epithelial", "tumor")) {
  keep <- ct %in% if (grp == "epithelial") EPI else TUM
  f <- file.path(out_dir, paste0(sample_id, ".", grp, ".barcodes.txt"))
  writeLines(bc_bare[keep], f)
  cat(sample_id, grp, sum(keep), "barcodes ->", f, "\n")
}
# a per-sample record of what was in the object, so nothing is dropped silently
tab <- as.data.frame(table(cell_type = ct), stringsAsFactors = FALSE)
tab$group <- ifelse(tab$cell_type %in% EPI, "epithelial",
             ifelse(tab$cell_type %in% TUM, "tumor", "excluded"))
write.table(cbind(sample = sample_id, tab),
            file.path(out_dir, paste0(sample_id, ".groups.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
