# BURNER (22/12/2026, Gab): read one HTAN breast snATAC .rds and write its per-cell-type counts
# plus the per-cell QC medians. Seurat/Signac are not installed, so the object is read with
# readRDS and its slots taken as plain attributes (class(), slotNames() would need the class def).
# Output: one TSV per sample, WITH HEADER, later concatenated across the 25 samples.
args <- commandArgs(trailingOnly = TRUE)
rds_path <- args[1]
out_path <- args[2]

x  <- suppressWarnings(readRDS(rds_path))
md <- attributes(x)[["meta.data"]]
if (is.null(md)) stop("no meta.data slot in ", rds_path)
if (!"cell_type" %in% colnames(md)) stop("no cell_type column in ", rds_path)

sample_id <- if ("Piece_ID" %in% colnames(md)) as.character(md$Piece_ID[1]) else
             sub("\\.rds$", "", basename(rds_path))

# QC columns are not guaranteed to be present in every object: take what is there.
qc_median <- function(col) if (col %in% colnames(md)) median(md[[col]], na.rm = TRUE) else NA_real_

tab <- as.data.frame(table(cell_type = as.character(md$cell_type)), stringsAsFactors = FALSE)
colnames(tab) <- c("cell_type", "n_cells")

out <- data.frame(
  sample            = sample_id,
  cell_type         = tab$cell_type,
  n_cells           = tab$n_cells,
  n_cells_sample    = nrow(md),
  median_TSS        = qc_median("TSS.enrichment"),
  median_nucleosome = qc_median("nucleosome_signal"),
  median_blacklist  = qc_median("blacklist_ratio"),
  median_nCount     = qc_median("nCount_peaksMACS2"),
  stringsAsFactors  = FALSE
)
# header always written: col.names = TRUE
write.table(out, out_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
cat("wrote", nrow(out), "rows for", sample_id, "->", out_path, "\n")
