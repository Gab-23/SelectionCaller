# Copy bin-level feature values onto the regions of a custom backbone (window_mode "custom").
# NOTE (2026-12-14): written for features that need regular bins (Repli-seq, Hi-C eigenvectors, DARs logFC), which in
# custom mode are computed on the standard binned backbone and then mapped here onto the custom regions.
#
# Value of a region, per column: mean of the overlapping bins' values weighted by the bp of the region inside each bin.
# Bins with NA in that column are left out of that column's mean; a region with no overlapping bin carrying a value
# (e.g. the bin was removed by the blacklist filter) gets NA. Counts are written to stderr (the rule's log).
#
# Inputs
#   --input_path_bin_values      tab-separated, header, column binID + numeric feature columns (bin-level module output)
#   --input_path_bin_backbone    BED of the bins (chr, start, end, binID; 0-based), the backbone the values were computed on
#   --input_path_custom_backbone BED of the custom regions (chr, start, end, binID; 0-based)
# Output
#   --output_path                tab-separated, header, binID of the custom regions + the same feature columns
#
# Usage
#   Rscript workflow/scripts/map_bins_to_custom_regions.R --input_path_bin_values=... --input_path_bin_backbone=... \
#       --input_path_custom_backbone=... --output_path=...

`%>%` <- magrittr::`%>%`

args <- R.utils::commandArgs(trailingOnly = TRUE, asValues = TRUE)

input_path_bin_values       <- args$input_path_bin_values
input_path_bin_backbone     <- args$input_path_bin_backbone
input_path_custom_backbone  <- args$input_path_custom_backbone
output_path                 <- args$output_path

for (arg_name in c("input_path_bin_values", "input_path_bin_backbone", "input_path_custom_backbone", "output_path")) {
  if (is.null(args[[arg_name]])) stop(sprintf("missing argument --%s", arg_name))
}

read_bed <- function(path) {
  bed <- read.table(file = path, header = F, sep = "\t", colClasses = c("character", "numeric", "numeric", "character"))
  colnames(bed) <- c("chr", "start", "end", "binID")
  return(bed)
}

# ---- read inputs ----
bin_values <- read.delim(file = input_path_bin_values, header = T, sep = "\t", check.names = F)
if (!("binID" %in% colnames(bin_values))) stop(sprintf("%s has no binID column", input_path_bin_values))
feature_columns <- setdiff(colnames(bin_values), "binID")
not_numeric <- feature_columns[!sapply(bin_values[feature_columns], is.numeric)]
if (length(not_numeric) > 0) {
  stop(sprintf("%s: non-numeric feature columns cannot be averaged: %s", input_path_bin_values, paste(not_numeric, collapse = ", ")))
}

missing_binID <- is.na(bin_values$binID)
if (any(missing_binID)) {
  message(sprintf("%s: %d rows with missing binID removed", basename(input_path_bin_values), sum(missing_binID)))
  bin_values <- bin_values[!missing_binID, ]
}
if (anyDuplicated(bin_values$binID)) stop(sprintf("%s: duplicated binIDs", input_path_bin_values))

bin_backbone <- read_bed(input_path_bin_backbone)
custom_backbone <- read_bed(input_path_custom_backbone)

# ---- attach coordinates to the bin values ----
bins <- merge(bin_backbone, bin_values, by = "binID", all = F, sort = F)
n_values_without_bin <- sum(!(bin_values$binID %in% bin_backbone$binID))
if (n_values_without_bin > 0) {
  message(sprintf("%d of %d bins with values are not in the bin backbone %s and are not used",
                  n_values_without_bin, nrow(bin_values), basename(input_path_bin_backbone)))
}

# BED (0-based, half-open) -> GRanges (1-based, closed): start + 1
bins_gr <- GenomicRanges::GRanges(seqnames = bins$chr,
                                  ranges = IRanges::IRanges(start = bins$start + 1, end = bins$end))
regions_gr <- GenomicRanges::GRanges(seqnames = custom_backbone$chr,
                                     ranges = IRanges::IRanges(start = custom_backbone$start + 1, end = custom_backbone$end))

# ---- overlaps and bp of each region inside each bin ----
hits <- GenomicRanges::findOverlaps(regions_gr, bins_gr)
overlap_bp <- IRanges::width(GenomicRanges::pintersect(regions_gr[S4Vectors::queryHits(hits)],
                                                       bins_gr[S4Vectors::subjectHits(hits)]))

pairs <- data.frame(region_idx = S4Vectors::queryHits(hits), overlap_bp = overlap_bp)
pairs <- cbind(pairs, bins[S4Vectors::subjectHits(hits), feature_columns, drop = F])

# bp-weighted mean per region and column, leaving out bins with NA in that column
mapped <- pairs %>%
  dplyr::group_by(region_idx) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(feature_columns),
                                 ~ sum(.x * overlap_bp, na.rm = TRUE) / sum(overlap_bp[!is.na(.x)]))) %>%
  dplyr::ungroup()

# a column whose overlapping bins are all NA gives 0/0 = NaN: keep it as NA
mapped[feature_columns] <- lapply(mapped[feature_columns], function(x) { x[is.nan(x)] <- NA; x })

# ---- one row per custom region, regions without overlapping bins get NA ----
output <- data.frame(region_idx = seq_len(nrow(custom_backbone)), binID = custom_backbone$binID)
output <- merge(output, mapped, by = "region_idx", all.x = T, sort = F)
output <- output[order(output$region_idx), c("binID", feature_columns)]

n_regions_in_two_or_more_bins <- sum(table(pairs$region_idx) > 1)
n_regions_without_bin <- nrow(custom_backbone) - length(unique(pairs$region_idx))
message(sprintf("%s -> %d custom regions: %d overlap more than one bin (bp-weighted mean), %d overlap no bin with values (NA)",
                basename(input_path_bin_values), nrow(custom_backbone), n_regions_in_two_or_more_bins, n_regions_without_bin))
for (column in feature_columns) {
  message(sprintf("  %s: %d regions NA", column, sum(is.na(output[[column]]))))
}

write.table(x = output, file = output_path, quote = F, sep = "\t", row.names = F, col.names = T)
