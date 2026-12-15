source("workflow/scripts/helpers/define_windows.R")                               # get helper functions
source("workflow/scripts/helpers/generate_backbone.R")

options(scipen=999)                                                               # unable scientific notation           

args <- R.utils::commandArgs(trailingOnly = TRUE, asValues = TRUE)                # read args


input_path_chrom_sizes         <- args$input_path_chrom_sizes
input_path_mask                <- args$input_path_mask
output_path_mask               <- args$output_path_mask
output_path_full               <- args$output_path_full
window_mode                    <- args$window_mode
window_size                    <- as.integer(args$window_size)
step                           <- as.integer(args$step)
# NOTE (2026-12-14): only for window_mode "custom": BED of user-given regions used as backbone instead of generated windows
input_path_custom_backbone     <- args$input_path_custom_backbone
# NOTE (2026-12-15): only for window_mode "custom": lookup table binID <-> region ID (clusterID) written next to the given BED
output_path_lookup             <- args$output_path_lookup

chrom_sizes <- read.table(file = input_path_chrom_sizes,                          # read chrom sizes file
                          header = F,
                          sep = "\t",
                          col.names = c("chr", "size"))

chrom_sizes <- setNames(as.integer(chrom_sizes$size),                             # from df to named vector
                        as.character(chrom_sizes$chr))

if (window_mode != "custom") {

windows <- define_windows(mode = window_mode,                                     # define Granges of chromosomes
                          step = step,
                          window_size = window_size,
                          chrom_sizes_canon = chrom_sizes)

backbone_full <- generate_backbone(windows)                                       # generate backbone

backbone_full$start <- backbone_full$start - 1                                    # set BED file coordinate (0-based, half-open)

if(file.exists(input_path_mask)){                                                 # if the mask file is provided, we use that one, otherwise, we use the full backbone as mask
  backbone_mask <- read.table(file = input_path_mask, header = F, sep = "\t")
} else {
  backbone_mask <- backbone_full
  stopifnot(identical(backbone_mask, backbone_full))
}

} else {

# NOTE (2026-12-14, changed 2026-12-15): custom backbone. The input BED (tab-separated, no header, 0-based half-open) has
# 4 columns: chr (with the "chr" prefix), start, end, clusterID (the region's own ID, unique, kept exactly as given).
# The pipeline needs binIDs "<chrom without chr>_<index>" (the ML reads the chromosome from them), so they are assigned here:
# per chromosome, in order of start, end, clusterID. The lookup table (binID, clusterID, chr, start, end) of ALL given rows
# is written to output_path_lookup. Regions may overlap and may share identical coordinates (kept, only counted).
# Regions on chromosomes outside the clean chromosome sizes (e.g. chrY, as for the binned backbones) are removed from the
# backbone and counted (they stay in the lookup). The mask is the full backbone (bin-level masks do not apply).
if (is.null(input_path_custom_backbone) || !file.exists(input_path_custom_backbone)) {
  stop(sprintf("window_mode is 'custom' but the custom backbone BED '%s' does not exist", input_path_custom_backbone))
}
if (is.null(output_path_lookup)) {
  stop("window_mode is 'custom' but --output_path_lookup (binID <-> clusterID table) is missing")
}
if (file.exists(input_path_mask)) {
  stop(sprintf("window_mode is 'custom' but a mask file is given (%s): masks are defined on bins, set input_path_masks to a non-existing file", input_path_mask))
}

custom_regions <- read.table(file = input_path_custom_backbone, header = F, sep = "\t",
                             colClasses = "character", comment.char = "", quote = "")
if (ncol(custom_regions) != 4) {
  stop(sprintf("custom backbone %s has %d columns, expected 4 (chr, start, end, clusterID) without header",
               input_path_custom_backbone, ncol(custom_regions)))
}
colnames(custom_regions) <- c("chr", "start", "end", "clusterID")

# coordinates: integers, start >= 0, end > start
if (any(!grepl("^[0-9]+$", custom_regions$start)) || any(!grepl("^[0-9]+$", custom_regions$end))) {
  stop(sprintf("custom backbone %s: start / end must be non-negative integers (is there a header line?)", input_path_custom_backbone))
}
custom_regions$start <- as.numeric(custom_regions$start)
custom_regions$end <- as.numeric(custom_regions$end)
if (any(custom_regions$end <= custom_regions$start)) {
  stop(sprintf("custom backbone %s: %d regions with end <= start", input_path_custom_backbone,
               sum(custom_regions$end <= custom_regions$start)))
}
if (any(!grepl("^chr", custom_regions$chr))) {
  stop(sprintf("custom backbone %s: chromosome names must start with 'chr' (e.g. %s)", input_path_custom_backbone,
               custom_regions$chr[!grepl("^chr", custom_regions$chr)][1]))
}

# clusterID: unique, not empty
if (any(custom_regions$clusterID == "")) {
  stop(sprintf("custom backbone %s: %d rows with an empty clusterID", input_path_custom_backbone, sum(custom_regions$clusterID == "")))
}
if (anyDuplicated(custom_regions$clusterID)) {
  stop(sprintf("custom backbone %s: %d duplicated clusterIDs (e.g. %s)", input_path_custom_backbone,
               sum(duplicated(custom_regions$clusterID)), custom_regions$clusterID[duplicated(custom_regions$clusterID)][1]))
}

# binIDs: per chromosome, 1..n in order of start, end, clusterID (deterministic for the same BED)
# NOTE (2026-12-15, fix): chromosomes in the order of the chromosome sizes file (as the binned backbones), not alphabetical:
# filter_backbone runs bedtools coverage -sorted with the genome file, which refuses any other chromosome order
# (first real run failed on chr10 before chr2). Chromosomes not in the file (e.g. chrY) go last; the binIDs do not change.
chromosome_rank <- match(custom_regions$chr, names(chrom_sizes))
custom_regions <- custom_regions[order(chromosome_rank, custom_regions$chr, custom_regions$start, custom_regions$end,
                                       custom_regions$clusterID), ]
index_in_chromosome <- ave(seq_len(nrow(custom_regions)), custom_regions$chr, FUN = seq_along)
custom_regions$binID <- paste0(sub("^chr", "", custom_regions$chr), "_", index_in_chromosome)

lookup <- custom_regions[, c("binID", "clusterID", "chr", "start", "end")]
lookup$start <- format(lookup$start, scientific = FALSE, trim = TRUE)
lookup$end <- format(lookup$end, scientific = FALSE, trim = TRUE)
write.table(x = lookup, file = output_path_lookup, quote = F, sep = "\t", row.names = F, col.names = T)
message(sprintf("custom backbone: %d regions, binIDs assigned, lookup written to %s", nrow(lookup), output_path_lookup))

backbone_full <- custom_regions[, c("chr", "start", "end", "binID")]

# rows sharing identical coordinates are kept (each has its own binID and gets identical features), only counted
coord_key <- paste(backbone_full$chr, backbone_full$start, backbone_full$end)
message(sprintf("custom backbone: %d rows repeat the coordinates of another row (kept, they get identical features)",
                sum(duplicated(coord_key))))

# chromosomes outside the clean chromosome sizes are removed (counted per chromosome)
outside <- !(backbone_full$chr %in% names(chrom_sizes))
if (any(outside)) {
  removed_per_chr <- table(backbone_full$chr[outside])
  message(sprintf("custom backbone: %d of %d regions removed, on chromosomes not in %s: %s",
                  sum(outside), nrow(backbone_full), input_path_chrom_sizes,
                  paste(names(removed_per_chr), removed_per_chr, sep = "=", collapse = ", ")))
  backbone_full <- backbone_full[!outside, ]
}
beyond_end <- backbone_full$end > chrom_sizes[backbone_full$chr]
if (any(beyond_end)) {
  stop(sprintf("custom backbone %s: %d regions end beyond their chromosome size (wrong assembly?)",
               input_path_custom_backbone, sum(beyond_end)))
}

# overlapping regions (including identical coordinates) are allowed, only counted; backbone_full is sorted by chr, start
same_chr_as_previous <- c(FALSE, backbone_full$chr[-1] == backbone_full$chr[-nrow(backbone_full)])
previous_max_end <- ave(backbone_full$end, backbone_full$chr, FUN = cummax)
overlaps_previous <- same_chr_as_previous & backbone_full$start < c(0, previous_max_end[-nrow(backbone_full)])
message(sprintf("custom backbone: %d regions kept, %d overlap a previous region on the same chromosome",
                nrow(backbone_full), sum(overlaps_previous)))

backbone_full$start <- format(backbone_full$start, scientific = FALSE, trim = TRUE)
backbone_full$end <- format(backbone_full$end, scientific = FALSE, trim = TRUE)
backbone_mask <- backbone_full

}

write.table(x = backbone_full,                                                    # write output
            file = output_path_full, 
            quote = F, sep = "\t", 
            row.names = F, col.names = F)

write.table(x = backbone_mask,                                                    # write output
            file = output_path_mask, 
            quote = F, sep = "\t", 
            row.names = F, col.names = F)