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

# NOTE (2026-12-14): custom backbone. The input BED (tab-separated, no header, 0-based half-open) must have 4 columns:
# chr (with the "chr" prefix), start, end, binID = "<chrom without chr>_<index>" (e.g. 11_1), unique. Regions may overlap,
# but identical coordinates are refused (one row per region). Regions on chromosomes outside the clean chromosome sizes
# (e.g. chrY, as for the binned backbones) are removed and counted. The mask is the full backbone (bin-level masks do not apply).
if (is.null(input_path_custom_backbone) || !file.exists(input_path_custom_backbone)) {
  stop(sprintf("window_mode is 'custom' but the custom backbone BED '%s' does not exist", input_path_custom_backbone))
}
if (file.exists(input_path_mask)) {
  stop(sprintf("window_mode is 'custom' but a mask file is given (%s): masks are defined on bins, set input_path_masks to a non-existing file", input_path_mask))
}

backbone_full <- read.table(file = input_path_custom_backbone, header = F, sep = "\t",
                            colClasses = "character", comment.char = "#")
if (ncol(backbone_full) != 4) {
  stop(sprintf("custom backbone %s has %d columns, expected 4 (chr, start, end, binID) without header",
               input_path_custom_backbone, ncol(backbone_full)))
}
colnames(backbone_full) <- c("chr", "start", "end", "binID")

# coordinates: integers, start >= 0, end > start
if (any(!grepl("^[0-9]+$", backbone_full$start)) || any(!grepl("^[0-9]+$", backbone_full$end))) {
  stop(sprintf("custom backbone %s: start / end must be non-negative integers (is there a header line?)", input_path_custom_backbone))
}
backbone_full$start <- as.numeric(backbone_full$start)
backbone_full$end <- as.numeric(backbone_full$end)
if (any(backbone_full$end <= backbone_full$start)) {
  stop(sprintf("custom backbone %s: %d regions with end <= start", input_path_custom_backbone,
               sum(backbone_full$end <= backbone_full$start)))
}

# binID: unique, format <chrom without chr>_<integer>, chromosome part equal to the chr column
if (anyDuplicated(backbone_full$binID)) {
  stop(sprintf("custom backbone %s: %d duplicated binIDs (e.g. %s)", input_path_custom_backbone,
               sum(duplicated(backbone_full$binID)), backbone_full$binID[duplicated(backbone_full$binID)][1]))
}
binID_ok <- grepl("^[^_]+_[0-9]+$", backbone_full$binID) &
             sub("_[0-9]+$", "", backbone_full$binID) == sub("^chr", "", backbone_full$chr)
if (!all(binID_ok)) {
  stop(sprintf("custom backbone %s: %d binIDs not in the format <chrom without chr>_<index> matching their chr column (e.g. %s on %s)",
               input_path_custom_backbone, sum(!binID_ok), backbone_full$binID[!binID_ok][1], backbone_full$chr[!binID_ok][1]))
}

# one row per region
coord_key <- paste(backbone_full$chr, backbone_full$start, backbone_full$end)
if (anyDuplicated(coord_key)) {
  stop(sprintf("custom backbone %s: %d rows repeat the coordinates of another row (e.g. %s); keep one row per region",
               input_path_custom_backbone, sum(duplicated(coord_key)), coord_key[duplicated(coord_key)][1]))
}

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

# overlapping regions are allowed (each keeps its own features), only counted
backbone_order <- order(backbone_full$chr, backbone_full$start)
sorted_backbone <- backbone_full[backbone_order, ]
same_chr_as_previous <- c(FALSE, sorted_backbone$chr[-1] == sorted_backbone$chr[-nrow(sorted_backbone)])
previous_max_end <- ave(sorted_backbone$end, sorted_backbone$chr, FUN = cummax)
overlaps_previous <- same_chr_as_previous & sorted_backbone$start < c(0, previous_max_end[-nrow(sorted_backbone)])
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