# Translate the target of a custom backbone from clusterIDs to binIDs and keep only the regions of the filtered backbone.
# NOTE (2026-12-15): written for the opt-in config keys custom_target_path + custom_target_columns (e.g. delta beta N vs T
# of PRAD CpG clusters, resources/METEOR/<set>/delta_N_vs_T.tsv, used as it is).
#
# - clusterIDs not in the lookup table (i.e. not in the BED of the backbone) -> error (target and backbone do not match)
# - if the target file has chr / start / end, they must equal the backbone's coordinates for the same clusterID -> error otherwise
# - only the columns in --target_columns are kept (e.g. delta; N and T are not); they must be numeric
# - rows whose region was removed by the backbone filters (blacklist, chromosomes outside the clean chromosome sizes)
#   -> dropped, counted in the log
# - regions of the filtered backbone without a target row -> counted in the log (they get NA in the dataset)
#
# Inputs
#   --input_path_target           tab-separated, header, column clusterID + target column(s) (+ any other columns)
#   --input_path_lookup           lookup table from get_backbone_file.R (binID, clusterID, chr, start, end)
#   --input_path_custom_backbone  the filtered, sorted custom backbone (chr, start, end, binID)
#   --target_columns              comma-separated target column names, e.g. delta
# Output
#   --output_path                 tab-separated, header, binID + target column(s), backbone regions only
#
# Usage
#   Rscript workflow/scripts/process_custom_target.R --input_path_target=... --input_path_lookup=... \
#       --input_path_custom_backbone=... --target_columns=delta --output_path=...

args <- R.utils::commandArgs(trailingOnly = TRUE, asValues = TRUE)

input_path_target          <- args$input_path_target
input_path_lookup          <- args$input_path_lookup
input_path_custom_backbone <- args$input_path_custom_backbone
target_columns_arg         <- args$target_columns
output_path                <- args$output_path

for (arg_name in c("input_path_target", "input_path_lookup", "input_path_custom_backbone", "target_columns", "output_path")) {
  if (is.null(args[[arg_name]])) stop(sprintf("missing argument --%s", arg_name))
}
target_columns <- strsplit(target_columns_arg, ",")[[1]]

target <- read.delim(file = input_path_target, header = T, sep = "\t", check.names = F, quote = "",
                     colClasses = c(clusterID = "character"))
if (!("clusterID" %in% colnames(target))) {
  stop(sprintf("%s has no clusterID column (expected header: clusterID + target column(s))", input_path_target))
}
missing_columns <- setdiff(target_columns, colnames(target))
if (length(missing_columns) > 0) {
  stop(sprintf("%s: target columns not found: %s (columns: %s)", input_path_target,
               paste(missing_columns, collapse = ", "), paste(colnames(target), collapse = ", ")))
}
not_numeric <- target_columns[!sapply(target[target_columns], is.numeric)]
if (length(not_numeric) > 0) {
  stop(sprintf("%s: non-numeric target columns: %s", input_path_target, paste(not_numeric, collapse = ", ")))
}
if (anyDuplicated(target$clusterID)) {
  stop(sprintf("%s: %d duplicated clusterIDs (e.g. %s)", input_path_target, sum(duplicated(target$clusterID)),
               target$clusterID[duplicated(target$clusterID)][1]))
}

lookup <- read.delim(file = input_path_lookup, header = T, sep = "\t", quote = "",
                     colClasses = c(binID = "character", clusterID = "character", chr = "character"))

# clusterID -> binID
lookup_row <- match(target$clusterID, lookup$clusterID)
if (any(is.na(lookup_row))) {
  stop(sprintf("%s: %d clusterIDs are not in the custom backbone (lookup %s), e.g. %s: target and backbone do not match",
               input_path_target, sum(is.na(lookup_row)), input_path_lookup, target$clusterID[is.na(lookup_row)][1]))
}

# same coordinates in target and backbone, when the target file has them
if (all(c("chr", "start", "end") %in% colnames(target))) {
  same_coordinates <- target$chr == lookup$chr[lookup_row] &
                      target$start == lookup$start[lookup_row] &
                      target$end == lookup$end[lookup_row]
  if (!all(same_coordinates)) {
    stop(sprintf("%s: %d clusterIDs have coordinates different from the backbone BED (e.g. %s)", input_path_target,
                 sum(!same_coordinates), target$clusterID[!same_coordinates][1]))
  }
  message(sprintf("coordinates of all %d target rows equal those of the backbone", nrow(target)))
}

output <- data.frame(binID = lookup$binID[lookup_row], target[target_columns], check.names = F)

# keep only regions of the filtered backbone
binIDs_kept <- read.table(file = input_path_custom_backbone, header = F, sep = "\t", colClasses = "character")[[4]]
removed_by_filters <- !(output$binID %in% binIDs_kept)
message(sprintf("%s: %d target rows, %d dropped (their regions were removed by the backbone filters: blacklist / chromosomes)",
                basename(input_path_target), nrow(output), sum(removed_by_filters)))
output <- output[!removed_by_filters, , drop = F]

regions_without_target <- sum(!(binIDs_kept %in% output$binID))
message(sprintf("%d of %d backbone regions have no target row (NA in the dataset)", regions_without_target, length(binIDs_kept)))
for (column in target_columns) {
  message(sprintf("  %s: %d NA among the kept rows", column, sum(is.na(output[[column]]))))
}

write.table(x = output, file = output_path, quote = F, sep = "\t", row.names = F, col.names = T)
