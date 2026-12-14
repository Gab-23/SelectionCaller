source("workflow/scripts/helpers/import_table.R")

options(scipen=999)                                                               # unable scientific notation           

args <- R.utils::commandArgs(trailingOnly = TRUE, asValues = TRUE)                # read args

input_path             <- args$input_path
input_path_mapping     <- args$input_path_mapping                                 # NOTE (2026-12-14): EID -> tissue_type table (get_mapping_EID_tt)
weighting              <- args$weighting                                          # NOTE (2026-12-14): "none" (plain mean) or "tissue" (each tissue weighs 1/T)
output_path            <- args$output_path

`%>%` <- magrittr::`%>%`

file_names <- readLines(input_path)

epigenome_list <- lapply(X = file_names, FUN = import_table)

# NOTE (2026-12-14): weighted average across epigenomes. With weighting = "tissue" each tissue gets the same total
# weight 1/T, split equally among its n_t epigenomes (w = 1 / (T * n_t)), so tissues with many Roadmap epigenomes do
# not dominate. With weighting = "none" every epigenome weighs 1/N, i.e. the plain mean used before this change.
if (is.null(input_path_mapping) || is.null(weighting)) {
  stop("Missing argument: --input_path_mapping and --weighting ('none' or 'tissue') are both required")
}

mapping <- import_table(input_path_mapping)
if (anyDuplicated(mapping$epigenome_id) > 0) {
  stop("Duplicated epigenome_id in ", input_path_mapping, ": ",
       paste(unique(mapping$epigenome_id[duplicated(mapping$epigenome_id)]), collapse = ", "))
}

epigenome_ids <- sub(x = basename(file_names), pattern = "_.*", replacement = "")  # file names start with the Roadmap ID (see process_epigenomes.R)
if (anyDuplicated(epigenome_ids) > 0) {
  stop("The same epigenome ID appears more than once in ", input_path, ": ",
       paste(unique(epigenome_ids[duplicated(epigenome_ids)]), collapse = ", "))
}

tissue_of_epigenome <- mapping$tissue_type[match(epigenome_ids, mapping$epigenome_id)]
if (anyNA(tissue_of_epigenome)) {
  stop("Epigenome IDs not found in ", input_path_mapping, ": ",
       paste(epigenome_ids[is.na(tissue_of_epigenome)], collapse = ", "),
       " (check that the mapping table and the processed files come from the same Roadmap release)")
}

if (weighting == "tissue") {
  n_epigenomes_per_tissue <- table(tissue_of_epigenome)
  n_tissues               <- length(n_epigenomes_per_tissue)
  weights                 <- 1 / (n_tissues * as.numeric(n_epigenomes_per_tissue[tissue_of_epigenome]))
} else if (weighting == "none") {
  weights <- rep(1 / length(file_names), length(file_names))
} else {
  stop("Unknown --weighting value '", weighting, "': use 'none' or 'tissue'")
}

message("Weighting: ", weighting, " (", length(file_names), " epigenomes, ", length(unique(tissue_of_epigenome)), " tissues)")
message("Epigenomes per tissue: ", paste(names(table(tissue_of_epigenome)), table(tissue_of_epigenome), sep = "=", collapse = ", "))
message("Weight per epigenome: ", paste(epigenome_ids, tissue_of_epigenome, signif(weights, 4), sep = ":", collapse = ", "))

for (i in seq_along(epigenome_list)) {
  epigenome_list[[i]]$weight <- weights[i]                                        # one constant weight column per epigenome table
}

average_epigenome <- dplyr::bind_rows(epigenome_list) %>%                          # columns are matched by names, if a column is missing, filled by NA
                     dplyr::mutate(
                        dplyr::across(-c(binID, weight), ~ tidyr::replace_na(., 0)) # a state column missing for one epigenome means that epigenome has 0bp of
                     ) %>%                                                        # that state (ChromHMM states partition the whole genome), so it must be filled
                                                                                  # with 0 BEFORE averaging, not after: doing it after meant that mean() (with its
                                                                                  # default na.rm=FALSE) silently propagated NA -> the state's average collapsed
                                                                                  # to 0 for every bin as soon as a single epigenome lacked that state column,
                                                                                  # discarding real signal from every other epigenome that did have it.
                     dplyr::group_by(binID) %>%                                   # group by binID
                     dplyr::summarise(
                        dplyr::across(
                            -weight, ~ sum(.x * weight) / sum(weight)),           # NOTE (2026-12-14): weighted average (was mean); dividing by
                                                                                  # sum(weight) per bin keeps it a proper average; weight column is dropped here
                        .groups = 'drop') %>%
                     dplyr::arrange(
                        as.integer(sub(x = binID, "_(.*)", "")),                  # order for chr, bin
                        as.integer(sub(x = binID, "(.*?)_", ""))) %>%
                     dplyr::select(
                        binID,
                        all_of(setdiff(colnames(.), "binID")[order(as.integer(sub(x = setdiff(colnames(.), "binID"), "_(.*)", "")))]) # order for chromatin state
                        ) 

write.table(x = average_epigenome,                                                 # write output
            file = output_path, 
            quote = F, 
            sep = "\t", 
            row.names = F, 
            col.names = T)