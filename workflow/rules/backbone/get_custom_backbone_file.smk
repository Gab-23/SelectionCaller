# NOTE (2026-12-15): backbone of window_mode "custom" (see config parsing in the snakefile). Reads the BED given in
# custom_backbone_path (chr, start, end, clusterID), assigns binIDs "<chrom>_<index>" and writes, next to the given BED,
# the lookup table binID <-> clusterID (CUSTOM_LOOKUP_PATH, e.g. resources/METEOR/<BED name>.binID_lookup.tsv).
# Paths are fixed at parse time (one custom backbone per config), so the rule exists only in custom mode.
if WINDOW_MODE_IS_CUSTOM:
    rule get_custom_backbone_file:
        output:
            path_full=f"resources/backbone/{assembly_code}_custom_{window_sizes[0]}_{steps[0]}.bed",
            path_mask=f"resources/backbone/{assembly_code}_custom_{window_sizes[0]}_{steps[0]}.mask.bed",
            path_lookup=CUSTOM_LOOKUP_PATH
        input:
            path_chrom_sizes=f"resources/reference_data/chrom_sizes/{assembly_code}.clean.chrom.sizes",
            path_custom_backbone=CUSTOM_BACKBONE_PATH
        params:
            path_mask=config["input_path_masks"][0]
        log:
            f"logs/get_backbone_file/{assembly_code}_custom_{window_sizes[0]}_{steps[0]}.log"
        conda:
            "../../envs/r_backbone.yml"
        shell:
            """
            Rscript workflow/scripts/get_backbone_file.R \
            --input_path_chrom_sizes={input.path_chrom_sizes} \
            --input_path_mask={params.path_mask} \
            --input_path_custom_backbone={input.path_custom_backbone} \
            --output_path_full={output.path_full} \
            --output_path_mask={output.path_mask} \
            --output_path_lookup={output.path_lookup} \
            --window_mode=custom \
            --window_size={window_sizes[0]} \
            --step={steps[0]} 2>{log}
            """
