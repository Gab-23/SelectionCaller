# NOTE (2026-12-14): custom backbone (window_mode "custom"). Repli-seq, Hi-C and DARs need regular bins, so they are computed
# on the standard binned backbone of CUSTOM_FEATURE_BIN_SIZE bp (config custom_backbone_feature_bin_size) and copied onto
# the custom regions here (bp-weighted mean of the overlapping bins, see map_bins_to_custom_regions.R).
# The output has the same file name as the module output would have on the custom backbone, under data/custom_mapped/<module>/;
# the input is that same file name with the custom window tokens (custom_<window_size>_<step>) replaced by binned_<bin size>_0.
import re

def bin_level_file_for_custom(wildcards):
    custom_token = re.compile(r"_custom_[0-9]+_[0-9]+_")
    if len(custom_token.findall(wildcards.file_name)) != 1:
        raise ValueError(f"map_bins_to_custom_regions: expected exactly one '_custom_<size>_<step>_' token in {wildcards.file_name}")
    binned_name = custom_token.sub(f"_binned_{CUSTOM_FEATURE_BIN_SIZE}_0_", wildcards.file_name)
    return f"data/{wildcards.module}/{binned_name}"

rule map_bins_to_custom_regions:
    output:
        path_mapped="data/custom_mapped/{module}/{file_name}"
    input:
        path_bin_values=bin_level_file_for_custom,
        path_bin_backbone=lambda wildcards: f"resources/backbone/{assembly_code}_binned_{CUSTOM_FEATURE_BIN_SIZE}_0.filtered.sorted.bed",
        path_custom_backbone=lambda wildcards: f"resources/backbone/{assembly_code}_custom_{window_sizes[0]}_{steps[0]}.filtered.sorted.bed"
    wildcard_constraints:
        module="repliseq|hic|atacseq",
        file_name="[^/]+"
    log:
        "logs/map_bins_to_custom_regions/{module}/{file_name}.log"
    conda:
        "../../envs/r_backbone.yml"
    shell:
        """
        Rscript workflow/scripts/map_bins_to_custom_regions.R \
        --input_path_bin_values={input.path_bin_values} \
        --input_path_bin_backbone={input.path_bin_backbone} \
        --input_path_custom_backbone={input.path_custom_backbone} \
        --output_path={output.path_mapped} 2>{log}
        """
