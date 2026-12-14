rule get_backbone_file:
    output:
        path_full="resources/backbone/{assembly_code}_{window_mode}_{window_size}_{step}.bed",
        path_mask="resources/backbone/{assembly_code}_{window_mode}_{window_size}_{step}.mask.bed"
    input:
        path_chrom_sizes="resources/reference_data/chrom_sizes/{assembly_code}.clean.chrom.sizes",
        # NOTE (2026-12-14): BED of the regions only for window_mode "custom" (a function on the wildcard, so the binned
        # backbones used by Repli-seq / Hi-C / DARs in custom mode do not depend on it and are not rebuilt when it changes)
        path_custom_backbone=lambda wildcards: CUSTOM_BACKBONE_PATH if wildcards.window_mode == "custom" else []
    params:
        path_mask=config["input_path_masks"][0],
        custom_arg=lambda wildcards, input: f"--input_path_custom_backbone={input.path_custom_backbone}" if wildcards.window_mode == "custom" else ""
    log:
        "logs/get_backbone_file/{assembly_code}_{window_mode}_{window_size}_{step}.log"
    conda:
        "../../envs/r_backbone.yml"
    shell:
        """
        Rscript workflow/scripts/get_backbone_file.R \
        --input_path_chrom_sizes={input.path_chrom_sizes} \
        --input_path_mask={params.path_mask} \
        --output_path_full={output.path_full} \
        --output_path_mask={output.path_mask} \
        --window_mode="{wildcards.window_mode}" \
        --window_size={wildcards.window_size} \
        --step={wildcards.step} {params.custom_arg} 2>{log}
        """