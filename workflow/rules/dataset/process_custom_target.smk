# NOTE (2026-12-15): opt-in target of a custom backbone (config custom_target_path + custom_target_columns, e.g. delta beta
# N vs T). The file is keyed by clusterID: process_custom_target.R translates it to binIDs with the lookup table written by
# get_custom_backbone_file, keeps only custom_target_columns, and drops rows whose region was removed by the backbone filters
# (blacklist, chromosomes outside the clean chromosome sizes); clusterIDs not in the backbone stop the run.
rule process_custom_target:
    output:
        path_target="data/custom_target/{assembly_code}_{window_mode}_{window_size}_{step}"
    input:
        path_target_raw=lambda wildcards: CUSTOM_TARGET_PATH,
        path_lookup=lambda wildcards: CUSTOM_LOOKUP_PATH,
        path_custom_backbone="resources/backbone/{assembly_code}_{window_mode}_{window_size}_{step}.filtered.sorted.bed"
    params:
        target_columns=lambda wildcards: ",".join(CUSTOM_TARGET_COLUMNS)
    wildcard_constraints:
        window_mode="custom"
    log:
        "logs/process_custom_target/{assembly_code}_{window_mode}_{window_size}_{step}.log"
    conda:
        "../../envs/r_backbone.yml"
    shell:
        """
        Rscript workflow/scripts/process_custom_target.R \
        --input_path_target={input.path_target_raw} \
        --input_path_lookup={input.path_lookup} \
        --input_path_custom_backbone={input.path_custom_backbone} \
        --target_columns={params.target_columns} \
        --output_path={output.path_target} 2>{log}
        """
