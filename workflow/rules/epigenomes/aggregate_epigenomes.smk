rule aggregate_epigenomes:
    output:
        "data/epigenomes/{tissue_type_Roadmap}_{sample_type}_{liftover_str}_{file_format}_{assembly_code}_{window_mode}_{window_size}_{step}"
    input:
        # NOTE (2026-12-14): inputs are now named; the EID -> tissue mapping is needed to weight epigenomes by tissue
        processed="resources/epigenomes/checks/processing/{tissue_type_Roadmap}_{sample_type}_{liftover_str}_{file_format}_{assembly_code}_{window_mode}_{window_size}_{step}",
        mapping_file=lambda wildcards: checkpoints.get_mapping_EID_tt.get().output[0]
    params:
        # NOTE (2026-12-14): anyTissueW -> each tissue weighs 1/T, split equally among its epigenomes;
        # every other value -> plain mean over epigenomes (unchanged behaviour)
        weighting=lambda wildcards: "tissue" if wildcards.tissue_type_Roadmap == "anyTissueW" else "none"
    conda:
        "../../envs/r_roadmap.yml"
    log:
        "logs/aggregate_epigenomes/{tissue_type_Roadmap}_{sample_type}_{liftover_str}_{file_format}_{assembly_code}_{window_mode}_{window_size}_{step}.log"
    shell:
        """
        Rscript workflow/scripts/aggregate_epigenomes.R \
        --input_path={input.processed} \
        --input_path_mapping={input.mapping_file} \
        --weighting={params.weighting} \
        --output_path={output} 2>{log}
        """
