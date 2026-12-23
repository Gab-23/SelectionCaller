rule get_CNVkit_scaling_factors_atacseq:
    # NOTE (22/12/2026): the mode now sits ABOVE the sample directory, because
    # get_counts_atacseq.R globs the coverage/cnvkit folders recursively and takes the sample name
    # from basename(dirname(file)): without this level a single_cell run would silently merge the
    # bulk samples into its own count matrix. This rule is BAM-driven, so it is bulk-only and the
    # wildcard is constrained accordingly - a single_cell request fails loudly instead of
    # resolving to bulk files.
    wildcard_constraints:
        atacseq_mode="bulk"
    output:
        "resources/atacseq/files/cnvkit/{atacseq_mode}/{SRA_id}/{SRA_id}_{assembly_code}_{window_mode}_{window_size}_{step}_{mapq_thr}.scaling"
    input:
        path_backbone="resources/backbone/{assembly_code}_{window_mode}_{window_size}_{step}.mask.filtered.sorted.bed",
        path_cnr="resources/atacseq/files/cnvkit/{atacseq_mode}/{SRA_id}/{SRA_id}_{assembly_code}_{window_mode}_{window_size}_{step}_{mapq_thr}.processed"
    log:
        "logs/get_CNVkit_scaling_factors/{SRA_id}_{assembly_code}_{window_mode}_{window_size}_{step}_{mapq_thr}_{atacseq_mode}.log"
    conda:
        "../../envs/bedtools.yml"
    shell:
        """
        bedtools closest -a {input.path_backbone} \
        -b <(bedtools sort -i {input.path_cnr}) \
        -wa -wb | \
        awk -v OFS='\t' '{{print $1,$2,$3,$4,$5"_"$6"_"$7,$8}}' \
        > {output} 2>{log}
        """