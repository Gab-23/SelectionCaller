# NOTE (21/12/2026): -q replaced by -p for the PER-SAMPLE call. Genrich computes q by BH with m = genome
# length, so a single library whose best p-value is above 1/m gets q = 1 everywhere and calls no peaks
# (27 of 31 samples, run 10062658). The README's documented remedy is a p-value threshold. Also: the log
# path pointed at the conditionwise folder and nothing was ever written to it; now -v writes there.
rule call_peaks_bysample_atacseq:
    output:
        pq_vals_path="resources/atacseq/files/peak_calling/QC/{SRA_id}/{assembly_code}_{mapq_thr}_{min_length_atacseq}_{p_val_thr_atacseq}_pq_vals",
        pileups_path="resources/atacseq/files/peak_calling/QC/{SRA_id}/{assembly_code}_{mapq_thr}_{min_length_atacseq}_{p_val_thr_atacseq}_pileups",
        analized_reads_path="resources/atacseq/files/peak_calling/QC/{SRA_id}/{assembly_code}_{mapq_thr}_{min_length_atacseq}_{p_val_thr_atacseq}_analyzed_reads",
        peaks_path="resources/atacseq/files/peak_calling/peaks/{SRA_id}/{assembly_code}_{mapq_thr}_{min_length_atacseq}_{p_val_thr_atacseq}.narrowPeak"
    input:
        "resources/atacseq/files/bam/{SRA_id}/{assembly_code}_{mapq_thr}.name.sorted.bam"
    log:
        "logs/call_peaks_bysample_atacseq/{SRA_id}_{assembly_code}_{mapq_thr}_{min_length_atacseq}_{p_val_thr_atacseq}.log"
    conda:
        "../../envs/call_peaks.yml"
    shell:
        """
        Genrich -j -D \
        -t {input} \
        -l {wildcards.min_length_atacseq} \
        -p {wildcards.p_val_thr_atacseq} \
        -f {output.pq_vals_path} \
        -k {output.pileups_path} \
        -b {output.analized_reads_path} \
        -o {output.peaks_path} \
        -v 2>{log}
        """
