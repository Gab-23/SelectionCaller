#!/usr/bin/env bash
# Lightweight unit tests for the backbone/annotation module's R scripts.
# They don't require the full Snakemake DAG: they call the scripts directly with
# fake (toy) inputs and check the output line by line.
#
# Usage:
#   bash .tests/unit/test_backbone_scripts.sh
#
# Requires: Rscript (with dplyr, magrittr, R.utils, GenomicRanges, rtracklayer), bedtools

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

FAIL=0
check() {
    local desc="$1"; local got="$2"; local expected="$3"
    if [ "$got" == "$expected" ]; then
        echo "  [OK] $desc"
    else
        echo "  [FAIL] $desc"
        echo "         expected: $expected"
        echo "         got:      $got"
        FAIL=1
    fi
}

echo "=== 1) get_backbone_file.R (binned mode) ==="
printf "chr1\t1000\nchr2\t800\n" > "$TMP/chrom.sizes"
Rscript workflow/scripts/get_backbone_file.R \
    --input_path_chrom_sizes="$TMP/chrom.sizes" \
    --input_path_mask=config/non_existing_file \
    --output_path_full="$TMP/backbone.bed" \
    --output_path_mask="$TMP/backbone.mask.bed" \
    --window_mode=binned --window_size=200 --step=0
check "5 bins on chr1 (1000/200)" "$(grep -c '^chr1' "$TMP/backbone.bed")" "5"
check "4 bins on chr2 (800/200)"  "$(grep -c '^chr2' "$TMP/backbone.bed")" "4"

echo "=== 2) get_actual_chromsizes_from_backbone.R (requires dplyr) ==="
Rscript workflow/scripts/get_actual_chromsizes_from_backbone.R \
    --input_path="$TMP/backbone.bed" --output_path="$TMP/actual.chrom.sizes"
check "chrom size rebuilt from backbone" "$(cat "$TMP/actual.chrom.sizes")" "$(printf 'chr1\t1000\nchr2\t800')"

echo "=== 3) get_TSSs.R (GFF3 1-based -> BED 0-based coordinate conversion) ==="
cat > "$TMP/toy.gff3" << 'GFF3'
##gff-version 3
chr1	HAVANA	transcript	100	500	.	+	.	ID=ENST001.1;gene_id=ENSG001.1;gene_name=GENEA;transcript_type=protein_coding;transcript_support_level=1;tag=basic
chr2	HAVANA	transcript	600	900	.	-	.	ID=ENST002.3;gene_id=ENSG002.3;gene_name=GENEB;transcript_type=protein_coding;transcript_support_level=2;tag=basic
GFF3
gzip -c "$TMP/toy.gff3" > "$TMP/toy.gff3.gz"
Rscript workflow/scripts/get_TSSs.R --input_path="$TMP/toy.gff3.gz" --output_path="$TMP/tss.bed"
check "TSS on + strand (BED 0-based: 99-100)" "$(grep ENST001 "$TMP/tss.bed" | cut -f1-3)" "$(printf 'chr1\t99\t100')"
check "TSS on - strand (BED 0-based: 899-900)" "$(grep ENST002 "$TMP/tss.bed" | cut -f1-3)" "$(printf 'chr2\t899\t900')"

echo "=== 4) get_telomeres_proxy.R (chromosomes must be derived from the input, not hard-coded chr1-22) ==="
printf "chr1\t1000\nchrX\t700\n" > "$TMP/chrom_with_X.sizes"
Rscript workflow/scripts/get_telomeres_proxy.R --input_path="$TMP/chrom_with_X.sizes" --output_path="$TMP/telomeres.bed"
check "chrX start-telomere is present" "$(grep -c '^chrX\s0\s1$' "$TMP/telomeres.bed" || true)" "1"
check "no ghost row for chromosomes not in input (e.g. chr2)" "$(grep -c '^chr2' "$TMP/telomeres.bed" || true)" "0"

echo "=== 5) split_gtf.R (GFF3 1-based -> BED 0-based coordinate conversion on all features) ==="
cat > "$TMP/toy_split.gff3" << 'GFF3'
##gff-version 3
chr1	HAVANA	gene	100	500	.	+	.	ID=ENSG001.1;gene_id=ENSG001.1;gene_type=protein_coding;gene_name=GENEA
GFF3
gzip -c "$TMP/toy_split.gff3" > "$TMP/toy_split.gff3.gz"
Rscript workflow/scripts/split_gtf.R \
    --input_path="$TMP/toy_split.gff3.gz" \
    --output_path_protein_coding_5_UTR="$TMP/o1" --output_path_protein_coding_3_UTR="$TMP/o2" \
    --output_path_protein_coding_gene="$TMP/gene.bed" --output_path_protein_coding_exon="$TMP/o3" \
    --output_path_protein_coding_transcript="$TMP/o4" --output_path_lncRNA_gene="$TMP/o5" \
    --output_path_lncRNA_exon="$TMP/o6" --output_path_miRNA_gene="$TMP/o7" --output_path_miRNA_exon="$TMP/o8" \
    --output_path_rRNA_gene="$TMP/o9" --output_path_rRNA_exon="$TMP/o10"
check "gene GFF3 100-500 -> BED 99-500 (401bp)" "$(cut -f1-3 "$TMP/gene.bed")" "$(printf 'chr1\t99\t500')"

echo "=== 6) process_num_overlaps.R / process_dist_to_genes.R (-1 -> NA conversion) ==="
printf "chr1\t0\t200\t1_1\t.\t.\t.\t-1\n" > "$TMP/dist.bed"
Rscript workflow/scripts/process_dist_to_genes.R \
    --input_dist_protein_coding="$TMP/dist.bed" --input_dist_lncRNA="$TMP/dist.bed" \
    --input_dist_miRNA="$TMP/dist.bed" --input_dist_rRNA="$TMP/dist.bed" \
    --output_dist_protein_coding="$TMP/out_pc" --output_dist_lncRNA="$TMP/out_l" \
    --output_dist_miRNA="$TMP/out_m" --output_dist_rRNA="$TMP/out_r"
check "-1 converted to NA" "$(tail -1 "$TMP/out_pc" | cut -f2)" "NA"

# NOTE (2026-12-14): custom backbone (window_mode custom) and mapping of bin-level values onto its regions
echo "=== 7) get_backbone_file.R (custom mode: clusterIDs in, binIDs assigned, lookup table) ==="
printf "chr1\t1000\nchr2\t800\n" > "$TMP/chrom.sizes"
# clusterIDs as in the METEOR files; two rows share coordinates (same CpG cluster, two transcripts); one on chrY
printf "chr1\t195\t205\tENST2_chr1-185-215\nchr1\t10\t11\tENST1_chr1-0-21\nchr1\t10\t11\tENST9_chr1-0-21\nchr2\t5\t9\tNV_chr2-0-19\nchrY\t5\t9\tNV_chrY-0-19\n" > "$TMP/custom.bed"
Rscript workflow/scripts/get_backbone_file.R \
    --input_path_chrom_sizes="$TMP/chrom.sizes" --input_path_mask=config/non_existing_file \
    --output_path_full="$TMP/custom_full.bed" --output_path_mask="$TMP/custom_mask.bed" --output_path_lookup="$TMP/lookup.tsv" \
    --window_mode=custom --window_size=0 --step=0 --input_path_custom_backbone="$TMP/custom.bed" 2> "$TMP/custom.log"
check "binIDs assigned per chromosome in order of start, end, clusterID; chrY removed" \
    "$(cat "$TMP/custom_full.bed")" "$(printf 'chr1\t10\t11\t1_1\nchr1\t10\t11\t1_2\nchr1\t195\t205\t1_3\nchr2\t5\t9\t2_1')"
check "lookup table: header and one row per given region (chrY included)" "$(head -1 "$TMP/lookup.tsv"; tail -n +2 "$TMP/lookup.tsv" | wc -l)" "$(printf 'binID\tclusterID\tchr\tstart\tend\n5')"
check "lookup links binIDs to the clusterIDs as given" "$(awk -F'\t' 'NR>1{printf "%s=%s ", $1, $2}' "$TMP/lookup.tsv")" "1_1=ENST1_chr1-0-21 1_2=ENST9_chr1-0-21 1_3=ENST2_chr1-185-215 2_1=NV_chr2-0-19 Y_1=NV_chrY-0-19 "
check "mask identical to full" "$(cmp -s "$TMP/custom_full.bed" "$TMP/custom_mask.bed" && echo same)" "same"
check "chrY removal, shared coordinates and overlap counted in the log" \
    "$(grep -c 'chrY=1\|1 rows repeat the coordinates\|1 overlap a previous region' "$TMP/custom.log")" "3"

# NOTE (2026-12-15): chromosome order must follow the chromosome sizes file (bedtools -sorted in filter_backbone), not alphabetical
printf "chr2\t800\nchr10\t500\nchr1\t1000\n" > "$TMP/chrom_unsorted.sizes"
printf "chr1\t5\t6\tA\nchr10\t5\t6\tB\nchr2\t5\t6\tC\n" > "$TMP/custom_order.bed"
Rscript workflow/scripts/get_backbone_file.R \
    --input_path_chrom_sizes="$TMP/chrom_unsorted.sizes" --input_path_mask=config/non_existing_file \
    --output_path_full="$TMP/order_full.bed" --output_path_mask="$TMP/order_mask.bed" --output_path_lookup="$TMP/order_lookup.tsv" \
    --window_mode=custom --window_size=0 --step=0 --input_path_custom_backbone="$TMP/custom_order.bed" 2> /dev/null
check "chromosomes in the order of the chromosome sizes file" "$(cut -f1 "$TMP/order_full.bed" | tr '\n' ' ')" "chr2 chr10 chr1 "
if command -v bedtools > /dev/null; then
    printf "chr2\t0\t1\n" > "$TMP/order_blacklist.bed"
    check "accepted by bedtools coverage -sorted with that genome file" \
        "$(bedtools coverage -a "$TMP/order_full.bed" -b "$TMP/order_blacklist.bed" -g "$TMP/chrom_unsorted.sizes" -sorted > /dev/null 2>&1 && echo ok)" "ok"
fi

custom_must_fail() {
    local desc="$1"; local bed="$2"
    printf "$bed" > "$TMP/bad.bed"
    if Rscript workflow/scripts/get_backbone_file.R --input_path_chrom_sizes="$TMP/chrom.sizes" \
        --input_path_mask=config/non_existing_file --output_path_full="$TMP/bad_full.bed" --output_path_mask="$TMP/bad_mask.bed" \
        --output_path_lookup="$TMP/bad_lookup.tsv" \
        --window_mode=custom --window_size=0 --step=0 --input_path_custom_backbone="$TMP/bad.bed" 2> /dev/null; then
        check "$desc" "no error" "error"
    else
        check "$desc" "error" "error"
    fi
}
custom_must_fail "duplicated clusterID refused" "chr1\t10\t11\tA\nchr1\t20\t21\tA\n"
custom_must_fail "header line refused" "chr\tstart\tend\tclusterID\nchr1\t10\t11\tA\n"
custom_must_fail "region beyond chromosome end refused" "chr1\t990\t1010\tA\n"
custom_must_fail "end <= start refused" "chr1\t10\t10\tA\n"
custom_must_fail "chromosome without chr prefix refused" "1\t10\t11\tA\n"
custom_must_fail "5 columns refused" "chr1\t10\t11\tA\t0.5\n"

echo "=== 8) map_bins_to_custom_regions.R (bp-weighted mean of overlapping bins) ==="
# bins of 100 bp on chr1 (0-100, 100-200, 200-300), bin 1_3 has NA in the second column
printf "chr1\t0\t100\t1_1\nchr1\t100\t200\t1_2\nchr1\t200\t300\t1_3\nchr2\t0\t100\t2_1\n" > "$TMP/bins.bed"
printf "binID\tval\tval2\n1_1\t1\t10\n1_2\t2\t20\n1_3\t4\tNA\nNA\tNA\tNA\n" > "$TMP/bin_values.tsv"
# regions: inside 1_1; 3 bp in 1_1 + 7 bp in 1_2; 5 bp in 1_2 + 5 bp in 1_3; on chr2 (bin 2_1 has no value)
printf "chr1\t10\t11\t1_1\nchr1\t97\t107\t1_2\nchr1\t195\t205\t1_3\nchr2\t5\t9\t2_1\n" > "$TMP/regions.bed"
Rscript workflow/scripts/map_bins_to_custom_regions.R --input_path_bin_values="$TMP/bin_values.tsv" \
    --input_path_bin_backbone="$TMP/bins.bed" --input_path_custom_backbone="$TMP/regions.bed" \
    --output_path="$TMP/mapped.tsv" 2> "$TMP/mapped.log"
check "header kept" "$(head -1 "$TMP/mapped.tsv")" "$(printf 'binID\tval\tval2')"
check "region inside one bin takes its value" "$(awk -F'\t' '$1=="1_1"{print $2, $3}' "$TMP/mapped.tsv")" "1 10"
check "region over two bins: (3*1+7*2)/10 = 1.7, (3*10+7*20)/10 = 17" "$(awk -F'\t' '$1=="1_2"{print $2, $3}' "$TMP/mapped.tsv")" "1.7 17"
check "NA bin left out of that column only: (5*2+5*4)/10 = 3, val2 = 20" "$(awk -F'\t' '$1=="1_3"{print $2, $3}' "$TMP/mapped.tsv")" "3 20"
check "region without a bin carrying values -> NA" "$(awk -F'\t' '$1=="2_1"{print $2, $3}' "$TMP/mapped.tsv")" "NA NA"
check "one output row per region, same order" "$(cut -f1 "$TMP/mapped.tsv" | tail -n +2 | tr '\n' ' ')" "1_1 1_2 1_3 2_1 "

# NOTE (2026-12-15): opt-in target of a custom backbone, keyed by clusterID (METEOR file used as it is)
echo "=== 9) process_custom_target.R ==="
# lookup from section 7; filtered backbone: chrY already removed, 1_3 removed too (e.g. blacklist)
printf "chr1\t10\t11\t1_1\nchr1\t10\t11\t1_2\nchr2\t5\t9\t2_1\n" > "$TMP/kept.bed"
printf "clusterID\tchr\tstart\tend\tn_CpGs\tN\tT\tdelta\nENST1_chr1-0-21\tchr1\t10\t11\t1\t0.1\t0.6\t0.5\nENST9_chr1-0-21\tchr1\t10\t11\t1\t0.1\t0.35\t0.25\nENST2_chr1-185-215\tchr1\t195\t205\t3\t0.2\t0.1\t-0.1\nNV_chrY-0-19\tchrY\t5\t9\t1\t0.1\t0.4\t0.3\n" > "$TMP/target.tsv"
Rscript workflow/scripts/process_custom_target.R --input_path_target="$TMP/target.tsv" --input_path_lookup="$TMP/lookup.tsv" \
    --input_path_custom_backbone="$TMP/kept.bed" --target_columns=delta --output_path="$TMP/target_out.tsv" 2> "$TMP/target.log"
check "only binID + delta, clusterIDs translated, filtered-out regions dropped" "$(tr '\t\n' ': ' < "$TMP/target_out.tsv")" "binID:delta 1_1:0.5 1_2:0.25 "
check "dropped rows and regions without target counted" "$(grep -c '2 dropped\|1 of 3 backbone regions have no target' "$TMP/target.log")" "2"
target_must_fail() {
    local desc="$1"; local tsv="$2"
    printf "$tsv" > "$TMP/bad_target.tsv"
    if Rscript workflow/scripts/process_custom_target.R --input_path_target="$TMP/bad_target.tsv" --input_path_lookup="$TMP/lookup.tsv" \
        --input_path_custom_backbone="$TMP/kept.bed" --target_columns=delta --output_path="$TMP/bad_target_out.tsv" 2> /dev/null; then
        check "$desc" "no error" "error"
    else
        check "$desc" "error" "error"
    fi
}
target_must_fail "clusterID not in the backbone refused" "clusterID\tdelta\nENST1_chr1-0-21\t0.5\nOTHER\t0.2\n"
target_must_fail "duplicated clusterID refused" "clusterID\tdelta\nENST1_chr1-0-21\t0.5\nENST1_chr1-0-21\t0.2\n"
target_must_fail "missing clusterID column refused" "binID\tdelta\n1_1\t0.5\n"
target_must_fail "missing target column refused" "clusterID\tbeta\nENST1_chr1-0-21\t0.5\n"
target_must_fail "non-numeric target refused" "clusterID\tdelta\nENST1_chr1-0-21\tabc\n"
target_must_fail "coordinates different from the backbone refused" "clusterID\tchr\tstart\tend\tdelta\nENST1_chr1-0-21\tchr1\t12\t13\t0.5\n"

echo
if [ "$FAIL" -eq 0 ]; then
    echo "ALL TESTS PASSED"
    exit 0
else
    echo "SOME TESTS FAILED"
    exit 1
fi
