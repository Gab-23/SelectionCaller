#!/usr/bin/env python
"""
BURNER (04/12/2026, Gab: "remove dosage", input of pilot_pooled_background.py --syn_counts) - per-bin synonymous
mutation counts WITHOUT the copy-number dosage effect, by patient matching (logic of
_from_cluster/cna_mut_shared_regions_dosage.py, validated on toy data and run at 1 Mb on 04/12/2026).

Dosage: a patient with extra (fewer) copies of a bin carries more (fewer) mutations there. Removed by counting, in each
bin, only the patients in whom the bin is copy-neutral.
  Copy state of a patient in a bin = state of the segment covering the bin midpoint: altered if n_probes > --min_probes
    and |seg_mean| > --min_abs_seg_mean (the strict thresholds of the CNA layers), else neutral; no segment covering the
    midpoint = unknown (the patient does not count for that bin).
  Patients: TCGA cases with both CNA segments and COSMIC coding mutations (case = first 12 characters of SAMPLE_NAME;
    segment sample = GDC aliquot, mapped to the case through files/<File.ID>/*.seg.v2.txt and the GDC table).
  Synonymous mutation: at least one transcript row says synonymous_variant and no transcript row gives another coding
    class (missense, stop gained/lost, start lost, frameshift, splice acceptor/donor); one per (case, chromosome,
    position); GENOME_START is 1-based. NOT the pipeline's canonical re-annotation (mut_n_syn): syn_all is the same
    definition without dosage removal, the control for the definition change.
Inputs : --dataset (feature matrix: its binIDs), --segments (aggregated GDC segments: chr start end n_probes seg_mean
         aliquot), --gdc_table (resources/GDC/CNAs/<cohort>.tsv: File.ID, cases.submitter_id), --gdc_files_dir
         (resources/GDC/CNAs/files), --mutations (COSMIC filtered coding mutations, tsv with header), --bin_size
Output : --out (tsv) per bin of the dataset: binID, syn_all, syn_neutral, n_cases, n_neutral, n_known
Usage  : python make_copy_neutral_syn_counts.py --dataset data/feature_matrix/<dataset> \
             --segments resources/GDC/CNAs/aggregated/BRCA_female.bed --gdc_table resources/GDC/CNAs/BRCA_female.tsv \
             --gdc_files_dir resources/GDC/CNAs/files \
             --mutations resources/COSMIC/mutations/coding/f_breast_carcinoma.filtered.bed \
             --bin_size 1000000 --out analyses/v4/BRCA/1000000bp/copy_neutral_syn/syn_counts.tsv
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--dataset", required=True)
p.add_argument("--segments", required=True)
p.add_argument("--gdc_table", required=True)
p.add_argument("--gdc_files_dir", required=True)
p.add_argument("--mutations", required=True)
p.add_argument("--bin_size", type=int, required=True)
p.add_argument("--min_probes", type=float, default=50)
p.add_argument("--min_abs_seg_mean", type=float, default=0.2)
p.add_argument("--out", required=True)
a = p.parse_args()
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
CODING = {"synonymous_variant", "missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
          "splice_acceptor_variant", "splice_donor_variant"}

# ---- bins of the dataset; bin k covers [(k - 1) * size, k * size) ----
D = pd.read_csv(a.dataset, sep="\t", usecols=["binID"], dtype={"binID": str})
D["chr"] = D["binID"].str.split("_").str[0]
D["mid"] = (D["binID"].str.split("_").str[1].astype(int) - 0.5) * a.bin_size
print(f"{len(D)} bins ({a.dataset})")

# ---- GDC aliquot -> TCGA case (the aliquot is the first column of each downloaded seg file) ----
G = pd.read_csv(a.gdc_table, sep="\t", usecols=["File.ID", "cases.submitter_id"])
aliquot_to_case, n_no_file = {}, 0
for file_id, case in zip(G["File.ID"], G["cases.submitter_id"]):
    seg_files = glob.glob(f"{a.gdc_files_dir}/{file_id}/*.seg.v2.txt")
    if len(seg_files) != 1:
        n_no_file += 1
        continue
    first_row = pd.read_csv(seg_files[0], sep="\t", nrows=1)
    aliquot_to_case[first_row["GDC_Aliquot"].iloc[0]] = case
print(f"aliquot -> case for {len(aliquot_to_case)} files; {n_no_file} GDC rows without exactly one seg file (skipped)")

S = pd.read_csv(a.segments, sep="\t", header=None, names=["chr", "start", "end", "n_probes", "seg_mean", "aliquot"])
S["chr"] = S["chr"].astype(str).str.replace("chr", "", regex=False)
S["case"] = S["aliquot"].map(aliquot_to_case)
n_unmapped = int(S["case"].isna().sum())
S = S.dropna(subset=["case"])

# ---- coding mutations: synonymous flag per (case, position) over all its transcript rows ----
M = pd.read_csv(a.mutations, sep="\t", usecols=["SAMPLE_NAME", "MUTATION_DESCRIPTION", "CHROMOSOME", "GENOME_START"],
                dtype={"CHROMOSOME": str})
n_rows_raw = len(M)
terms = M["MUTATION_DESCRIPTION"].astype(str).str.split(",")
M["syn_term"] = terms.apply(lambda t: "synonymous_variant" in t)
M["other_coding_term"] = terms.apply(lambda t: bool((CODING - {"synonymous_variant"}).intersection(t)))
M = M[(M["syn_term"] | M["other_coding_term"]) & M["SAMPLE_NAME"].astype(str).str.startswith("TCGA-")].copy()
M["case"] = M["SAMPLE_NAME"].str[:12]
per_mut = M.groupby(["case", "CHROMOSOME", "GENOME_START"])[["syn_term", "other_coding_term"]].transform("any")
M = M[(per_mut["syn_term"] & ~per_mut["other_coding_term"]).to_numpy()]
M = M.drop_duplicates(["case", "CHROMOSOME", "GENOME_START"])

cases = sorted(set(S["case"]) & set(M["case"]))
if len(cases) < 50:
    sys.exit(f"ERROR: only {len(cases)} TCGA cases with both CNA segments and mutations - check the ID mapping")
n_mut_cases, n_seg_cases = M["case"].nunique(), S["case"].nunique()
S, M = S[S["case"].isin(cases)], M[M["case"].isin(cases)]
print(f"{len(cases)} matched cases (cases with mutations {n_mut_cases}, with segments {n_seg_cases}; segment rows "
      f"without a case: {n_unmapped}); {len(M)} synonymous mutations of matched cases (from {n_rows_raw} rows)")

# ---- copy state per case x bin (segment covering the bin midpoint) ----
state = np.full((len(cases), len(D)), -9, dtype=np.int8)        # -9 unknown, 0 neutral, 1 gain, -1 loss
case_idx = {c: j for j, c in enumerate(cases)}
S = S.sort_values(["case", "chr", "start"])
altered = (S["n_probes"] > a.min_probes) & (S["seg_mean"].abs() > a.min_abs_seg_mean)
S = S.assign(state=np.where(altered, np.sign(S["seg_mean"]), 0).astype(np.int8))
bins_by_chr = {c: (np.where(D["chr"] == c)[0], D.loc[D["chr"] == c, "mid"].to_numpy()) for c in D["chr"].unique()}
for (case, ch), seg in S.groupby(["case", "chr"], sort=False):
    if ch not in bins_by_chr:
        continue
    rows, mids = bins_by_chr[ch]
    starts, ends = seg["start"].to_numpy(), seg["end"].to_numpy()
    pos = np.searchsorted(starts, mids, side="right") - 1        # last segment starting at or before the midpoint
    inside = (pos >= 0) & (mids < ends[np.clip(pos, 0, None)])
    state[case_idx[case], rows[inside]] = seg["state"].to_numpy()[pos[inside]]
known, neutral = state != -9, state == 0
print(f"copy state known for {100 * known.mean():.1f}% of case x bin; neutral {100 * neutral[known].mean():.1f}% of known")

# ---- counts per bin ----
bin_index = pd.Series(np.arange(len(D)), index=D["binID"])
M["binID"] = (M["CHROMOSOME"].str.replace("chr", "", regex=False) + "_"
              + ((M["GENOME_START"] - 1) // a.bin_size + 1).astype(str))
M["row"] = M["binID"].map(bin_index)
n_outside = int(M["row"].isna().sum())
M = M.dropna(subset=["row"])
r, c = M["row"].astype(int).to_numpy(), M["case"].map(case_idx).to_numpy()
D["syn_all"] = np.bincount(r, minlength=len(D))
D["syn_neutral"] = np.bincount(r[neutral[c, r]], minlength=len(D))
D["n_cases"], D["n_neutral"], D["n_known"] = len(cases), neutral.sum(axis=0), known.sum(axis=0)
print(f"synonymous mutations outside the dataset bins: {n_outside}; counted: all {int(D['syn_all'].sum())}, "
      f"copy-neutral {int(D['syn_neutral'].sum())}; bins with < 20 copy-neutral cases: {int((D['n_neutral'] < 20).sum())}")
D[["binID", "syn_all", "syn_neutral", "n_cases", "n_neutral", "n_known"]].to_csv(a.out, sep="\t", index=False)
print(f"written {a.out}")
