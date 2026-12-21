# Burner (18/12/2026): do (1) over-predicted functional genes and (2) genes with NT nonvariable regions carry signal
# about essential (DepMap PRAD) and / or housekeeping (Eisenberg 2013) genes? The two analyses are kept separate.
# Gab's choices (18/12/2026):
#   (1) metric = per-gene fraction of functional regions with |prediction| > |observation| (functional model), genes
#       with >= MIN_REGIONS functional regions (from overpredicted_vs_nonvariable_NT_genes.tsv);
#   (2) metric = NT regions per kb of gene body, ALL protein-coding genes of GENCODE v45 (gene-body overlap);
#   per metric and gene set: raw comparison (set vs other genes; difference in means; Mann-Whitney, two-sided) and
#   gene-length-matched comparison (difference in means within deciles of gene-body length, averaged with weights =
#   set genes per decile; p from N_PERMUTATIONS shuffles of the set label within the length deciles, two-sided);
#   plus % essential / % housekeeping per decile of the metric (NT: genes with 0 NT regions are one group, the others
#   split in deciles).
# Outputs: analyses/PRAD_METEOR/essential_housekeeping_overpred_and_NT.tsv, ..._groups.tsv, ....pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < essential_housekeeping_overpred_and_NT_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
import gzip
import re
import numpy as np
import pandas as pd
import scipy.stats as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "analyses/PRAD_METEOR"
# NOTE (18/12/2026): NT file switched to regions_nonvariable_NT_paired.bed (Gab); outputs carry SUFFIX so the
# results with regions_nonvariable_NT.bed (no suffix) are kept.
NT_BED = "/hpcnfs/scratch/MS/METEOR/cpg_lists/regions_nonvariable_NT_paired.bed"
SUFFIX = "_paired"
GTF = "resources/reference_data/gencode/gencode.v45.annotation.gtf.gz"
MIN_REGIONS = 10
N_GROUPS = 10
N_PERMUTATIONS = 10000
rng = np.random.default_rng(1)
COLORS = {"essential": "#c0392b", "housekeeping": "#8e44ad"}

essential = set(pd.read_csv("resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed", sep="\t", header=None)[3])
housekeeping = set(pd.read_csv("resources/housekeeping/HK_genes_Eisenberg2013.txt", sep="\t", header=None)[0].str.strip())
GENE_SETS = {"essential": essential, "housekeeping": housekeeping}
print(f"essential genes: {len(essential):,}; housekeeping genes: {len(housekeeping):,}")

# ---- (1) over-predicted functional genes
overpred = pd.read_csv(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_genes.tsv", sep="\t")
n_before = len(overpred)
overpred = overpred[overpred["n_regions"] >= MIN_REGIONS].copy()
print(f"(1) genes with >= {MIN_REGIONS} functional regions: {len(overpred):,} of {n_before:,}")

# ---- (2) NT regions per kb, all protein-coding genes
gene_bodies = []
with gzip.open(GTF, "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 9)
        if fields[2] == "gene" and 'gene_type "protein_coding"' in fields[8]:
            gene_bodies.append((fields[0], int(fields[3]) - 1, int(fields[4]), re.search(r'gene_name "([^"]+)"', fields[8]).group(1)))
bodies = pd.DataFrame(gene_bodies, columns=["chrom", "start", "end", "gene_name"])
nt = pd.read_csv(NT_BED, sep="\t", header=None, names=["chrom", "start", "end", "name", "n_cpgs"])
nt_per_body = np.zeros(len(bodies), dtype=int)
for chrom, nt_chrom in nt.groupby("chrom"):
    body_index = np.where(bodies["chrom"].to_numpy() == chrom)[0]
    if len(body_index) == 0:
        continue
    overlap = ((nt_chrom["start"].to_numpy()[:, None] < bodies["end"].to_numpy()[body_index][None, :]) &
               (nt_chrom["end"].to_numpy()[:, None] > bodies["start"].to_numpy()[body_index][None, :]))
    nt_per_body[body_index] += overlap.sum(axis=0)
bodies["n_NT"] = nt_per_body
bodies["length"] = bodies["end"] - bodies["start"]
nt_genes = bodies.groupby("gene_name").agg(n_NT=("n_NT", "sum"), body_length=("length", "sum")).reset_index()
nt_genes["NT_per_kb"] = nt_genes["n_NT"] / (nt_genes["body_length"] / 1000)
print(f"(2) protein-coding genes: {len(nt_genes):,}; with >= 1 NT region: {(nt_genes['n_NT'] > 0).sum():,}")

ANALYSES = {"over-predicted fraction (functional genes, >= 10 regions)": (overpred, "fraction_overpredicted"),
            "NT regions per kb (all protein-coding genes)": (nt_genes, "NT_per_kb")}

def matched_difference(values, in_set, length_bins):
    """Mean of (set - others) within each length bin, weighted by the set genes in the bin."""
    total, weight = 0.0, 0
    for b in np.unique(length_bins):
        here = length_bins == b
        n_set = (in_set & here).sum()
        if n_set == 0 or (~in_set & here).sum() == 0:
            continue
        total += n_set * (values[in_set & here].mean() - values[~in_set & here].mean())
        weight += n_set
    return total / weight

rows, group_rows = [], []
for analysis, (table, column) in ANALYSES.items():
    values = table[column].to_numpy()
    length_bins = pd.qcut(table["body_length"], N_GROUPS, labels=False, duplicates="drop").to_numpy()
    bin_members = [np.where(length_bins == b)[0] for b in np.unique(length_bins)]
    for set_name, members in GENE_SETS.items():
        in_set = table["gene_name"].isin(members).to_numpy()
        raw = values[in_set].mean() - values[~in_set].mean()
        mw = st.mannwhitneyu(values[in_set], values[~in_set], alternative="two-sided")
        matched = matched_difference(values, in_set, length_bins)
        permuted = np.empty(N_PERMUTATIONS)
        for i in range(N_PERMUTATIONS):   # shuffle the set label within each length decile
            shuffled = in_set.copy()
            for idx in bin_members:
                shuffled[idx] = rng.permutation(in_set[idx])
            permuted[i] = matched_difference(values, shuffled, length_bins)
        p_matched = (1 + (np.abs(permuted) >= abs(matched) - 1e-12).sum()) / (1 + N_PERMUTATIONS)
        rows.append({"analysis": analysis, "gene_set": set_name, "n_genes": len(table), "n_in_set": int(in_set.sum()),
                     "mean_in_set": values[in_set].mean(), "mean_others": values[~in_set].mean(),
                     "median_in_set": np.median(values[in_set]), "median_others": np.median(values[~in_set]),
                     "difference_raw": raw, "p_mann_whitney_two_sided": mw.pvalue,
                     "difference_length_matched": matched, "p_length_matched_permutation": p_matched,
                     "median_length_in_set": table.loc[in_set, "body_length"].median(),
                     "median_length_others": table.loc[~in_set, "body_length"].median()})
    # % essential / housekeeping per group of the metric
    if column == "NT_per_kb":
        group = pd.Series("0 NT", index=table.index, dtype=object)
        positive = table[column] > 0
        group[positive] = (pd.qcut(table.loc[positive, column].rank(method="first"), N_GROUPS, labels=False) + 1).astype(str)
    else:
        group = (pd.qcut(table[column].rank(method="first"), N_GROUPS, labels=False) + 1).astype(str)
    for g in (["0 NT"] if column == "NT_per_kb" else []) + [str(i) for i in range(1, N_GROUPS + 1)]:
        sub = table[group == g]
        group_rows.append({"analysis": analysis, "group": g, "n_genes": len(sub), "metric_min": sub[column].min(),
                           "metric_max": sub[column].max(), "median_body_length": sub["body_length"].median(),
                           **{f"percent_{s}": 100 * sub["gene_name"].isin(m).mean() for s, m in GENE_SETS.items()},
                           **{f"n_{s}": int(sub["gene_name"].isin(m).sum()) for s, m in GENE_SETS.items()}})

results = pd.DataFrame(rows)
groups = pd.DataFrame(group_rows)
results.to_csv(f"{OUT_DIR}/essential_housekeeping_overpred_and_NT{SUFFIX}.tsv", sep="\t", index=False)
groups.to_csv(f"{OUT_DIR}/essential_housekeeping_overpred_and_NT{SUFFIX}_groups.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(results.to_string(index=False, float_format=lambda x: "%.4g" % x))
print(groups.to_string(index=False, float_format=lambda x: "%.4g" % x))

# ---- figure: only the NT panel (Gab, 18/12/2026: A, C, D removed)
# NOTE (18/12/2026): figure reduced to the % essential / housekeeping per group of NT regions per kb.
fig, ax = plt.subplots(figsize=(9, 5.5))
sub = groups[groups["analysis"] == "NT regions per kb (all protein-coding genes)"]
x = np.arange(len(sub))
for set_name in GENE_SETS:
    overall = 100 * nt_genes["gene_name"].isin(GENE_SETS[set_name]).mean()
    # NOTE (18/12/2026): Wilson confidence intervals added and then removed again (Gab)
    ax.plot(x, sub[f"percent_{set_name}"], "o-", color=COLORS[set_name], label=f"{set_name} (all genes: {overall:.1f}%)")
    ax.axhline(overall, color=COLORS[set_name], linestyle=":", linewidth=1)
labels = [f"{g}: {lo:.3f}-{hi:.3f}" if g != "0 NT" else f"0 NT\n({n:,} genes)" for g, lo, hi, n in
          zip(sub["group"], sub["metric_min"], sub["metric_max"], sub["n_genes"])]
ax.set_xticks(x, labels, fontsize=8, rotation=40, ha="right")
ax.set_xlabel("NT nonvariable regions per kb of gene body (genes with >= 1 NT region in deciles: range)")
ax.set_ylabel("% of genes in the group")
ax.set_ylim(bottom=0)
ax.legend(frameon=False, loc="center right")
ax.set_title(f"Essential and housekeeping genes by density of NT nonvariable regions ({NT_BED.split('/')[-1]})\n"
             f"(20,020 protein-coding genes, GENCODE v45; dotted = % among all genes)", loc="left", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/essential_housekeeping_overpred_and_NT{SUFFIX}.{ext}", dpi=110, bbox_inches="tight")
print("done")
