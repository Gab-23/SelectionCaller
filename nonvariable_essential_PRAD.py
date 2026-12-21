# Burner (17/12/2026): are DepMap PRAD essential genes enriched among genes with an EXCESS (or a deficit) of
# NONVARIABLE CpG clusters? Same scheme as the functional-excess analysis (functional_excess_enrichment_PRAD.py and
# functional_excess_enrichment_matched_PRAD.py), with "fraction of regions outside the nonfunctional interval"
# replaced by "fraction of regions that are nonvariable".
#  - Gene assignment (Gab, 17/12): regions of ALL three METEOR sets (functional_ge2, nonfunctional, nonvariable) are
#    assigned to GENCODE v45 protein-coding genes by overlap with the gene body; METEOR's ENST labels are ignored, so
#    every set follows the same rule. A region overlapping several genes counts in each of them.
#  - Per gene: k = nonvariable regions, n = regions of the 3 sets in the gene (Gab, 17/12); baseline = sum k / sum n
#    over all genes. One-sided binomial tests (more nonvariable than baseline; fewer), BH per side, hit = q < Q_HIT.
#  - Enrichment of the essential genes among the hits: hypergeometric (background = all tested genes) and the null
#    MATCHED on regions per gene (hit labels shuffled within N_BINS quantile bins of n). For a single gene set the
#    matched permutation null is exactly a sum of independent hypergeometrics (one per bin), so it is computed
#    exactly by convolution instead of by sampling permutations (same null, no 1/(1+N) floor on p).
# Caveat (as for functional): regions of a gene are not independent (neighbouring CpGs), so per-gene q are optimistic.
# Inputs : resources/METEOR/<set>/delta_N_vs_T.tsv, GENCODE v45 GTF, resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed
# Outputs: analyses/PRAD_METEOR/nonvariable_essential_gene_tests.tsv, nonvariable_essential_enrichment.tsv,
#          nonvariable_essential.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < nonvariable_essential_PRAD.py
import gzip
import re
import numpy as np
import pandas as pd
import scipy.stats as st
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "analyses/PRAD_METEOR"
SETS = ["functional_ge2", "nonfunctional", "nonvariable"]
ESSENTIAL_BED = "resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed"
Q_HIT = 0.05      # same as the functional analysis
N_BINS = 20       # same as the functional matched analysis
SIDES = {"more_nonvariable": "more nonvariable regions than baseline", "fewer_nonvariable": "fewer nonvariable regions than baseline"}
COLORS = {"essential": "#c0392b", "other": "#7f8c8d", "hyper": "#7f8c8d", "matched": "#257de0"}

# ---- regions of the three sets
regions = []
for region_set in SETS:
    table = pd.read_csv(f"resources/METEOR/{region_set}/delta_N_vs_T.tsv", sep="\t", usecols=["clusterID", "chr", "start", "end"])
    table["set"] = region_set
    regions.append(table)
    print(f"{region_set}: {len(table):,} regions")
regions = pd.concat(regions, ignore_index=True)
if regions["clusterID"].duplicated().any():
    raise ValueError("clusterIDs are not unique across the three sets")
if (regions["end"] <= regions["start"]).any():
    raise ValueError("some regions have end <= start: coordinates are not half-open as assumed")
regions["is_nonvariable"] = regions["set"] == "nonvariable"

# ---- protein-coding gene bodies (GTF is 1-based closed -> 0-based half-open)
genes_rows = []
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 9)
        if fields[2] != "gene" or 'gene_type "protein_coding"' not in fields[8]:
            continue
        name = re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
        genes_rows.append((fields[0], int(fields[3]) - 1, int(fields[4]), name))
gene_bodies = pd.DataFrame(genes_rows, columns=["chr", "start", "end", "gene_name"])
print(f"protein-coding genes in GENCODE v45: {len(gene_bodies):,} ({gene_bodies['gene_name'].nunique():,} names)")

# ---- overlap regions x gene bodies, per chromosome (regions sorted by start; regions are short, so a gene's
#      candidates are the regions starting in [gene start - longest region, gene end))
pairs_region, pairs_gene = [], []
for chrom, chrom_regions in regions.groupby("chr"):
    chrom_regions = chrom_regions.sort_values("start")
    starts = chrom_regions["start"].to_numpy()
    ends = chrom_regions["end"].to_numpy()
    index = chrom_regions.index.to_numpy()
    longest = (ends - starts).max()
    for gene in gene_bodies[gene_bodies["chr"] == chrom].itertuples():
        lo = np.searchsorted(starts, gene.start - longest, side="left")
        hi = np.searchsorted(starts, gene.end, side="left")
        hit = ends[lo:hi] > gene.start
        pairs_region.append(index[lo:hi][hit])
        pairs_gene.extend([gene.gene_name] * int(hit.sum()))
pairs = pd.DataFrame({"region": np.concatenate(pairs_region), "gene_name": pairs_gene}).drop_duplicates()
pairs["is_nonvariable"] = regions.loc[pairs["region"], "is_nonvariable"].to_numpy()
pairs["set"] = regions.loc[pairs["region"], "set"].to_numpy()
in_gene = regions.index.isin(pairs["region"])
print(f"regions in >= 1 protein-coding gene body: {in_gene.sum():,} of {len(regions):,} "
      f"(per set: {regions[in_gene].groupby('set').size().to_dict()}); regions in > 1 gene: "
      f"{(pairs.groupby('region').size() > 1).sum():,} (counted in each)")

# ---- per-gene binomial tests
genes = pairs.groupby("gene_name").agg(n_regions=("region", "size"), n_nonvariable=("is_nonvariable", "sum")).reset_index()
for region_set in SETS:
    genes[f"n_{region_set}"] = genes["gene_name"].map(pairs[pairs["set"] == region_set].groupby("gene_name").size()).fillna(0).astype(int)
baseline = genes["n_nonvariable"].sum() / genes["n_regions"].sum()
genes["fraction_nonvariable"] = genes["n_nonvariable"] / genes["n_regions"]
genes["p_more_nonvariable"] = st.binom.sf(genes["n_nonvariable"] - 1, genes["n_regions"], baseline)
genes["p_fewer_nonvariable"] = st.binom.cdf(genes["n_nonvariable"], genes["n_regions"], baseline)
for side in SIDES:
    genes[f"q_{side}"] = multipletests(genes[f"p_{side}"], method="fdr_bh")[1]
    genes[f"hit_{side}"] = genes[f"q_{side}"] < Q_HIT

essential = set(pd.read_csv(ESSENTIAL_BED, sep="\t", header=None)[3])
genes["is_essential"] = genes["gene_name"].isin(essential)
print(f"baseline nonvariable fraction: {baseline:.4f}; genes tested: {len(genes):,}; essential genes: {len(essential)} in the BED, "
      f"{genes['is_essential'].sum()} tested (the others have no region in their body or are not protein-coding v45 names)")
genes = genes.sort_values("q_more_nonvariable")
genes.to_csv(f"{OUT_DIR}/nonvariable_essential_gene_tests.tsv", sep="\t", index=False)

# ---- enrichment of the essential genes among the hits
genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
print("bins of regions per gene:\n" + genes.groupby("regions_bin")["n_regions"].agg(["min", "max", "size"]).to_string())

def matched_null(hit_column):
    """Exact distribution of the essential-hit overlap when hit labels are shuffled within each bin."""
    distribution = np.array([1.0])
    for _, members in genes.groupby("regions_bin"):
        m, e, h = len(members), int(members["is_essential"].sum()), int(members[hit_column].sum())
        support = np.arange(0, min(e, h) + 1)
        distribution = np.convolve(distribution, st.hypergeom.pmf(support, m, e, h))
    return distribution

results, nulls = [], {}
n_genes, n_essential = len(genes), int(genes["is_essential"].sum())
for side in SIDES:
    hit_column = f"hit_{side}"
    n_hits = int(genes[hit_column].sum())
    overlap = int((genes[hit_column] & genes["is_essential"]).sum())
    expected_hyper = n_hits * n_essential / n_genes
    null = matched_null(hit_column)
    expected_matched = (np.arange(len(null)) * null).sum()
    nulls[side] = (null, n_hits)
    results.append({"side": side, "n_genes_tested": n_genes, "n_essential_tested": n_essential, "n_hits": n_hits,
                    "overlap": overlap,
                    "expected_hypergeometric": expected_hyper, "fold_hypergeometric": overlap / expected_hyper,
                    "p_hypergeometric": st.hypergeom.sf(overlap - 1, n_genes, n_essential, n_hits),
                    "expected_matched": expected_matched, "fold_matched": overlap / expected_matched,
                    "p_matched": null[overlap:].sum()})
enrichment = pd.DataFrame(results)
enrichment.to_csv(f"{OUT_DIR}/nonvariable_essential_enrichment.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(enrichment.to_string(float_format=lambda x: "%.3g" % x))
summary = genes.groupby("is_essential").agg(genes=("gene_name", "size"), median_regions=("n_regions", "median"),
                                             median_fraction_nonvariable=("fraction_nonvariable", "median"),
                                             mean_fraction_nonvariable=("fraction_nonvariable", "mean"))
print(summary.to_string())

# ---- figure: (A) per-gene nonvariable fraction, essential vs other; (B, C) observed overlap vs the two nulls per side
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
ax = axes[0]
bins = np.linspace(0, 1, 41)
for label, mask in [("essential", genes["is_essential"]), ("other", ~genes["is_essential"])]:
    ax.hist(genes.loc[mask, "fraction_nonvariable"], bins=bins, density=True, histtype="step", linewidth=1.8,
            color=COLORS[label], label=f"{label} (n = {mask.sum():,}; median {genes.loc[mask, 'fraction_nonvariable'].median():.2f})")
ax.axvline(baseline, color="#333333", linestyle="--", linewidth=1, label=f"baseline {baseline:.3f}")
ax.set_xlabel("fraction of the gene's regions that are nonvariable")
ax.set_ylabel("density of genes")
ax.set_title("(A) per-gene nonvariable fraction", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=8)
for ax, (side, label) in zip(axes[1:], SIDES.items()):
    row = enrichment.set_index("side").loc[side]
    null, n_hits = nulls[side]
    support = np.arange(len(null))
    hyper = st.hypergeom.pmf(support, n_genes, n_essential, n_hits)
    ax.plot(support, hyper, color=COLORS["hyper"], linewidth=1.5, label=f"hypergeometric null (exp. {row['expected_hypergeometric']:.1f})")
    ax.plot(support, null, color=COLORS["matched"], linewidth=1.5, label=f"matched null (exp. {row['expected_matched']:.1f})")
    ax.axvline(row["overlap"], color=COLORS["essential"], linewidth=2, label=f"observed {int(row['overlap'])}")
    visible = np.where((hyper > 1e-6) | (null > 1e-6))[0]
    ax.set_xlim(min(visible.min(), row["overlap"]) - 3, max(visible.max(), row["overlap"]) + 3)
    ax.set_xlabel("essential genes among the hits")
    ax.set_ylabel("probability")
    ax.set_title(f"({'B' if side == 'more_nonvariable' else 'C'}) hits: {label}\n"
                 f"{n_hits:,} hit genes; fold {row['fold_hypergeometric']:.2f} (p {row['p_hypergeometric']:.1e}) / "
                 f"matched {row['fold_matched']:.2f} (p {row['p_matched']:.1e})", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=8)
for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle(f"DepMap PRAD essential genes vs nonvariable CpG clusters (regions of the 3 sets assigned to protein-coding gene bodies; "
             f"per-gene binomial vs baseline, hit = q < {Q_HIT}; matched null within {genes['regions_bin'].nunique()} bins of regions per gene)",
             fontsize=10)
fig.tight_layout()
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/nonvariable_essential.{ext}", dpi=120)
print(f"written {OUT_DIR}/nonvariable_essential_gene_tests.tsv, nonvariable_essential_enrichment.tsv, nonvariable_essential.pdf/.png")
