# Burner (17/12/2026): which genes carry the excess of functional residuals over nonfunctional ones, and gene-set
# enrichment of those genes.
#  - interval = mean +- 1 SD of the NONFUNCTIONAL LinearRegression residuals (residual = predicted - observed delta)
#  - per gene (functional regions, clusterID -> ENST -> GENCODE v45 gene): binomial test (one-sided, greater) of
#    its fraction of regions outside the interval against the fraction of NONFUNCTIONAL regions outside it;
#    three versions: any side, "below" (residual > upper: observed delta below predicted), "above" (residual < lower)
#  - BH per version; hit genes = q < 0.05
#  - enrichment: hypergeometric test (one-sided) of the hit genes in each gene set; background = all genes with
#    functional regions; gene sets with 10-500 background genes; BH within each collection
# Caveat: regions of the same gene are not independent (neighbouring CpGs), so the per-gene binomial p-values
# are too small; the hit lists are a ranking device, not calibrated calls.
# Inputs : significance_calls.tsv (both runs), functional feature matrix, GENCODE v45 GTF, IntOGen compendium,
#          resources/MSigDB/*.gmt (MSigDB 2024.1)
# Outputs: analyses/PRAD_METEOR/functional_excess_gene_tests.tsv, functional_excess_enrichment.tsv,
#          functional_excess_overview.pdf/.png, functional_excess_enrichment.pdf
# Run on the cluster from the project folder with the pilot env:  python - < functional_excess_enrichment_PRAD.py
import gzip
import re
import numpy as np
import pandas as pd
import scipy.stats as st
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
Q_HIT = 0.05
MIN_SET, MAX_SET = 10, 500
GMT_FILES = {
    "Hallmark": "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt",
    "KEGG": "resources/MSigDB/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
    "Reactome": "resources/MSigDB/c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "GO_BP": "resources/MSigDB/c5.go.bp.v2024.1.Hs.symbols.gmt",
}
SIDES = ["any", "below", "above"]
SIDE_LABELS = {"any": "outside (either side)", "below": "observed delta below predicted",
               "above": "observed delta above predicted"}
COLORS = {"functional": "#257de0", "nonfunctional": "#f47230", "below": "#257de0", "above": "#f47230", "any": "#555555"}

# ---- interval and baseline fractions from the nonfunctional residuals
nonfunctional = pd.read_csv(CALLS.format(DATASET_ID, "nonfunctional"), sep="\t", index_col=0)["residual"]
lower = nonfunctional.mean() - nonfunctional.std()
upper = nonfunctional.mean() + nonfunctional.std()
baseline = {"below": (nonfunctional > upper).mean(), "above": (nonfunctional < lower).mean()}
baseline["any"] = baseline["below"] + baseline["above"]
print(f"interval [{lower:.4f}, {upper:.4f}]; nonfunctional baseline fractions: " +
      ", ".join(f"{k} {v:.3f}" for k, v in baseline.items()))

# ---- functional regions -> genes
functional = pd.read_csv(CALLS.format(DATASET_ID, "functional_ge2"), sep="\t", index_col=0)
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
functional = functional.join(matrix, how="left")
if functional["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")
functional["transcript_id"] = functional["clusterID"].str.split("_").str[0]
functional["below"] = functional["residual"] > upper
functional["above"] = functional["residual"] < lower
functional["any"] = functional["below"] | functional["above"]
fraction_functional = {side: functional[side].mean() for side in SIDES}

transcript_to_gene = {}
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 8)
        if fields[2] != "transcript":
            continue
        transcript_id = re.search(r'transcript_id "([^".]+)', fields[8]).group(1)
        transcript_to_gene[transcript_id] = re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
functional["gene_name"] = functional["transcript_id"].map(transcript_to_gene)
n_unmapped = functional["gene_name"].isna().sum()
print(f"regions whose transcript is not in GENCODE v45 (excluded from gene tests): {n_unmapped:,}")
functional = functional.dropna(subset=["gene_name"])

# ---- per-gene binomial tests
genes = functional.groupby("gene_name").agg(n_regions=("residual", "size"), n_any=("any", "sum"),
                                             n_below=("below", "sum"), n_above=("above", "sum")).reset_index()
for side in SIDES:
    genes[f"fraction_{side}"] = genes[f"n_{side}"] / genes["n_regions"]
    genes[f"p_{side}"] = st.binom.sf(genes[f"n_{side}"] - 1, genes["n_regions"], baseline[side])
    genes[f"q_{side}"] = multipletests(genes[f"p_{side}"], method="fdr_bh")[1]
    genes[f"hit_{side}"] = genes[f"q_{side}"] < Q_HIT

intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
prad_drivers = set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"])
any_drivers = set(intogen["SYMBOL"])
genes["is_PRAD_driver"] = genes["gene_name"].isin(prad_drivers)
genes["is_driver_any_cancer"] = genes["gene_name"].isin(any_drivers)
genes = genes.sort_values("q_any")
genes.to_csv(f"{OUT_DIR}/functional_excess_gene_tests.tsv", sep="\t", index=False)
print(f"genes tested: {len(genes):,}; hits (q < {Q_HIT}): " + ", ".join(f"{s} {genes[f'hit_{s}'].sum():,}" for s in SIDES))

# ---- gene sets
gene_sets = {}
for collection, path in GMT_FILES.items():
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            gene_sets[(collection, fields[0])] = set(fields[2:])
gene_sets[("IntOGen", "PRAD_drivers")] = prad_drivers
gene_sets[("IntOGen", "drivers_any_cancer")] = any_drivers

# ---- hypergeometric enrichment of the hit genes
background = set(genes["gene_name"])
rows = []
for side in SIDES:
    hits = set(genes.loc[genes[f"hit_{side}"], "gene_name"])
    for (collection, set_name), members in gene_sets.items():
        members_in_background = members & background
        if collection != "IntOGen" and not (MIN_SET <= len(members_in_background) <= MAX_SET):
            continue
        overlap = members_in_background & hits
        p_value = st.hypergeom.sf(len(overlap) - 1, len(background), len(members_in_background), len(hits))
        expected = len(members_in_background) * len(hits) / len(background)
        rows.append({"side": side, "collection": collection, "gene_set": set_name,
                     "set_size_in_background": len(members_in_background), "n_hits": len(hits),
                     "overlap": len(overlap), "expected": expected,
                     "fold_enrichment": len(overlap) / expected if expected > 0 else np.nan,
                     "p_value": p_value, "overlap_genes": ",".join(sorted(overlap))})
enrichment = pd.DataFrame(rows)
enrichment["q_value"] = np.nan
for (side, collection), index in enrichment.groupby(["side", "collection"]).groups.items():
    enrichment.loc[index, "q_value"] = multipletests(enrichment.loc[index, "p_value"], method="fdr_bh")[1]
enrichment = enrichment.sort_values(["side", "collection", "p_value"])
enrichment.to_csv(f"{OUT_DIR}/functional_excess_enrichment.tsv", sep="\t", index=False)
summary = enrichment[enrichment["q_value"] < 0.05].groupby(["side", "collection"]).size()
print("gene sets with q < 0.05 (side, collection):")
print(summary.to_string() if len(summary) else "none")

# ---- overview figure
fig, axes = plt.subplots(2, 2, figsize=(12, 9))

# (a) fraction of regions outside the interval: functional vs nonfunctional
ax = axes[0, 0]
x = np.arange(len(SIDES))
ax.bar(x - 0.2, [fraction_functional[s] for s in SIDES], 0.38, color=COLORS["functional"], label="functional_ge2")
ax.bar(x + 0.2, [baseline[s] for s in SIDES], 0.38, color=COLORS["nonfunctional"], label="nonfunctional")
for i, side in enumerate(SIDES):
    ax.text(i - 0.2, fraction_functional[side] + 0.005, f"{fraction_functional[side]:.1%}", ha="center", fontsize=8)
    ax.text(i + 0.2, baseline[side] + 0.005, f"{baseline[side]:.1%}", ha="center", fontsize=8)
ax.set_xticks(x, [SIDE_LABELS[s].replace(" delta", "\ndelta") for s in SIDES], fontsize=8)
ax.set_ylabel("fraction of regions")
ax.set_title(f"(a) regions outside mean \u00b1 1 SD of nonfunctional residuals [{lower:.3f}, {upper:.3f}]", fontsize=9, loc="left")
ax.legend(frameon=False, fontsize=8)

# (b) distribution of the per-gene fraction outside, with the nonfunctional baseline
ax = axes[0, 1]
ax.hist(genes["fraction_any"], bins=50, color="#9dc8f7", edgecolor="white", linewidth=0.3, label="all genes")
ax.hist(genes.loc[genes["hit_any"], "fraction_any"], bins=np.linspace(0, 1, 51), color=COLORS["functional"],
        edgecolor="white", linewidth=0.3, label=f"hit genes (q < {Q_HIT}), n = {genes['hit_any'].sum():,}")
ax.axvline(baseline["any"], color=COLORS["nonfunctional"], linestyle="--", linewidth=1.2,
           label=f"nonfunctional baseline {baseline['any']:.3f}")
ax.set_xlabel("fraction of the gene's functional regions outside the interval")
ax.set_ylabel("genes")
ax.set_title(f"(b) per gene (n = {len(genes):,} genes)", fontsize=9, loc="left")
ax.legend(frameon=False, fontsize=8)

# (c) number of regions vs fraction outside; hits and PRAD drivers marked
ax = axes[1, 0]
not_hit = genes[~genes["hit_any"]]
hit = genes[genes["hit_any"]]
ax.scatter(not_hit["n_regions"], not_hit["fraction_any"], s=4, color="#c8c8c8", label="not hit", rasterized=True)
ax.scatter(hit["n_regions"], hit["fraction_any"], s=4, color=COLORS["functional"], label="hit (q < 0.05)", rasterized=True)
drivers = genes[genes["is_PRAD_driver"]]
ax.scatter(drivers["n_regions"], drivers["fraction_any"], s=22, facecolor="none", edgecolor="#d0021b", linewidth=1,
           label=f"IntOGen PRAD driver (n = {len(drivers)})")
# label only the 8 PRAD drivers with the smallest q (any side), alternating sides to avoid collisions
for i, (_, row) in enumerate(drivers[drivers["hit_any"]].nsmallest(8, "q_any").iterrows()):
    ax.annotate(row["gene_name"], (row["n_regions"], row["fraction_any"]), fontsize=7,
                xytext=(-30 if i % 2 else 8, 6 - 3 * (i % 3)), textcoords="offset points",
                arrowprops={"arrowstyle": "-", "color": "#d0021b", "linewidth": 0.5})
ax.axhline(baseline["any"], color=COLORS["nonfunctional"], linestyle="--", linewidth=1)
ax.set_xscale("log")
ax.set_xlabel("functional regions in the gene (log scale)")
ax.set_ylabel("fraction outside the interval")
ax.set_title("(c) gene size vs fraction outside (labels: 8 PRAD drivers with smallest q)", fontsize=9, loc="left")
ax.legend(frameon=False, fontsize=7, loc="lower right")

# (d) direction: fraction below vs fraction above predicted, per gene
ax = axes[1, 1]
colors_d = np.where(genes["hit_below"] & ~genes["hit_above"], COLORS["below"],
                    np.where(genes["hit_above"] & ~genes["hit_below"], COLORS["above"],
                             np.where(genes["hit_above"] & genes["hit_below"], "#555555", "#d8d8d8")))
ax.scatter(genes["fraction_below"], genes["fraction_above"], s=4, c=colors_d, rasterized=True)
ax.axvline(baseline["below"], color="#9c9c9c", linestyle="--", linewidth=0.8)
ax.axhline(baseline["above"], color="#9c9c9c", linestyle="--", linewidth=0.8)
for side, color in [("below", COLORS["below"]), ("above", COLORS["above"])]:
    ax.scatter([], [], s=12, color=color, label=f"hit only '{SIDE_LABELS[side]}' (n = {(genes[f'hit_{side}'] & ~genes['hit_' + ('above' if side == 'below' else 'below')]).sum():,})")
ax.scatter([], [], s=12, color="#555555", label=f"hit on both sides (n = {(genes['hit_below'] & genes['hit_above']).sum():,})")
ax.set_xlabel("fraction of regions: observed delta below predicted")
ax.set_ylabel("fraction of regions: observed delta above predicted")
ax.set_title("(d) direction per gene (dashed: nonfunctional baselines)", fontsize=9, loc="left")
ax.legend(frameon=False, fontsize=7, loc="upper right")

for ax in axes.flat:
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Functional regions outside the nonfunctional residual interval (LinearRegression, delta, PRAD)\n"
             "per-gene binomial test vs the nonfunctional fraction; regions of a gene are not independent, so q-values are optimistic",
             fontsize=10)
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/functional_excess_overview.pdf")
fig.savefig(f"{OUT_DIR}/functional_excess_overview.png", dpi=130)

# ---- enrichment figure: one page per side, top 12 sets per collection by p-value
with PdfPages(f"{OUT_DIR}/functional_excess_enrichment.pdf") as pdf:
    for side in SIDES:
        side_table = enrichment[enrichment["side"] == side]
        n_hits = int(side_table["n_hits"].iloc[0])
        fig, axes = plt.subplots(len(GMT_FILES) + 1, 1, figsize=(10, 3.2 * (len(GMT_FILES) + 1)))
        for ax, collection in zip(axes, list(GMT_FILES) + ["IntOGen"]):
            top = side_table[side_table["collection"] == collection].nsmallest(12, "p_value").iloc[::-1]
            y = np.arange(len(top))
            significant = top["q_value"] < 0.05
            ax.barh(y, -np.log10(top["p_value"]), color=np.where(significant, COLORS[side], "#c8c8c8"))
            labels = [f"{name[:60]}  ({o}/{s}, FE {fe:.2f}, q {q:.1g})" for name, o, s, fe, q in
                      zip(top["gene_set"], top["overlap"], top["set_size_in_background"], top["fold_enrichment"], top["q_value"])]
            ax.set_yticks(y, labels, fontsize=7)
            ax.set_xlabel("-log10 p (hypergeometric)", fontsize=8)
            ax.set_title(f"{collection}: top sets (coloured: q < 0.05 within {collection})", fontsize=9, loc="left")
            ax.spines[["top", "right"]].set_visible(False)
        fig.suptitle(f"Enrichment of hit genes '{SIDE_LABELS[side]}' (n = {n_hits:,}; background {len(background):,} genes)\n"
                     "label: overlap/set size in background, fold enrichment, BH q within collection", fontsize=10)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
print(f"written {OUT_DIR}/functional_excess_gene_tests.tsv, functional_excess_enrichment.tsv, "
      "functional_excess_overview.pdf/.png, functional_excess_enrichment.pdf")
