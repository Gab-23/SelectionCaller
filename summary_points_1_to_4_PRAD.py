# Burner (17/12/2026): summary panel figure of Gab's points 1-4 (PRAD METEOR delta, LinearRegression).
# NOTE (18/12/2026): all three sets across the panel (Gab): nonvariable added to A, B, D; E removed; row 3 done with
# and without nonvariable regions; then the per-gene boxplots (G) and the essential-by-set panel (H) removed (Gab).
#  Row 1 (points 1-2): raw delta and residual distributions of the 3 sets (y-axis cut: the nonvariable peak is written
#                      in the panel); variance ratio functional / nonfunctional before/after the model (paired bootstrap).
#  Row 2 (point 3):    delta of the 3 sets with the same-sign nonfunctional thresholds; matched enrichment of the hyper
#                      and hypo hit genes (functional).
#  Row 3 (point 4):    central fraction (between the two thresholds) per gene WITHOUT nonvariable (functional regions)
#                      and WITH nonvariable (functional + nonvariable regions); essential / housekeeping vs other genes
#                      (raw and matched on regions per gene, gene bootstrap CIs).
#                      Genes for row 3: regions assigned to GENCODE v45 protein-coding gene bodies by overlap (nonvariable
#                      regions have no ENST label), the same rule in both versions; a region in several genes counts in each.
# Inputs : significance_calls.tsv (3 sets), feature matrices (binID -> clusterID), METEOR delta files (coordinates),
#          GENCODE v45 GTF, DepMap essential BED, housekeeping list, analyses/PRAD_METEOR/variance_change_bootstrap.tsv,
#          signed_excess_enrichment.tsv
# Output : analyses/PRAD_METEOR/summary_points_1_to_4.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < summary_points_1_to_4_PRAD.py
import gzip
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230", "nonvariable": "#00b894",
          "essential": "#c0392b", "housekeeping": "#8e44ad", "other": "#7f8c8d"}
N_BOOT = 1000
N_BINS = 20
rng = np.random.default_rng(1)

functional = pd.read_csv(CALLS.format(DATASET_ID, "functional_ge2"), sep="\t", index_col=0)
nonfunctional = pd.read_csv(CALLS.format(DATASET_ID, "nonfunctional"), sep="\t", index_col=0)
nonvariable = pd.read_csv(CALLS.format(DATASET_ID, "nonvariable"), sep="\t", index_col=0)
TABLES = {"functional_ge2": functional, "nonfunctional": nonfunctional, "nonvariable": nonvariable}
variance = pd.read_csv(f"{OUT_DIR}/variance_change_bootstrap.tsv", sep="\t").iloc[0]
signed = pd.read_csv(f"{OUT_DIR}/signed_excess_enrichment.tsv", sep="\t")

# same-sign nonfunctional thresholds (as in variance_change_and_signed_excess_PRAD.py)
nf_delta = nonfunctional["observation"]
f_delta = functional["observation"]
hyper_threshold = nf_delta[nf_delta > 0].mean() + nf_delta[nf_delta > 0].std()
hypo_threshold = nf_delta[nf_delta < 0].mean() - nf_delta[nf_delta < 0].std()
fractions = {}
for name, table in TABLES.items():
    values = table["observation"]
    fractions[name] = {"hyper": (values > hyper_threshold).mean(), "hypo": (values < hypo_threshold).mean(),
                       "central": values.between(hypo_threshold, hyper_threshold).mean()}

fig = plt.figure(figsize=(19, 17))
grid = fig.add_gridspec(3, 3, hspace=0.42, wspace=0.55)

def cut_axis(ax, peaks):
    """Cut the y-axis above functional / nonfunctional (the nonvariable peak is ~10x higher) and write the nonvariable peak."""
    top = 1.15 * max(peaks["functional_ge2"], peaks["nonfunctional"])
    ax.set_ylim(0, top)
    ax.text(0.03, 0.97, f"nonvariable peak {peaks['nonvariable']:.0f} (off scale; axis cut at {top:.1f})",
            transform=ax.transAxes, fontsize=8, color=COLORS["nonvariable"], va="top")

# ---------------- row 1: points 1-2
for column, (value_column, label, letter) in enumerate([("observation", "observed delta (tumour - normal)", "A"),
                                                         ("residual", "residual = predicted - observed delta", "B")]):
    ax = fig.add_subplot(grid[0, column])
    bins = np.linspace(-0.7, 0.7, 141)
    peaks = {}
    for name, table in TABLES.items():
        values = table[value_column]
        heights, _, _ = ax.hist(values, bins=bins, density=True, histtype="step", linewidth=1.8, color=COLORS[name],
                                label=f"{name}: SD {values.std():.3f}")
        peaks[name] = heights.max()
    cut_axis(ax, peaks)
    ratio = variance["ratio_raw"] if value_column == "observation" else variance["ratio_residual"]
    ax.set_title(f"({letter}) {'before' if letter == 'A' else 'after'} the model: variance ratio {ratio:.2f}", loc="left", fontsize=10)
    ax.set_xlabel(label)
    ax.set_ylabel("density")
    ax.legend(frameon=False, fontsize=8, loc="center right")

ax = fig.add_subplot(grid[0, 2])
points = [("before\n(raw delta)", variance["ratio_raw"], variance["ratio_raw_CI_low"], variance["ratio_raw_CI_high"]),
          ("after\n(residuals)", variance["ratio_residual"], variance["ratio_residual_CI_low"], variance["ratio_residual_CI_high"])]
for x, (label, value, low, high) in enumerate(points):
    ax.bar(x, value, 0.55, color="#9db7d6" if x == 0 else "#257de0")
    ax.errorbar(x, value, yerr=[[value - low], [high - value]], color="#333333", capsize=4, linewidth=1)
    ax.text(x, high + 0.03, f"{value:.3f}\n[{low:.3f}-{high:.3f}]", ha="center", fontsize=8)
ax.axhline(1, color="#999999", linestyle="--", linewidth=0.8)
ax.set_xticks([0, 1], [p[0] for p in points])
ax.set_ylim(0, 2.0)
ax.set_ylabel("variance functional_ge2 / variance nonfunctional")
ax.set_title(f"(C) the model widens the gap: +{variance['difference']:.3f} "
             f"[{variance['difference_CI_low']:.3f}-{variance['difference_CI_high']:.3f}]\n"
             f"({variance['fold_change']:.2f}x; paired bootstrap, {int(variance['n_boot'])} resamples)", loc="left", fontsize=10)

# ---------------- row 2: point 3
ax = fig.add_subplot(grid[1, 0:2])
bins = np.linspace(-0.7, 0.7, 141)
peaks = {}
for name, table in TABLES.items():
    heights, _, _ = ax.hist(table["observation"], bins=bins, density=True, histtype="step", linewidth=1.8, color=COLORS[name],
                            label=f"{name}: beyond hypo {fractions[name]['hypo']:.1%}, central {fractions[name]['central']:.1%}, "
                                  f"beyond hyper {fractions[name]['hyper']:.1%}")
    peaks[name] = heights.max()
cut_axis(ax, peaks)
ax.axvspan(-0.7, hypo_threshold, color="#257de0", alpha=0.07)
ax.axvspan(hyper_threshold, 0.7, color="#c0392b", alpha=0.07)
for bound in [hypo_threshold, hyper_threshold]:
    ax.axvline(bound, color="#333333", linestyle="--", linewidth=1)
ax.text(hypo_threshold - 0.01, ax.get_ylim()[1] * 0.80, f"hypo\n< {hypo_threshold:.3f}", ha="right", fontsize=8)
ax.text(hyper_threshold + 0.01, ax.get_ylim()[1] * 0.80, f"hyper\n> {hyper_threshold:.3f}", ha="left", fontsize=8)
ax.set_xlabel("observed delta")
ax.set_ylabel("density")
ax.legend(frameon=False, fontsize=8, loc="center right")
ax.set_title("(D) delta of the 3 sets; thresholds = mean \u00b1 1 SD of the nonfunctional regions of the same sign", loc="left", fontsize=10)

ax = fig.add_subplot(grid[1, 2])
rows = []
for side, n_top in [("hyper", 9), ("hypo", 3)]:
    block = signed[(signed["side"] == side) & (signed["collection"] != "GO_BP")].sort_values("p_value_matched").head(n_top)
    special = signed[(signed["side"] == side) & signed["collection"].isin(["DepMap", "IntOGen"]) & ~signed["gene_set"].isin(block["gene_set"])]
    rows.append((side, pd.concat([block, special])))
labels, folds, qs, sides = [], [], [], []
for side, block in rows:
    for _, r in block.iterrows():
        labels.append(f"{side}: {r['gene_set'].replace('HALLMARK_', '').replace('KEGG_', '').replace('REACTOME_', '')[:30]} ({r['overlap']})")
        folds.append(r["fold_enrichment_matched"])
        qs.append(r["q_value_matched"])
        sides.append(side)
y = np.arange(len(labels))[::-1]
for yi, fold, q, side in zip(y, folds, qs, sides):
    color = "#c0392b" if side == "hyper" else "#257de0"
    ax.scatter(fold, yi, s=45, facecolors=color if q < 0.05 else "white", edgecolors=color, linewidths=1.3, zorder=3)
ax.axvline(1, color="#999999", linewidth=0.8)
ax.set_yticks(y, labels, fontsize=7)
ax.set_xscale("log")
ax.set_xticks([0.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"])
ax.set_xlabel("fold enrichment, matched (log scale)")
ax.set_title("(E) enrichment of FUNCTIONAL hit genes (filled = q < 0.05)\nhyper: 2,514 genes; hypo: 323 genes (of 8,805)", loc="left", fontsize=10)
ax.legend(handles=[Line2D([], [], marker="o", linestyle="", color="#c0392b", label="hyper"),
                   Line2D([], [], marker="o", linestyle="", color="#257de0", label="hypo")], frameon=False, fontsize=8, loc="lower right")

# ---------------- row 3: point 4, with and without nonvariable
regions = []
for name in ["functional_ge2", "nonvariable"]:
    matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_{name}", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
    table = TABLES[name][["observation"]].join(matrix, how="left")
    meteor = pd.read_csv(f"resources/METEOR/{name}/delta_N_vs_T.tsv", sep="\t", usecols=["clusterID", "chr", "start", "end"])
    table = table.reset_index().merge(meteor, on="clusterID", how="left", validate="one_to_one")
    if table["chr"].isna().any():
        raise ValueError(f"{name}: some clusterIDs are missing from the METEOR file")
    table["set"] = name
    regions.append(table)
regions = pd.concat(regions, ignore_index=True)
regions["central"] = regions["observation"].between(hypo_threshold, hyper_threshold)

gene_rows = []
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 9)
        if fields[2] != "gene" or 'gene_type "protein_coding"' not in fields[8]:
            continue
        gene_rows.append((fields[0], int(fields[3]) - 1, int(fields[4]), re.search(r'gene_name "([^"]+)"', fields[8]).group(1)))
gene_bodies = pd.DataFrame(gene_rows, columns=["chr", "start", "end", "gene_name"])
pairs_region, pairs_gene = [], []
for chrom, chrom_regions in regions.groupby("chr"):
    chrom_regions = chrom_regions.sort_values("start")
    starts, ends, index = chrom_regions["start"].to_numpy(), chrom_regions["end"].to_numpy(), chrom_regions.index.to_numpy()
    longest = (ends - starts).max()
    for gene in gene_bodies[gene_bodies["chr"] == chrom].itertuples():
        lo = np.searchsorted(starts, gene.start - longest, side="left")
        hi = np.searchsorted(starts, gene.end, side="left")
        inside = ends[lo:hi] > gene.start
        pairs_region.append(index[lo:hi][inside])
        pairs_gene.extend([gene.gene_name] * int(inside.sum()))
pairs = pd.DataFrame({"region": np.concatenate(pairs_region), "gene_name": pairs_gene}).drop_duplicates()
pairs = pairs.join(regions[["set", "central"]], on="region")

essential = set(pd.read_csv("resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed", sep="\t", header=None)[3])
housekeeping = set(pd.read_csv("resources/housekeeping/HK_genes_Eisenberg2013.txt", sep="\t", header=None)[0].str.strip())
VERSIONS = {"without nonvariable": ["functional_ge2"], "with nonvariable": ["functional_ge2", "nonvariable"]}
version_genes = {}
for version, sets_used in VERSIONS.items():
    used = pairs[pairs["set"].isin(sets_used)]
    genes = used.groupby("gene_name").agg(n_regions=("region", "size"), n_central=("central", "sum")).reset_index()
    genes["fraction_central"] = genes["n_central"] / genes["n_regions"]
    genes["is_essential"] = genes["gene_name"].isin(essential)
    genes["is_housekeeping"] = genes["gene_name"].isin(housekeeping)
    genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
    version_genes[version] = genes
    print(f"{version}: {len(genes):,} genes, {len(used):,} region-gene pairs; central fraction {genes['n_central'].sum() / genes['n_regions'].sum():.4f}; "
          f"essential {genes['is_essential'].sum()}, housekeeping {genes['is_housekeeping'].sum()}")

def pooled(table):
    return table["n_central"].sum() / table["n_regions"].sum()

def matched_difference(table, flag):
    by_bin = table.groupby(["regions_bin", flag])[["n_central", "n_regions"]].sum()
    fraction = (by_bin["n_central"] / by_bin["n_regions"]).unstack()
    weights = table[table[flag]].groupby("regions_bin").size()
    valid = fraction.dropna().index.intersection(weights.index)
    return ((fraction.loc[valid, True] - fraction.loc[valid, False]) * weights[valid]).sum() / weights[valid].sum()

summary = {}
for version, genes in version_genes.items():
    for group, flag in [("essential", "is_essential"), ("housekeeping", "is_housekeeping")]:
        raw = pooled(genes[genes[flag]]) - pooled(genes[~genes[flag]])
        matched = matched_difference(genes, flag)
        raw_boot, matched_boot = [], []
        for _ in range(N_BOOT):
            sample = genes.iloc[rng.integers(0, len(genes), len(genes))]   # resample genes
            raw_boot.append(pooled(sample[sample[flag]]) - pooled(sample[~sample[flag]]))
            matched_boot.append(matched_difference(sample, flag))
        summary[(version, group)] = {"raw": (raw, *np.quantile(raw_boot, [0.025, 0.975])),
                                     "matched": (matched, *np.quantile(matched_boot, [0.025, 0.975]))}
        print(version, group, {k: tuple(round(v, 4) for v in vals) for k, vals in summary[(version, group)].items()})

ax = fig.add_subplot(grid[2, 0:2])
y = 0
yticks, ylabels = [], []
for version in VERSIONS:
    for group in ["essential", "housekeeping"]:
        for kind in ["raw", "matched"]:
            value, low, high = summary[(version, group)][kind]
            ax.errorbar(value, y, xerr=[[value - low], [high - value]], fmt="o" if version.startswith("without") else "s",
                        color=COLORS[group], capsize=3, markerfacecolor=COLORS[group] if kind == "matched" else "white", markersize=7)
            ax.text(max(high, 0) + 0.004, y, f"{value:+.3f} [{low:+.3f}, {high:+.3f}]", va="center", fontsize=7)
            yticks.append(y)
            ylabels.append(f"{version.split()[0]} NV: {group}, {kind}")
            y -= 1
        y -= 0.4
    y -= 0.8
ax.axvline(0, color="#999999", linewidth=0.8)
ax.set_yticks(yticks, ylabels, fontsize=8)
ax.set_xlabel("central fraction: group - other genes")
ax.set_title(f"(F) central fraction in essential / housekeeping genes vs other\ngenes, without and with nonvariable regions "
             f"(open = raw, filled = matched;\ngene bootstrap {N_BOOT})", loc="left", fontsize=10)

for ax in fig.axes:
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("PRAD METEOR delta, LinearRegression: (1-2) variance before/after the model, (3) signed excess vs nonfunctional, "
             "(4) central regions and essential / housekeeping genes", fontsize=13, y=0.93)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/summary_points_1_to_4.{ext}", dpi=100, bbox_inches="tight")
print("written analyses/PRAD_METEOR/summary_points_1_to_4.pdf/.png")
