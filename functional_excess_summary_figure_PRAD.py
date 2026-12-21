# Burner (17/12/2026): summary panel figure of the PRAD delta analysis (functional vs nonfunctional regions).
#  A  out-of-fold residuals (LinearRegression) of the two sets, nonfunctional mean +- 1 SD interval shaded,
#     model performance and Brown-Forsythe test
#  B  fraction of regions outside the interval, per side
#  C  matched enrichment (background matched on regions per gene): selected sets, matched vs unmatched fold enrichment
#  D  four key sets: member genes against all background genes (regions per gene vs fraction of regions on that side)
#  E  same four sets: observed overlap vs null distributions (matched permutations and unmatched hypergeometric)
# Inputs : significance_calls.tsv (functional_ge2, nonfunctional), analyses/PRAD_METEOR/functional_excess_gene_tests.tsv,
#          functional_excess_enrichment_matched.tsv, resources/MSigDB/*.gmt
# Output : analyses/PRAD_METEOR/functional_excess_summary.pdf / .png
# Run on the cluster from the project folder with the pilot env:  python - < functional_excess_summary_figure_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
import numpy as np
import pandas as pd
import scipy.stats as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
BASE = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1"
OUT_DIR = "analyses/PRAD_METEOR"
N_PERMUTATIONS = 10000
N_BINS = 20
SEED = 1
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230", "below": "#257de0", "above": "#f47230"}
SIDE_LABELS = {"below": "observed delta below predicted", "above": "observed delta above predicted"}
# key sets shown in D and E: (side, collection, gene set, gmt file)
KEY_SETS = [
    ("below", "Hallmark", "HALLMARK_ANDROGEN_RESPONSE", "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt"),
    ("below", "Hallmark", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt"),
    ("above", "Hallmark", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt"),
    ("above", "Reactome", "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "resources/MSigDB/c2.cp.reactome.v2024.1.Hs.symbols.gmt"),
]
# sets shown in C: all matched q < 0.05 for "below"; for "above" Hallmark/KEGG all, Reactome and GO:BP top 5
TOP_ABOVE = {"Hallmark": 10, "KEGG": 10, "Reactome": 5, "GO_BP": 5}


def read_metric(log_path, metric):
    with open(log_path) as f:
        return np.array([float(l.split(" scored ")[1].split(" on ")[0]) for l in f if f" on {metric} with " in l])


def short_name(name):
    for prefix in ["HALLMARK_", "REACTOME_", "KEGG_", "GOBP_"]:
        name = name.replace(prefix, "")
    name = name.replace("_", " ").lower()
    return name if len(name) <= 48 else name[:46] + "..."


# ---- data
residuals, performance = {}, {}
for region_set in ["functional_ge2", "nonfunctional"]:
    base = BASE.format(DATASET_ID, region_set)
    residuals[region_set] = pd.read_csv(f"{base}/significance_calls.tsv", sep="\t", usecols=["residual"])["residual"].to_numpy()
    performance[region_set] = (read_metric(f"{base}/logs/cv_plus_warning.log", "train_r2"),
                               -read_metric(f"{base}/logs/cv_plus_warning.log", "train_neg_root_mean_squared_error"))
nonfunctional = residuals["nonfunctional"]
lower, upper = nonfunctional.mean() - nonfunctional.std(), nonfunctional.mean() + nonfunctional.std()
fraction_outside = {region_set: {"below": (values > upper).mean(), "above": (values < lower).mean()}
                    for region_set, values in residuals.items()}
bf_stat, bf_p = st.levene(residuals["functional_ge2"], nonfunctional, center="median")
variance_ratio = residuals["functional_ge2"].var(ddof=1) / nonfunctional.var(ddof=1)

genes = pd.read_csv(f"{OUT_DIR}/functional_excess_gene_tests.tsv", sep="\t").reset_index(drop=True)
genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
bin_members = [np.where(genes["regions_bin"].to_numpy() == b)[0] for b in sorted(genes["regions_bin"].unique())]
matched = pd.read_csv(f"{OUT_DIR}/functional_excess_enrichment_matched.tsv", sep="\t")

# ---- figure layout
fig = plt.figure(figsize=(18, 24))
grid = fig.add_gridspec(4, 4, height_ratios=[1.0, 1.55, 1.0, 0.75], hspace=0.42, wspace=0.32, top=0.95)

# A: residual densities
ax = fig.add_subplot(grid[0, 0:2])
bins = np.linspace(-0.6, 0.6, 121)
ax.axvspan(lower, upper, color="#eeeeee", zorder=0, label=f"nonfunctional mean \u00b1 1 SD [{lower:.3f}, {upper:.3f}]")
for region_set, values in residuals.items():
    r2, rmse = performance[region_set]
    ax.hist(values, bins=bins, density=True, histtype="step", linewidth=2, color=COLORS[region_set],
            label=f"{region_set} (n = {len(values):,}): R\u00b2 = {r2.mean():.3f}, RMSE = {rmse.mean():.3f}, SD = {values.std():.3f}")
n_beyond = sum(int((np.abs(v) > 0.6).sum()) for v in residuals.values())
ax.set_xlabel(f"residual = predicted delta - observed delta (axis clipped at \u00b10.6; {n_beyond} regions beyond, not shown)")
ax.set_ylabel("density")
ax.set_ylim(0, ax.get_ylim()[1] * 1.35)  # room for the legend above the curves
ax.legend(frameon=False, fontsize=8, loc="upper left")
p_text = "p < 1e-300" if bf_p == 0 else f"p = {bf_p:.2g}"
ax.text(0.99, 0.55, f"Brown-Forsythe: W = {bf_stat:,.0f}, {p_text}\nvariance ratio functional / nonfunctional = {variance_ratio:.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=8)
ax.set_title("A   Residuals: functional regions are less predictable", loc="left", fontsize=11, fontweight="bold")

# B: fraction outside the interval
ax = fig.add_subplot(grid[0, 2:4])
x = np.arange(2)
for offset, region_set in [(-0.2, "functional_ge2"), (0.2, "nonfunctional")]:
    heights = [fraction_outside[region_set][side] for side in ["below", "above"]]
    ax.bar(x + offset, heights, 0.38, color=COLORS[region_set], label=region_set)
    for xi, h in zip(x + offset, heights):
        ax.text(xi, h + 0.004, f"{h:.1%}", ha="center", fontsize=9)
ax.set_xticks(x, ["residual > upper bound\n(observed delta below predicted)", "residual < lower bound\n(observed delta above predicted)"], fontsize=9)
ax.set_ylabel("fraction of regions")
ax.legend(frameon=False, fontsize=9)
ax.set_title("B   Regions outside the nonfunctional interval", loc="left", fontsize=11, fontweight="bold")

# C: matched enrichment, selected sets
ax = fig.add_subplot(grid[1, 0:4])
selected = []
below = matched[(matched["side"] == "below") & (matched["q_value_matched"] < 0.05)].sort_values("fold_enrichment_matched")
selected.append(below)
for collection, n_top in TOP_ABOVE.items():
    above = matched[(matched["side"] == "above") & (matched["collection"] == collection) & (matched["q_value_matched"] < 0.05)]
    selected.append(above.nsmallest(n_top, "p_value_matched").sort_values("fold_enrichment_matched"))
drivers = matched[(matched["collection"] == "IntOGen") & matched["side"].isin(["below", "above"])]
selected.append(drivers.sort_values(["side", "gene_set"]))
selected = pd.concat(selected).reset_index(drop=True)
y = np.arange(len(selected))[::-1]
for yi, (_, row) in zip(y, selected.iterrows()):
    color = COLORS[row["side"]]
    ax.plot([row["fold_enrichment_unmatched"], row["fold_enrichment_matched"]], [yi, yi], color="#bbbbbb", linewidth=1, zorder=1)
    ax.scatter(row["fold_enrichment_unmatched"], yi, s=40, facecolor="white", edgecolor=color, linewidth=1.2, zorder=2)
    filled = color if row["q_value_matched"] < 0.05 else "#c8c8c8"
    ax.scatter(row["fold_enrichment_matched"], yi, s=20 + 2.5 * row["overlap"], color=filled, edgecolor="white", linewidth=0.8, zorder=3)
labels = [f"[{row['collection']}] {short_name(row['gene_set'])}  ({row['overlap']}/{row['set_size_in_background']}, q = {row['q_value_matched']:.1g})"
          for _, row in selected.iterrows()]
ax.set_yticks(y, labels, fontsize=8)
for tick, side in zip(ax.get_yticklabels(), selected["side"]):
    tick.set_color(COLORS[side])
ax.axvline(1, color="#9c9c9c", linestyle="--", linewidth=0.8)
ax.set_xlabel("fold enrichment (observed / expected hit genes in the set)")
ax.scatter([], [], s=60, color="#555555", label="matched on regions per gene (filled; grey = matched q \u2265 0.05; size = overlap)")
ax.scatter([], [], s=40, facecolor="white", edgecolor="#555555", label="unmatched (hypergeometric)")
ax.scatter([], [], s=60, color=COLORS["below"], label=f"hit genes: {SIDE_LABELS['below']} (n = {int(genes['hit_below'].sum()):,})")
ax.scatter([], [], s=60, color=COLORS["above"], label=f"hit genes: {SIDE_LABELS['above']} (n = {int(genes['hit_above'].sum()):,})")
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.spines[["top", "right"]].set_visible(False)
ax.set_title(f"C   Gene-set enrichment of hit genes, background = {len(genes):,} genes, matched on regions per gene "
             "(label: hit genes in set / set size, matched BH q)", loc="left", fontsize=11, fontweight="bold")

# D and E: key sets
rng = np.random.default_rng(SEED)
for k, (side, collection, set_name, gmt) in enumerate(KEY_SETS):
    with open(gmt) as f:
        members = next(set(l.rstrip("\n").split("\t")[2:]) for l in f if l.split("\t")[0] == set_name)
    in_set = genes["gene_name"].isin(members).to_numpy()
    hits = genes[f"hit_{side}"].to_numpy()
    row = matched[(matched["side"] == side) & (matched["gene_set"] == set_name)].iloc[0]

    # D: member genes vs background
    ax = fig.add_subplot(grid[2, k])
    ax.scatter(genes["n_regions"], genes[f"fraction_{side}"], s=3, color="#dddddd", rasterized=True, label=f"all genes (n = {len(genes):,})")
    ax.scatter(genes.loc[in_set & ~hits, "n_regions"], genes.loc[in_set & ~hits, f"fraction_{side}"], s=18,
               facecolor="white", edgecolor=COLORS[side], linewidth=1, label=f"set genes, not hit (n = {int((in_set & ~hits).sum())})")
    ax.scatter(genes.loc[in_set & hits, "n_regions"], genes.loc[in_set & hits, f"fraction_{side}"], s=18,
               color=COLORS[side], label=f"set genes, hit (n = {int((in_set & hits).sum())})")
    labelled = genes[in_set & hits].nlargest(8, f"fraction_{side}")
    for i, (_, g) in enumerate(labelled.iterrows()):
        ax.annotate(g["gene_name"], (g["n_regions"], g[f"fraction_{side}"]), fontsize=6.5,
                    xytext=(4, -6 + 4 * (i % 4)), textcoords="offset points")
    ax.set_xscale("log")
    ax.set_xlabel("functional regions in the gene (log)", fontsize=8)
    ax.set_ylabel(f"fraction of regions: {SIDE_LABELS[side]}", fontsize=8)
    ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    title_name = "EMT" if set_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION" else short_name(set_name)
    ax.set_title(f"D{k + 1}  {title_name} ({collection})", loc="left", fontsize=10, fontweight="bold", color=COLORS[side])

    # E: null distributions of the overlap
    ax = fig.add_subplot(grid[3, k])
    permuted = np.empty(N_PERMUTATIONS)
    for j in range(N_PERMUTATIONS):
        permuted_hits = np.zeros(len(genes), dtype=bool)
        for members_bin in bin_members:
            permuted_hits[members_bin] = rng.permutation(hits[members_bin])
        permuted[j] = (permuted_hits & in_set).sum()
    observed = int((hits & in_set).sum())
    support = np.arange(0, max(observed, permuted.max()) + 3)
    ax.hist(permuted, bins=support - 0.5, density=True, color="#cccccc", label="matched null (shuffled within bins of regions per gene)")
    hypergeom_pmf = st.hypergeom.pmf(support, len(genes), int(in_set.sum()), int(hits.sum()))
    ax.plot(support, hypergeom_pmf, color="#555555", linewidth=1.2, label="unmatched null (hypergeometric)")
    ax.axvline(observed, color=COLORS[side], linewidth=2, label=f"observed = {observed}")
    ax.set_xlabel("hit genes in the set", fontsize=8)
    ax.set_ylabel("probability", fontsize=8)
    # expected values and q go in the legend labels (a separate text box collided with the legend)
    handles, _ = ax.get_legend_handles_labels()
    ax.legend(handles, [f"matched null: expected {row['expected_matched']:.1f}, q {row['q_value_matched']:.1g}",
                        f"unmatched null: expected {row['expected_unmatched']:.1f}, q {row['q_value_unmatched']:.1g}",
                        f"observed = {observed}"], frameon=False, fontsize=7, loc="upper left")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"E{k + 1}  null vs observed", loc="left", fontsize=10, fontweight="bold", color=COLORS[side])

fig.suptitle("PRAD methylation change (delta, tumour - normal): functional vs nonfunctional regions, LinearRegression\n"
             "hit genes = per-gene binomial test of the fraction of regions outside the interval vs the nonfunctional fraction (BH q < 0.05)\n"
             "regions of a gene are not independent, so per-gene q-values are optimistic", fontsize=12, y=0.985)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/functional_excess_summary.{ext}", dpi=110, bbox_inches="tight")
print(f"n beyond \u00b10.6: functional {(np.abs(residuals['functional_ge2']) > 0.6).sum()}, nonfunctional {(np.abs(nonfunctional) > 0.6).sum()}")
print(f"written {OUT_DIR}/functional_excess_summary.pdf/.png")
