# Burner (17/12/2026): the "functional excess" analysis done on the RAW delta (no model) vs on the LinearRegression
# residuals (as in functional_excess_enrichment_PRAD.py + functional_excess_enrichment_matched_PRAD.py).
# Same steps in both modes:
#  1. interval = mean +- 1 SD of the NONFUNCTIONAL values (raw delta, or residuals)
#  2. per functional region: "below" / "above" the interval. Same meaning in both modes:
#       raw:      below = delta < lower bound (more methylation loss in the tumour than typical nonfunctional regions)
#       residual: below = observed delta below predicted (residual = predicted - observed > upper bound)
#  3. per gene: one-sided binomial test of its fraction of regions below (above) vs the nonfunctional fraction; BH; hits q < 0.05
#  4. gene-set enrichment of the hits, background matched on regions per gene (hit labels shuffled within 20 quantile
#     bins of regions per gene, 100,000 permutations), BH within collection
# Inputs : significance_calls.tsv (functional_ge2, nonfunctional), feature matrices (binID -> clusterID), GENCODE v45 GTF,
#          IntOGen compendium, resources/MSigDB/*.gmt, analyses/PRAD_METEOR/functional_excess_gene_tests.tsv (check)
# Outputs: analyses/PRAD_METEOR/raw_vs_residual_gene_tests.tsv, raw_vs_residual_enrichment.tsv, raw_vs_residual.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < functional_excess_raw_vs_residual_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
import gzip
import re
import numpy as np
import pandas as pd
import scipy.stats as st
import scipy.sparse as sp
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
Q_HIT = 0.05
N_PERMUTATIONS = 100000
BATCH = 1000
N_BINS = 20
MIN_SET, MAX_SET = 10, 500
SEED = 1
GMT_FILES = {
    "Hallmark": "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt",
    "KEGG": "resources/MSigDB/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
    "Reactome": "resources/MSigDB/c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "GO_BP": "resources/MSigDB/c5.go.bp.v2024.1.Hs.symbols.gmt",
}
MODES = ["raw", "residual"]
SIDES = ["below", "above"]
MODE_LABELS = {"raw": "raw delta (no model)", "residual": "LinearRegression residuals"}
SIDE_LABELS = {"below": "below (more loss / lower than predicted)", "above": "above (more gain / higher than predicted)"}
COLORS = {"raw": "#00b894", "residual": "#257de0", "functional_ge2": "#257de0", "nonfunctional": "#f47230"}

# ---- per-region values: "value" is oriented so that LOW = below in both modes
# raw: value = delta; residual: value = observed - predicted = -residual
values = {}
for region_set in ["functional_ge2", "nonfunctional"]:
    calls = pd.read_csv(CALLS.format(DATASET_ID, region_set), sep="\t", index_col=0)
    values[region_set] = pd.DataFrame({"raw": calls["observation"], "residual": -calls["residual"]})
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
functional = values["functional_ge2"].join(matrix, how="left")
if functional["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")

transcript_to_gene = {}
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 8)
        if fields[2] != "transcript":
            continue
        transcript_to_gene[re.search(r'transcript_id "([^".]+)', fields[8]).group(1)] = \
            re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
functional["gene_name"] = functional["clusterID"].str.split("_").str[0].map(transcript_to_gene)
functional = functional.dropna(subset=["gene_name"])

# ---- steps 1-3 per mode
intervals, baselines, fractions = {}, {}, {}
gene_tables = []
for mode in MODES:
    reference = values["nonfunctional"][mode]
    lower, upper = reference.mean() - reference.std(), reference.mean() + reference.std()
    intervals[mode] = (lower, upper)
    baselines[mode] = {"below": (reference < lower).mean(), "above": (reference > upper).mean()}
    fractions[mode] = {"below": (values["functional_ge2"][mode] < lower).mean(), "above": (values["functional_ge2"][mode] > upper).mean()}
    functional[f"below_{mode}"] = functional[mode] < lower
    functional[f"above_{mode}"] = functional[mode] > upper
    table = functional.groupby("gene_name").agg(n_regions=(mode, "size"), n_below=(f"below_{mode}", "sum"),
                                                n_above=(f"above_{mode}", "sum")).reset_index()
    for side in SIDES:
        table[f"fraction_{side}"] = table[f"n_{side}"] / table["n_regions"]
        p_values = st.binom.sf(table[f"n_{side}"] - 1, table["n_regions"], baselines[mode][side])
        table[f"q_{side}"] = multipletests(p_values, method="fdr_bh")[1]
        table[f"hit_{side}"] = table[f"q_{side}"] < Q_HIT
    table.insert(0, "mode", mode)
    gene_tables.append(table)
    print(f"{mode}: interval [{lower:.4f}, {upper:.4f}]; nonfunctional below {baselines[mode]['below']:.3f}, above {baselines[mode]['above']:.3f}; "
          f"functional below {fractions[mode]['below']:.3f}, above {fractions[mode]['above']:.3f}; "
          f"hits below {table['hit_below'].sum():,}, above {table['hit_above'].sum():,}")
genes = pd.concat(gene_tables)
genes.to_csv(f"{OUT_DIR}/raw_vs_residual_gene_tests.tsv", sep="\t", index=False)

# check: the residual mode reproduces the earlier hit lists
previous = pd.read_csv(f"{OUT_DIR}/functional_excess_gene_tests.tsv", sep="\t").set_index("gene_name")
current = genes[genes["mode"] == "residual"].set_index("gene_name")
for side in SIDES:
    if not (previous.loc[current.index, f"hit_{side}"] == current[f"hit_{side}"]).all():
        raise ValueError(f"residual mode does not reproduce functional_excess_gene_tests.tsv for side {side}")
print("check OK: residual mode reproduces the earlier hit lists")

# ---- step 4: matched enrichment per mode and side
wide = genes.pivot(index="gene_name", columns="mode")
gene_names = wide.index.tolist()
n_regions = wide[("n_regions", "raw")].to_numpy()
gene_index = {g: i for i, g in enumerate(gene_names)}
regions_bin = pd.qcut(n_regions, q=N_BINS, labels=False, duplicates="drop")
bin_members = [np.where(regions_bin == b)[0] for b in np.unique(regions_bin)]

intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
set_names, rows, cols = [], [], []
def add_set(collection, name, members):
    indexes = sorted(gene_index[g] for g in members if g in gene_index)
    if collection != "IntOGen" and not (MIN_SET <= len(indexes) <= MAX_SET):
        return
    rows.extend([len(set_names)] * len(indexes))
    cols.extend(indexes)
    set_names.append((collection, name, len(indexes)))
for collection, path in GMT_FILES.items():
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            add_set(collection, fields[0], set(fields[2:]))
add_set("IntOGen", "PRAD_drivers", set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"]))
add_set("IntOGen", "drivers_any_cancer", set(intogen["SYMBOL"]))
membership = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(set_names), len(gene_names)))

rng = np.random.default_rng(SEED)
enrichment_rows = []
for mode in MODES:
    for side in SIDES:
        hits = wide[(f"hit_{side}", mode)].to_numpy().astype(bool)
        observed = membership @ hits.astype(np.float32)
        n_greater_or_equal = np.zeros(len(set_names))
        permuted_sum = np.zeros(len(set_names))
        for start in range(0, N_PERMUTATIONS, BATCH):
            n_batch = min(BATCH, N_PERMUTATIONS - start)
            permuted = np.zeros((len(gene_names), n_batch), dtype=np.float32)
            for members in bin_members:
                labels = hits[members]
                for j in range(n_batch):
                    permuted[members, j] = rng.permutation(labels)
            overlap = membership @ permuted
            n_greater_or_equal += (overlap >= observed[:, None] - 1e-9).sum(axis=1)
            permuted_sum += overlap.sum(axis=1)
        expected = permuted_sum / N_PERMUTATIONS
        for k, (collection, name, size) in enumerate(set_names):
            enrichment_rows.append({"mode": mode, "side": side, "collection": collection, "gene_set": name,
                                    "set_size_in_background": size, "n_hits": int(hits.sum()), "overlap": int(observed[k]),
                                    "expected_matched": expected[k],
                                    "fold_enrichment_matched": observed[k] / expected[k] if expected[k] > 0 else np.nan,
                                    "p_value_matched": (1 + n_greater_or_equal[k]) / (1 + N_PERMUTATIONS)})
        print(f"enrichment {mode} {side}: done")
enrichment = pd.DataFrame(enrichment_rows)
enrichment["q_value_matched"] = np.nan
for _, index in enrichment.groupby(["mode", "side", "collection"]).groups.items():
    enrichment.loc[index, "q_value_matched"] = multipletests(enrichment.loc[index, "p_value_matched"], method="fdr_bh")[1]
enrichment = enrichment.sort_values(["mode", "side", "collection", "p_value_matched"])
enrichment.to_csv(f"{OUT_DIR}/raw_vs_residual_enrichment.tsv", sep="\t", index=False)
summary = enrichment[enrichment["q_value_matched"] < 0.05].groupby(["side", "collection", "mode"]).size().unstack("mode").fillna(0).astype(int)
print("gene sets with matched q < 0.05:")
print(summary.to_string())

# ---- figure
fig = plt.figure(figsize=(18, 15))
grid = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.3], hspace=0.55, wspace=0.4, top=0.93)

# A: distributions per mode, functional vs nonfunctional, with the interval
for m, mode in enumerate(MODES):
    ax = fig.add_subplot(grid[0, 2 * m:2 * m + 2])
    lower, upper = intervals[mode]
    ax.axvspan(lower, upper, color="#eeeeee", zorder=0, label=f"nonfunctional mean \u00b1 1 SD [{lower:.3f}, {upper:.3f}]")
    bins = np.linspace(-0.8, 0.8, 161)
    for region_set in ["functional_ge2", "nonfunctional"]:
        v = values[region_set][mode]
        ax.hist(v, bins=bins, density=True, histtype="step", linewidth=2, color=COLORS[region_set],
                label=f"{region_set}: SD = {v.std():.3f}")
    w, p = st.levene(values["functional_ge2"][mode], values["nonfunctional"][mode], center="median")
    ratio = values["functional_ge2"][mode].var() / values["nonfunctional"][mode].var()
    ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.text(0.99, 0.6, f"Brown-Forsythe W = {w:,.0f}, " + ("p < 1e-300" if p == 0 else f"p = {p:.2g}") +
            f"\nvariance ratio functional / nonfunctional = {ratio:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
    xlabel = "delta = T - N" if mode == "raw" else "observed - predicted delta (= -residual)"
    ax.set_xlabel(f"{xlabel} (axis clipped at \u00b10.8)")
    ax.set_ylabel("density")
    ax.set_title(f"A{m + 1}   {MODE_LABELS[mode]}", loc="left", fontsize=11, fontweight="bold", color=COLORS[mode])

# B: fraction of regions outside, functional vs nonfunctional, per mode
ax = fig.add_subplot(grid[1, 0])
x = np.arange(len(SIDES))
for offset, mode in [(-0.2, "raw"), (0.2, "residual")]:
    ratios = [fractions[mode][s] / baselines[mode][s] for s in SIDES]
    ax.bar(x + offset, ratios, 0.38, color=COLORS[mode], label=MODE_LABELS[mode])
    for xi, s, r in zip(x + offset, SIDES, ratios):
        ax.text(xi, r + 0.03, f"{fractions[mode][s]:.1%}\nvs {baselines[mode][s]:.1%}", ha="center", fontsize=7)
ax.axhline(1, color="#9c9c9c", linestyle="--", linewidth=0.8)
ax.set_xticks(x, ["below", "above"])
ax.set_ylabel("functional / nonfunctional fraction outside")
ax.set_ylim(0, ax.get_ylim()[1] * 1.25)
ax.legend(frameon=False, fontsize=7, loc="upper left")
ax.set_title("B   excess of regions outside", loc="left", fontsize=11, fontweight="bold")

# C: hit genes per mode and their overlap
ax = fig.add_subplot(grid[1, 1])
categories = []
for side in SIDES:
    raw_hits = wide[(f"hit_{side}", "raw")].astype(bool)
    residual_hits = wide[(f"hit_{side}", "residual")].astype(bool)
    categories.append(((raw_hits & ~residual_hits).sum(), (raw_hits & residual_hits).sum(), (~raw_hits & residual_hits).sum()))
categories = np.array(categories)
left = np.zeros(len(SIDES))
for c, (label, color) in enumerate([("raw only", COLORS["raw"]), ("both", "#555555"), ("residual only", COLORS["residual"])]):
    ax.barh(x, categories[:, c], left=left, color=color, label=label, edgecolor="white")
    for xi, l, n in zip(x, left, categories[:, c]):
        if n >= 150:
            ax.text(l + n / 2, xi, f"{n:,}", ha="center", va="center", fontsize=8, color="white")
        elif n > 0:  # too narrow for an inside label: write it above the bar
            ax.text(l + n / 2, xi + 0.45, f"{n:,}", ha="center", va="bottom", fontsize=8)
    left += categories[:, c]
ax.set_yticks(x, ["below", "above"])
ax.set_xlabel("hit genes")
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title("C   hit genes: raw vs residual", loc="left", fontsize=11, fontweight="bold")

# D: per-gene fraction below/above, raw vs residual
for s, side in enumerate(SIDES):
    ax = fig.add_subplot(grid[1, 2 + s])
    fx, fy = wide[(f"fraction_{side}", "raw")], wide[(f"fraction_{side}", "residual")]
    big = n_regions >= 10
    ax.scatter(fx[big], fy[big], s=3, color="#999999", alpha=0.4, rasterized=True)
    ax.plot([0, 1], [0, 1], color="#cccccc", linewidth=0.8)
    rho = st.spearmanr(fx[big], fy[big]).correlation
    ax.set_xlabel(f"fraction {side}: raw delta")
    ax.set_ylabel(f"fraction {side}: residuals")
    ax.set_title(f"D{s + 1}   per gene, {side}\n(genes \u2265 10 regions; Spearman {rho:.2f})", loc="left", fontsize=10, fontweight="bold")

# E: matched fold enrichment raw vs residual, sets significant in either mode
for s, side in enumerate(SIDES):
    ax = fig.add_subplot(grid[2, 2 * s:2 * s + 2])
    side_table = enrichment[(enrichment["side"] == side) & (enrichment["collection"] != "GO_BP")]
    paired = side_table.pivot_table(index=["collection", "gene_set"], columns="mode",
                                    values=["fold_enrichment_matched", "q_value_matched"])
    sig_raw = paired[("q_value_matched", "raw")] < 0.05
    sig_res = paired[("q_value_matched", "residual")] < 0.05
    for mask, label, color in [(~sig_raw & ~sig_res, "neither", "#dddddd"), (sig_raw & ~sig_res, "raw only", COLORS["raw"]),
                               (~sig_raw & sig_res, "residual only", COLORS["residual"]), (sig_raw & sig_res, "both", "#555555")]:
        ax.scatter(paired.loc[mask, ("fold_enrichment_matched", "raw")], paired.loc[mask, ("fold_enrichment_matched", "residual")],
                   s=12 if label == "neither" else 30, color=color, label=f"q < 0.05 {label} (n = {int(mask.sum())})", zorder=1 if label == "neither" else 3)
    for (collection, name), r in paired[sig_raw | sig_res].iterrows():
        short = name.replace("HALLMARK_", "").replace("REACTOME_", "").replace("KEGG_", "").replace("_", " ").lower()[:32]
        ax.annotate(short, (r[("fold_enrichment_matched", "raw")], r[("fold_enrichment_matched", "residual")]), fontsize=6,
                    xytext=(3, 2), textcoords="offset points")
    lim = [0, np.nanmax(paired["fold_enrichment_matched"].to_numpy()) * 1.05]
    ax.plot(lim, lim, color="#cccccc", linewidth=0.8)
    ax.axhline(1, color="#eeeeee", linewidth=0.8)
    ax.axvline(1, color="#eeeeee", linewidth=0.8)
    ax.set_xlabel("fold enrichment, raw delta (matched)")
    ax.set_ylabel("fold enrichment, residuals (matched)")
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    ax.set_title(f"E{s + 1}   gene sets, {SIDE_LABELS[side]}\nHallmark, KEGG, Reactome, IntOGen; labels: q < 0.05 in either mode",
                 loc="left", fontsize=10, fontweight="bold")

for ax in fig.axes:
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Functional excess on raw delta (no model) vs on LinearRegression residuals (PRAD)\n"
             "same steps: nonfunctional mean \u00b1 1 SD interval, per-gene binomial test (BH q < 0.05), enrichment matched on regions per gene",
             fontsize=12, y=0.985)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/raw_vs_residual.{ext}", dpi=110, bbox_inches="tight")
print(f"written {OUT_DIR}/raw_vs_residual_gene_tests.tsv, raw_vs_residual_enrichment.tsv, raw_vs_residual.pdf/.png")
