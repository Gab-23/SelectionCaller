# Burner (17/12/2026): "excess" analysis of the NONVARIABLE regions, on the RAW delta (no model) vs on the
# LinearRegression residuals (with model). Same scheme as functional_excess_raw_vs_residual_PRAD.py, except
# (Gab, 17/12):
#  - interval = mean +- 1 SD of the NONVARIABLE values themselves (raw delta, or residuals): nonvariable values almost
#    never leave the nonfunctional interval (3 regions with model, 69 without);
#  - nonvariable regions have no gene label (NV_chr...): they are assigned to GENCODE v45 protein-coding gene bodies by
#    overlap (as in nonvariable_essential_PRAD.py); a region overlapping several genes counts in each.
#  - DepMap PRAD essential genes are tested as an extra gene set (no size filter, like IntOGen).
# Steps, in both modes:
#  1. per region: "below" / "above" the interval, same meaning in both modes:
#       raw:      below = delta < lower bound (more methylation loss in the tumour than typical nonvariable regions)
#       residual: below = observed delta below predicted (residual = predicted - observed > upper bound)
#  2. per gene: one-sided binomial test of its fraction below (above, any) vs the fraction over all region-gene pairs;
#     BH; hits q < Q_HIT
#  3. enrichment of the hits, background matched on regions per gene (hit labels shuffled within N_BINS quantile bins,
#     N_PERMUTATIONS permutations), BH within collection; plain hypergeometric kept for comparison.
# Caveat: regions of a gene are not independent (neighbouring CpGs), so per-gene q-values are optimistic.
# Inputs : significance_calls.tsv (nonvariable), nonvariable feature matrix (binID -> clusterID), METEOR nonvariable
#          delta file (coordinates), GENCODE v45 GTF, IntOGen compendium, resources/MSigDB/*.gmt, DepMap essential BED
# Outputs: analyses/PRAD_METEOR/nonvariable_raw_vs_residual_gene_tests.tsv, nonvariable_raw_vs_residual_enrichment.tsv,
#          nonvariable_raw_vs_residual.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < nonvariable_raw_vs_residual_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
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
CALLS = f"results/ML/{DATASET_ID}_nonvariable/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
Q_HIT = 0.05
N_BINS = 20
N_PERMUTATIONS = 100000
BATCH = 1000
MIN_SET, MAX_SET = 10, 500
SEED = 1
GMT_FILES = {
    "Hallmark": "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt",
    "KEGG": "resources/MSigDB/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
    "Reactome": "resources/MSigDB/c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "GO_BP": "resources/MSigDB/c5.go.bp.v2024.1.Hs.symbols.gmt",
}
UNFILTERED = {"IntOGen", "DepMap"}
MODES = ["raw", "residual"]
SIDES = ["any", "below", "above"]
SIDE_LABELS = {"any": "outside (either side)", "below": "observed delta below (raw: below typical; residual: below predicted)",
               "above": "observed delta above (raw: above typical; residual: above predicted)"}
MODE_COLORS = {"raw": "#7f8c8d", "residual": "#00b894"}

# ---- nonvariable regions: residual, observed delta, coordinates
calls = pd.read_csv(CALLS, sep="\t", index_col=0)
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_nonvariable", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
regions = calls.join(matrix, how="left")
if regions["clusterID"].isna().any():
    raise ValueError("some nonvariable binIDs have no clusterID in the feature matrix")
meteor = pd.read_csv("resources/METEOR/nonvariable/delta_N_vs_T.tsv", sep="\t", usecols=["clusterID", "chr", "start", "end", "delta"])
regions = regions.reset_index().merge(meteor, on="clusterID", how="left", validate="one_to_one")
if regions["chr"].isna().any():
    raise ValueError("some clusterIDs are missing from the METEOR nonvariable file")
max_difference = (regions["observation"] - regions["delta"]).abs().max()
if max_difference > 1e-9:
    raise ValueError(f"observation (pipeline) and delta (METEOR) differ by up to {max_difference}: clusterID join is wrong")
print(f"nonvariable regions with model results: {len(regions):,} (METEOR file: {len(meteor):,}; the difference was dropped by the dataset pipeline)")

# ---- below / above per mode, interval from the nonvariable values themselves
values = {"raw": regions["observation"], "residual": regions["residual"]}
intervals = {}
for mode in MODES:
    mean, sd = values[mode].mean(), values[mode].std()
    lower, upper = mean - sd, mean + sd
    intervals[mode] = (lower, upper)
    if mode == "raw":
        regions["below_raw"] = values[mode] < lower
        regions["above_raw"] = values[mode] > upper
    else:  # residual = predicted - observed: large residual = observed below predicted
        regions["below_residual"] = values[mode] > upper
        regions["above_residual"] = values[mode] < lower
    regions[f"any_{mode}"] = regions[f"below_{mode}"] | regions[f"above_{mode}"]
    print(f"{mode}: interval [{lower:.4f}, {upper:.4f}]; regions below {regions[f'below_{mode}'].mean():.3f}, "
          f"above {regions[f'above_{mode}'].mean():.3f}, outside {regions[f'any_{mode}'].mean():.3f}")

# ---- protein-coding gene bodies and overlap (same code as nonvariable_essential_PRAD.py)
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
flag_columns = [f"{side}_{mode}" for mode in MODES for side in SIDES]
pairs = pairs.join(regions[flag_columns], on="region")
print(f"nonvariable regions in >= 1 protein-coding gene body: {pairs['region'].nunique():,} of {len(regions):,}; "
      f"region-gene pairs: {len(pairs):,}")

# ---- per-gene binomial tests
genes = pairs.groupby("gene_name").agg(n_regions=("region", "size"), **{f"n_{c}": (c, "sum") for c in flag_columns}).reset_index()
baselines = {}
for mode in MODES:
    for side in SIDES:
        column = f"{side}_{mode}"
        baseline = genes[f"n_{column}"].sum() / genes["n_regions"].sum()
        baselines[column] = baseline
        genes[f"fraction_{column}"] = genes[f"n_{column}"] / genes["n_regions"]
        genes[f"p_{column}"] = st.binom.sf(genes[f"n_{column}"] - 1, genes["n_regions"], baseline)
        genes[f"q_{column}"] = multipletests(genes[f"p_{column}"], method="fdr_bh")[1]
        genes[f"hit_{column}"] = genes[f"q_{column}"] < Q_HIT
essential = set(pd.read_csv("resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed", sep="\t", header=None)[3])
intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
genes["is_essential"] = genes["gene_name"].isin(essential)
genes["is_PRAD_driver"] = genes["gene_name"].isin(set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"]))
genes.to_csv(f"{OUT_DIR}/nonvariable_raw_vs_residual_gene_tests.tsv", sep="\t", index=False)
print(f"genes tested: {len(genes):,}")
for side in SIDES:
    raw_hits, residual_hits = genes[f"hit_{side}_raw"], genes[f"hit_{side}_residual"]
    rho = st.spearmanr(genes[f"fraction_{side}_raw"], genes[f"fraction_{side}_residual"])[0]
    print(f"{side}: baseline raw {baselines[f'{side}_raw']:.3f} / residual {baselines[f'{side}_residual']:.3f}; hits raw {raw_hits.sum():,}, "
          f"residual {residual_hits.sum():,}, shared {(raw_hits & residual_hits).sum():,}; per-gene Spearman of fractions {rho:.2f}")

# ---- gene sets (sparse membership: sets x genes)
gene_index = {name: i for i, name in enumerate(genes["gene_name"])}
n_genes = len(genes)
set_names, rows, cols = [], [], []
def add_set(collection, name, members):
    indexes = sorted(gene_index[g] for g in members if g in gene_index)
    if collection not in UNFILTERED and not (MIN_SET <= len(indexes) <= MAX_SET):
        return
    for i in indexes:
        rows.append(len(set_names))
        cols.append(i)
    set_names.append((collection, name, len(indexes)))
for collection, path in GMT_FILES.items():
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            add_set(collection, fields[0], set(fields[2:]))
add_set("IntOGen", "PRAD_drivers", set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"]))
add_set("IntOGen", "drivers_any_cancer", set(intogen["SYMBOL"]))
add_set("DepMap", "PRAD_essential", essential)
membership = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(set_names), n_genes))
set_sizes = np.array([s[2] for s in set_names])
print(f"gene sets tested: {len(set_names):,}")

genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
bin_members = [np.where(genes["regions_bin"].to_numpy() == b)[0] for b in sorted(genes["regions_bin"].unique())]
rng = np.random.default_rng(SEED)
results = []
for mode in MODES:
    for side in SIDES:
        hit_vector = genes[f"hit_{side}_{mode}"].to_numpy().astype(np.float32)
        n_hits = int(hit_vector.sum())
        observed = membership @ hit_vector
        n_greater_or_equal = np.zeros(len(set_names))
        permuted_sum = np.zeros(len(set_names))
        for start in range(0, N_PERMUTATIONS, BATCH):
            n_batch = min(BATCH, N_PERMUTATIONS - start)
            permuted_hits = np.zeros((n_genes, n_batch), dtype=np.float32)
            # shuffle the hit labels within each bin of regions per gene (one independent shuffle per column)
            for members in bin_members:
                permuted_hits[members, :] = rng.permuted(np.tile(hit_vector[members][:, None], (1, n_batch)), axis=0)
            permuted_overlap = membership @ permuted_hits
            n_greater_or_equal += (permuted_overlap >= observed[:, None] - 1e-9).sum(axis=1)
            permuted_sum += permuted_overlap.sum(axis=1)
        expected_matched = permuted_sum / N_PERMUTATIONS
        p_matched = (1 + n_greater_or_equal) / (1 + N_PERMUTATIONS)
        p_hyper = st.hypergeom.sf(observed - 1, n_genes, set_sizes, n_hits)
        for k, (collection, name, size) in enumerate(set_names):
            results.append({"mode": mode, "side": side, "collection": collection, "gene_set": name,
                            "set_size_in_background": size, "n_hits": n_hits, "overlap": int(observed[k]),
                            "expected_matched": expected_matched[k],
                            "fold_enrichment_matched": observed[k] / expected_matched[k] if expected_matched[k] > 0 else np.nan,
                            "p_value_matched": p_matched[k],
                            "expected_unmatched": n_hits * size / n_genes, "p_value_unmatched": p_hyper[k]})
        print(f"{mode} {side}: done ({n_hits:,} hits)")
enrichment = pd.DataFrame(results)
for column in ["matched", "unmatched"]:
    enrichment[f"q_value_{column}"] = np.nan
    for _, index in enrichment.groupby(["mode", "side", "collection"]).groups.items():
        enrichment.loc[index, f"q_value_{column}"] = multipletests(enrichment.loc[index, f"p_value_{column}"], method="fdr_bh")[1]
enrichment = enrichment.sort_values(["mode", "side", "collection", "p_value_matched"])
enrichment.to_csv(f"{OUT_DIR}/nonvariable_raw_vs_residual_enrichment.tsv", sep="\t", index=False)
print(f"minimum attainable p with {N_PERMUTATIONS} permutations: {1 / (1 + N_PERMUTATIONS):.1e}")
print("sets with matched q < 0.05:")
print(enrichment[enrichment["q_value_matched"] < 0.05].groupby(["side", "collection", "mode"]).size().unstack(fill_value=0).to_string())
pd.set_option("display.width", 250)
focus = enrichment[enrichment["collection"].isin(UNFILTERED)]
print(focus[["mode", "side", "gene_set", "set_size_in_background", "overlap", "expected_matched", "fold_enrichment_matched",
             "q_value_matched", "expected_unmatched", "q_value_unmatched"]].to_string(index=False, float_format=lambda x: "%.3g" % x))
wide = enrichment.pivot_table(index=["side", "collection", "gene_set"], columns="mode", values=["fold_enrichment_matched", "q_value_matched", "overlap"])
for side in SIDES:
    block = wide.loc[side]
    significant = block[(block[("q_value_matched", "raw")] < 0.05) | (block[("q_value_matched", "residual")] < 0.05)].copy()
    significant["best_q"] = significant[[("q_value_matched", "raw"), ("q_value_matched", "residual")]].min(axis=1)
    print(f"\n{side}: top sets (q < 0.05 in either mode)")
    print(significant.sort_values("best_q").head(25).drop(columns="best_q").to_string(float_format=lambda x: "%.3g" % x))

# ---- figure: (A) distributions with intervals; (B) hit counts; (C-E) top sets per side, matched fold in both modes
fig = plt.figure(figsize=(18, 15))
grid = fig.add_gridspec(2, 3, height_ratios=[1, 2.6])
for i, mode in enumerate(MODES):
    ax = fig.add_subplot(grid[0, i])
    x = values[mode]
    ax.hist(x, bins=np.linspace(x.quantile(0.0005), x.quantile(0.9995), 120), color=MODE_COLORS[mode], alpha=0.8)
    for bound in intervals[mode]:
        ax.axvline(bound, color="#333333", linestyle="--", linewidth=1)
    ax.set_xlabel("observed delta" if mode == "raw" else "residual = predicted - observed delta")
    ax.set_ylabel("regions")
    ax.set_title(f"({'A' if mode == 'raw' else 'B'}) {mode}: interval mean \u00b1 1 SD = [{intervals[mode][0]:.4f}, {intervals[mode][1]:.4f}]",
                 loc="left", fontsize=10)
ax = fig.add_subplot(grid[0, 2])
x_positions = np.arange(len(SIDES))
for offset, mode in [(-0.27, "raw"), (0, "residual")]:
    counts = [genes[f"hit_{s}_{mode}"].sum() for s in SIDES]
    ax.bar(x_positions + offset, counts, 0.26, color=MODE_COLORS[mode], label=f"{mode} hits")
shared = [(genes[f"hit_{s}_raw"] & genes[f"hit_{s}_residual"]).sum() for s in SIDES]
ax.bar(x_positions + 0.27, shared, 0.26, color="#34495e", label="shared")
ax.set_xticks(x_positions, SIDES)
ax.set_ylabel(f"hit genes (q < {Q_HIT}) of {n_genes:,}")
ax.legend(frameon=False, fontsize=8)
ax.set_title("(C) hit genes per side", loc="left", fontsize=10)
for i, side in enumerate(SIDES):
    ax = fig.add_subplot(grid[1, i])
    block = wide.loc[side]
    best = block[[("q_value_matched", "raw"), ("q_value_matched", "residual")]].min(axis=1)
    top = best[best < 0.05].sort_values().head(25).index
    special = [k for k in block.index if k[0] in UNFILTERED and k not in top]
    top = list(top) + special
    y = np.arange(len(top))[::-1]
    for offset, mode in [(0.15, "raw"), (-0.15, "residual")]:
        folds = block.loc[top, ("fold_enrichment_matched", mode)].to_numpy()
        q = block.loc[top, ("q_value_matched", mode)].to_numpy()
        ax.scatter(folds, y + offset, s=36, marker="o", facecolors=np.where(q < 0.05, MODE_COLORS[mode], "white"),
                   edgecolors=MODE_COLORS[mode], linewidths=1.3, label=mode, zorder=3)
    ax.axvline(1, color="#999999", linewidth=0.8)
    ax.set_yticks(y, [f"{k[0]}: {k[1][:45]}" for k in top], fontsize=7)
    ax.set_xlabel("fold enrichment (matched on regions per gene)")
    ax.set_title(f"({'DEF'[i]}) {side}: top sets by q in either mode\nfilled = q < 0.05; DepMap/IntOGen always shown", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Nonvariable CpG clusters: genes with an excess of regions outside mean \u00b1 1 SD of the nonvariable values, raw delta vs LinearRegression residuals\n"
             f"regions assigned to protein-coding gene bodies; per-gene binomial, hit q < {Q_HIT}; enrichment matched on regions per gene "
             f"({N_BINS} bins, {N_PERMUTATIONS:,} permutations)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/nonvariable_raw_vs_residual.{ext}", dpi=100)
print(f"written {OUT_DIR}/nonvariable_raw_vs_residual_gene_tests.tsv, nonvariable_raw_vs_residual_enrichment.tsv, nonvariable_raw_vs_residual.pdf/.png")
