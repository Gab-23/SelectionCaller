# Burner (17/12/2026): COLLAPSED version of nonvariable_overpredicted_GO_PRAD.py. Clustered genes whose bodies overlap
# (e.g. PCDHG, UGT1A: variable first exons + shared constant exons) carry the same regions and were counted as many
# independent genes. Here genes are merged into one unit when they share >= MIN_SHARED of the regions of the smaller
# gene (transitive: connected components). A unit counts once in the per-gene test, the background and each GO set
# (member if any of its genes is). Everything else is unchanged.
# Original description: GO BP enrichment of the genes whose NONVARIABLE regions are most OVER-PREDICTED by the
# NONFUNCTIONAL LinearRegression model (neutral reference; mean of its 5 cv_plus models, out-of-sample for nonvariable).
#  - over-prediction per region = |predicted delta| - |observed delta| (delta = 0 means no tumour-vs-normal change)
#  - "most over-predicted" = top TOP_FRACTION of nonvariable regions by that score
#  - regions -> GENCODE v45 protein-coding gene bodies by overlap (a region in several genes counts in each, as before)
#  - per gene: one-sided binomial of its fraction of top regions vs the fraction over all region-gene pairs; BH; hit q < Q_HIT
#  - GO BP enrichment of the hits, matched on regions per gene (N_BINS bins, N_PERMUTATIONS permutations), BH; hypergeometric kept
# Note: observed |delta| of nonvariable regions is ~0, so the score is driven by |predicted| (Spearman printed).
# Outputs: analyses/PRAD_METEOR/nonvariable_overpredicted_collapsed_unit_tests.tsv, nonvariable_overpredicted_GO_collapsed.tsv, .pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < nonvariable_overpredicted_GO_collapsed_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
import gzip
import re
import joblib
import numpy as np
import pandas as pd
import scipy.stats as st
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
MODELS = f"results/ML/{DATASET_ID}_nonfunctional/genome_wide/all/target/delta/significance/0.1/cv_plus_models/{{}}.pkl"
OUT_DIR = "analyses/PRAD_METEOR"
TOP_FRACTION = 0.10
Q_HIT = 0.05
N_BINS = 20
N_PERMUTATIONS = 100000
BATCH = 1000
MIN_SET, MAX_SET = 10, 500
SEED = 1
MIN_SHARED = 0.5   # merge two genes if they share >= this fraction of the regions of the smaller one
GMT_FILES = {"GO_BP": "resources/MSigDB/c5.go.bp.v2024.1.Hs.symbols.gmt"}
UNFILTERED = set()

# ---- predictions of the nonfunctional model on the nonvariable regions
pipes = [joblib.load(MODELS.format(fold)) for fold in range(5)]
names = list(pipes[0].named_steps["imputation"].feature_names_in_)
regions = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_nonvariable", sep="\t", usecols=["binID", "clusterID", "delta"] + names)
regions["predicted"] = np.mean([pipe.predict(regions[names]) for pipe in pipes], axis=0)
regions = regions[["binID", "clusterID", "delta", "predicted"]]
meteor = pd.read_csv("resources/METEOR/nonvariable/delta_N_vs_T.tsv", sep="\t", usecols=["clusterID", "chr", "start", "end"])
regions = regions.merge(meteor, on="clusterID", how="left", validate="one_to_one")
if regions["chr"].isna().any():
    raise ValueError("some clusterIDs are missing from the METEOR nonvariable file")
regions["overprediction"] = regions["predicted"].abs() - regions["delta"].abs()
threshold = regions["overprediction"].quantile(1 - TOP_FRACTION)
regions["top"] = regions["overprediction"] > threshold
print(f"nonvariable regions: {len(regions):,}; over-predicted (|pred| > |obs|): {(regions['overprediction'] > 0).mean():.3f}; "
      f"top {TOP_FRACTION:.0%} threshold {threshold:.4f}")
print(f"Spearman(overprediction, |predicted|) = {st.spearmanr(regions['overprediction'], regions['predicted'].abs())[0]:.3f}; "
      f"Spearman(overprediction, -|observed|) = {st.spearmanr(regions['overprediction'], -regions['delta'].abs())[0]:.3f}")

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
pairs["top"] = regions.loc[pairs["region"], "top"].to_numpy()
print(f"regions in >= 1 protein-coding gene body: {pairs['region'].nunique():,}; region-gene pairs: {len(pairs):,}")

# ---- collapse clustered genes into units
gene_list = sorted(pairs["gene_name"].unique())
gene_position = {g: i for i, g in enumerate(gene_list)}
regions_per_gene = pairs.groupby("gene_name").size()
multi = pairs[pairs.duplicated("region", keep=False)][["region", "gene_name"]]
shared = multi.merge(multi, on="region")
shared = shared[shared["gene_name_x"] < shared["gene_name_y"]].groupby(["gene_name_x", "gene_name_y"]).size().rename("n_shared").reset_index()
smaller = np.minimum(regions_per_gene[shared["gene_name_x"]].to_numpy(), regions_per_gene[shared["gene_name_y"]].to_numpy())
edges = shared[shared["n_shared"] / smaller >= MIN_SHARED]
graph = sp.coo_matrix((np.ones(len(edges)), ([gene_position[g] for g in edges["gene_name_x"]], [gene_position[g] for g in edges["gene_name_y"]])),
                      shape=(len(gene_list), len(gene_list)))
n_units, labels = connected_components(graph, directed=False)
unit_members = pd.Series(gene_list).groupby(labels).apply(list)
unit_name = {u: "|".join(m) for u, m in unit_members.items()}
gene_to_unit = {g: unit_name[labels[i]] for i, g in enumerate(gene_list)}
merged_units = {u: m for u, m in unit_members.items() if len(m) > 1}
print(f"collapsing: {len(gene_list):,} genes -> {n_units:,} units; {len(merged_units):,} units contain > 1 gene "
      f"({sum(len(m) for m in merged_units.values()):,} genes); largest units:")
for members in sorted(merged_units.values(), key=len, reverse=True)[:12]:
    print(f"  {len(members)} genes: {', '.join(members[:25])}")
pairs["gene_name"] = pairs["gene_name"].map(gene_to_unit)
pairs = pairs.drop_duplicates(["region", "gene_name"])

genes = pairs.groupby("gene_name").agg(n_regions=("region", "size"), n_top=("top", "sum")).reset_index()
baseline = genes["n_top"].sum() / genes["n_regions"].sum()
genes["fraction_top"] = genes["n_top"] / genes["n_regions"]
genes["p"] = st.binom.sf(genes["n_top"] - 1, genes["n_regions"], baseline)
genes["q"] = multipletests(genes["p"], method="fdr_bh")[1]
genes["hit"] = genes["q"] < Q_HIT
genes = genes.sort_values("q").reset_index(drop=True)
genes.to_csv(f"{OUT_DIR}/nonvariable_overpredicted_collapsed_unit_tests.tsv", sep="\t", index=False)
print(f"baseline fraction of top regions in units: {baseline:.4f}; units tested {len(genes):,}; hits {genes['hit'].sum():,}")
print("top 40 hit genes: " + " ".join(genes.loc[genes["hit"], "gene_name"].head(40)))

# ---- gene sets (sparse membership: sets x genes)
unit_index = {name: i for i, name in enumerate(genes["gene_name"])}
gene_index = {g: unit_index[u] for g, u in gene_to_unit.items() if u in unit_index}   # gene -> its unit's position
n_genes = len(genes)
set_names, rows, cols = [], [], []
def add_set(collection, name, members):
    indexes = sorted({gene_index[g] for g in members if g in gene_index})   # a unit counts once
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
membership = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(set_names), n_genes))
set_sizes = np.array([s[2] for s in set_names])
print(f"gene sets tested: {len(set_names):,}")

genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
bin_members = [np.where(genes["regions_bin"].to_numpy() == b)[0] for b in sorted(genes["regions_bin"].unique())]
rng = np.random.default_rng(SEED)
results = []
mode, side = "overpredicted", "top"
hit_vector = genes["hit"].to_numpy().astype(np.float32)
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
enrichment = pd.DataFrame(results).drop(columns=["mode", "side"])
for column in ["matched", "unmatched"]:
    enrichment[f"q_value_{column}"] = multipletests(enrichment[f"p_value_{column}"], method="fdr_bh")[1]
enrichment = enrichment.sort_values(["p_value_matched", "p_value_unmatched"])
# hit genes in each set (for checking clustered families)
hit_units = genes.loc[genes["hit"], "gene_name"]
gmt = {}
with open(GMT_FILES["GO_BP"]) as f:
    for line in f:
        fields = line.rstrip("\n").split("\t")
        gmt[fields[0]] = fields[2:]
enrichment["overlap_units"] = [",".join(sorted(u for u in hit_units if set(u.split("|")) & set(gmt[n]))) for n in enrichment["gene_set"]]
enrichment.to_csv(f"{OUT_DIR}/nonvariable_overpredicted_GO_collapsed.tsv", sep="\t", index=False)
print(f"GO BP sets: q_matched < 0.05: {(enrichment['q_value_matched'] < 0.05).sum()}; q_unmatched < 0.05: {(enrichment['q_value_unmatched'] < 0.05).sum()}")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 90)
print(enrichment.head(40)[["gene_set", "set_size_in_background", "overlap", "expected_matched", "fold_enrichment_matched",
                           "q_value_matched", "q_value_unmatched", "overlap_units"]].to_string(index=False, float_format=lambda x: "%.3g" % x))

top = enrichment[enrichment["q_value_matched"] < 0.05].head(30)
if len(top):
    fig, ax = plt.subplots(figsize=(10, 0.32 * len(top) + 1.8))
    y = np.arange(len(top))[::-1]
    ax.scatter(top["fold_enrichment_matched"], y, s=20 + 4 * top["overlap"], color="#00b894", edgecolors="#333333", linewidths=0.6)
    ax.axvline(1, color="#999999", linewidth=0.8)
    ax.set_yticks(y, [f"{n.replace('GOBP_', '')[:60]} ({o})" for n, o in zip(top["gene_set"], top["overlap"])], fontsize=7)
    ax.set_xlabel("fold enrichment (matched on regions per gene); dot size = hit units in the set")
    ax.set_title(f"GO BP enrichment of genes with an excess of the most over-predicted nonvariable regions\n"
                 f"(top {TOP_FRACTION:.0%} of |pred| - |obs|, nonfunctional LR model; {genes['hit'].sum():,} hit units of {len(genes):,}; clustered genes collapsed (shared >= {MIN_SHARED:.0%} of regions); q_matched < 0.05)",
                 fontsize=9, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{OUT_DIR}/nonvariable_overpredicted_GO_collapsed.{ext}", dpi=110)
if not len(top):
    print("no GO BP set with q_matched < 0.05: no figure of significant sets; plotting the top 20 by p instead")
    top = enrichment.head(20)
    fig, ax = plt.subplots(figsize=(10, 0.32 * len(top) + 1.8))
    y = np.arange(len(top))[::-1]
    ax.scatter(top["fold_enrichment_matched"], y, s=20 + 4 * top["overlap"], facecolors="white", edgecolors="#00b894", linewidths=1.3)
    ax.axvline(1, color="#999999", linewidth=0.8)
    ax.set_yticks(y, [f"{n.replace('GOBP_', '')[:60]} ({o}; q {q:.2f})" for n, o, q in zip(top["gene_set"], top["overlap"], top["q_value_matched"])], fontsize=7)
    ax.set_xlabel("fold enrichment (matched on regions per unit); dot size = hit units in the set")
    ax.set_title(f"GO BP, most over-predicted nonvariable regions, clustered genes collapsed:\nNO set with q_matched < 0.05; "
                 f"top 20 sets by p shown (open dots = not significant);\n{genes['hit'].sum():,} hit units of {len(genes):,}", fontsize=9, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{OUT_DIR}/nonvariable_overpredicted_GO_collapsed.{ext}", dpi=110)
print("done")
