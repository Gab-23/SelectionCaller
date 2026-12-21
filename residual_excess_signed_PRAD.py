# Burner (18/12/2026): Gab's point 3 on the RESIDUALS (copy of section (3) of variance_change_and_signed_excess_PRAD.py,
# which used the observed delta; that script and its outputs are left untouched).
# Gab's choices (18/12/2026):
#   threshold = mean + 1 SD of |residual| of the NONFUNCTIONAL regions; a region is "beyond" if |residual| > threshold;
#   hyper / hypo = sign of the OBSERVED delta of a beyond region (delta > 0 hyper, delta < 0 hypo);
#   baseline per sign = fraction of ALL nonfunctional regions that are beyond AND have that sign of observed delta.
# Rest as before: gene = METEOR ENST label -> GENCODE v45 gene (one gene per region); one-sided binomial per gene of its
# fraction (beyond and of that sign) vs the baseline; BH; hit q < Q_HIT; matched enrichment (regions per gene, N_BINS
# bins, N_PERMUTATIONS) in Hallmark, KEGG, Reactome, GO BP, IntOGen and DepMap PRAD essential.
# Residual = predicted - observed (out-of-fold), from significance_calls.tsv.
# Outputs: analyses/PRAD_METEOR/residual_excess_gene_tests.tsv, residual_excess_enrichment.tsv
# Run on the cluster from the project folder with the pilot env:  python - < residual_excess_signed_PRAD.py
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

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
N_BOOT = 2000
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
rng = np.random.default_rng(SEED)

functional = pd.read_csv(CALLS.format(DATASET_ID, "functional_ge2"), sep="\t", index_col=0)
nonfunctional = pd.read_csv(CALLS.format(DATASET_ID, "nonfunctional"), sep="\t", index_col=0)

# ================= (3) excess on |residual|, split by the sign of the observed delta
nf_abs_residual = nonfunctional["residual"].abs()
threshold = nf_abs_residual.mean() + nf_abs_residual.std()
nf_beyond = nf_abs_residual > threshold
baseline = {"hyper": (nf_beyond & (nonfunctional["observation"] > 0)).mean(),
            "hypo": (nf_beyond & (nonfunctional["observation"] < 0)).mean()}
print(f"(3) nonfunctional |residual|: mean {nf_abs_residual.mean():.4f}, SD {nf_abs_residual.std():.4f}; "
      f"threshold |residual| > {threshold:.4f}; nonfunctional beyond: {nf_beyond.mean():.4f}")
print(f"nonfunctional baseline fractions (beyond and sign of observed delta): hyper {baseline['hyper']:.4f}, hypo {baseline['hypo']:.4f}; "
      f"regions with delta == 0 (no sign): {(nonfunctional['observation'] == 0).sum():,}")

matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
regions = functional.join(matrix, how="left")
if regions["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")
regions["beyond"] = regions["residual"].abs() > threshold
regions["hyper"] = regions["beyond"] & (regions["observation"] > 0)
regions["hypo"] = regions["beyond"] & (regions["observation"] < 0)
# sign of the residual among beyond regions (residual < 0 = more methylated than predicted), for reference only
beyond = regions[regions["beyond"]]
print(f"functional beyond: {regions['beyond'].mean():.4f} ({regions['beyond'].mean() / nf_beyond.mean():.2f}x nonfunctional); "
      f"among them residual < 0: hyper {(beyond.loc[beyond['hyper'], 'residual'] < 0).mean():.3f}, "
      f"hypo {(beyond.loc[beyond['hypo'], 'residual'] < 0).mean():.3f}")
print(f"functional regions: {len(regions):,}; delta > 0: {(regions['observation'] > 0).mean():.3f}; beyond: "
      f"hyper {regions['hyper'].mean():.4f} ({regions['hyper'].mean() / baseline['hyper']:.2f}x nonfunctional), "
      f"hypo {regions['hypo'].mean():.4f} ({regions['hypo'].mean() / baseline['hypo']:.2f}x nonfunctional)")
regions["transcript_id"] = regions["clusterID"].str.split("_").str[0]

transcript_to_gene = {}
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 9)
        if fields[2] != "transcript":
            continue
        transcript = re.search(r'transcript_id "([^".]+)', fields[8]).group(1)
        transcript_to_gene[transcript] = re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
regions["gene_name"] = regions["transcript_id"].map(transcript_to_gene)
print(f"regions whose transcript is not in GENCODE v45: {regions['gene_name'].isna().sum():,} (left out of the gene tests)")
regions = regions.dropna(subset=["gene_name"])

SIDES = ["hyper", "hypo"]
genes = regions.groupby("gene_name").agg(n_regions=("residual", "size"), n_hyper=("hyper", "sum"), n_hypo=("hypo", "sum")).reset_index()
for side in SIDES:
    genes[f"fraction_{side}"] = genes[f"n_{side}"] / genes["n_regions"]
    genes[f"p_{side}"] = st.binom.sf(genes[f"n_{side}"] - 1, genes["n_regions"], baseline[side])
    genes[f"q_{side}"] = multipletests(genes[f"p_{side}"], method="fdr_bh")[1]
    genes[f"hit_{side}"] = genes[f"q_{side}"] < Q_HIT
essential = set(pd.read_csv("resources/DepMap/essential/PRAD_Male_0.5_4_v45.bed", sep="\t", header=None)[3])
intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
prad_drivers = set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"])
genes["is_essential"] = genes["gene_name"].isin(essential)
genes["is_PRAD_driver"] = genes["gene_name"].isin(prad_drivers)
genes.to_csv(f"{OUT_DIR}/residual_excess_gene_tests.tsv", sep="\t", index=False)
print(f"genes tested: {len(genes):,}; hits (q < {Q_HIT}): hyper {genes['hit_hyper'].sum():,}, hypo {genes['hit_hypo'].sum():,}, "
      f"both {(genes['hit_hyper'] & genes['hit_hypo']).sum():,}")
for side in SIDES:
    hits = genes[genes[f"hit_{side}"]].sort_values(f"q_{side}")
    print(f"{side}: top 30 hit genes: {' '.join(hits['gene_name'].head(30))}")
    print(f"{side}: PRAD drivers among hits: {' '.join(sorted(hits.loc[hits['is_PRAD_driver'], 'gene_name']))}")

# ---- matched enrichment (same procedure as before)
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
gmt = {}
for collection, path in GMT_FILES.items():
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            gmt[fields[0]] = set(fields[2:])
            add_set(collection, fields[0], gmt[fields[0]])
gmt["PRAD_drivers"], gmt["drivers_any_cancer"], gmt["PRAD_essential"] = prad_drivers, set(intogen["SYMBOL"]), essential
add_set("IntOGen", "PRAD_drivers", prad_drivers)
add_set("IntOGen", "drivers_any_cancer", set(intogen["SYMBOL"]))
add_set("DepMap", "PRAD_essential", essential)
membership = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(set_names), n_genes))
set_sizes = np.array([s[2] for s in set_names])
genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
bin_members = [np.where(genes["regions_bin"].to_numpy() == b)[0] for b in sorted(genes["regions_bin"].unique())]
results = []
for side in SIDES:
    hit_vector = genes[f"hit_{side}"].to_numpy().astype(np.float32)
    n_hits = int(hit_vector.sum())
    observed = membership @ hit_vector
    n_greater_or_equal = np.zeros(len(set_names))
    permuted_sum = np.zeros(len(set_names))
    for start in range(0, N_PERMUTATIONS, BATCH):
        n_batch = min(BATCH, N_PERMUTATIONS - start)
        permuted_hits = np.zeros((n_genes, n_batch), dtype=np.float32)
        for members in bin_members:   # shuffle hit labels within each bin of regions per gene
            permuted_hits[members, :] = rng.permuted(np.tile(hit_vector[members][:, None], (1, n_batch)), axis=0)
        permuted_overlap = membership @ permuted_hits
        n_greater_or_equal += (permuted_overlap >= observed[:, None] - 1e-9).sum(axis=1)
        permuted_sum += permuted_overlap.sum(axis=1)
    expected = permuted_sum / N_PERMUTATIONS
    p_matched = (1 + n_greater_or_equal) / (1 + N_PERMUTATIONS)
    p_hyper = st.hypergeom.sf(observed - 1, n_genes, set_sizes, n_hits)
    hit_names = set(genes.loc[genes[f"hit_{side}"], "gene_name"])
    for k, (collection, name, size) in enumerate(set_names):
        results.append({"side": side, "collection": collection, "gene_set": name, "set_size_in_background": size,
                        "n_hits": n_hits, "overlap": int(observed[k]), "expected_matched": expected[k],
                        "fold_enrichment_matched": observed[k] / expected[k] if expected[k] > 0 else np.nan,
                        "p_value_matched": p_matched[k], "p_value_unmatched": p_hyper[k],
                        "overlap_genes": ",".join(sorted(hit_names & gmt[name]))})
enrichment = pd.DataFrame(results)
for column in ["matched", "unmatched"]:
    enrichment[f"q_value_{column}"] = np.nan
    for _, index in enrichment.groupby(["side", "collection"]).groups.items():
        enrichment.loc[index, f"q_value_{column}"] = multipletests(enrichment.loc[index, f"p_value_{column}"], method="fdr_bh")[1]
enrichment = enrichment.sort_values(["side", "collection", "p_value_matched"])
enrichment.to_csv(f"{OUT_DIR}/residual_excess_enrichment.tsv", sep="\t", index=False)
print(f"\nminimum p with {N_PERMUTATIONS} permutations: {1 / (1 + N_PERMUTATIONS):.0e}")
print("sets with q_matched < 0.05:")
print(enrichment[enrichment["q_value_matched"] < 0.05].groupby(["side", "collection"]).size().to_string())
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
for side in SIDES:
    block = enrichment[(enrichment["side"] == side) & ((enrichment["q_value_matched"] < 0.05) | enrichment["collection"].isin(UNFILTERED))]
    block = block[block["collection"] != "GO_BP"].sort_values("p_value_matched")
    print(f"\n{side}: non-GO sets with q_matched < 0.05 (+ IntOGen / DepMap always)")
    print(block[["collection", "gene_set", "set_size_in_background", "overlap", "expected_matched", "fold_enrichment_matched",
                 "q_value_matched", "q_value_unmatched"]].to_string(index=False, float_format=lambda x: "%.3g" % x))
    go = enrichment[(enrichment["side"] == side) & (enrichment["collection"] == "GO_BP")].head(12)
    print(f"{side}: top GO BP")
    print(go[["gene_set", "overlap", "expected_matched", "fold_enrichment_matched", "q_value_matched"]].to_string(index=False, float_format=lambda x: "%.3g" % x))
print("done")
