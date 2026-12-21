# Burner (17/12/2026), two of Gab's points:
# (1) does the LinearRegression model WIDEN the variance gap between functional_ge2 and nonfunctional?
#     ratio_raw = var(delta functional) / var(delta nonfunctional); ratio_residual = same on the out-of-fold residuals.
#     Paired bootstrap (N_BOOT): regions resampled with replacement within each set, the SAME resampled regions give
#     the raw and the residual variance; CI of ratio_residual - ratio_raw and of ratio_residual / ratio_raw.
# (3) hyper- and hypomethylated functional regions beyond the NONFUNCTIONAL regions of the same sign:
#     hyper: delta > 0; threshold = mean + 1 SD of nonfunctional delta among nonfunctional regions with delta > 0
#     hypo:  delta < 0; threshold = mean - 1 SD of nonfunctional delta among nonfunctional regions with delta < 0
#     baseline = fraction of ALL nonfunctional regions beyond the threshold; per gene (METEOR ENST label -> GENCODE v45
#     gene, one gene per region) one-sided binomial of its fraction beyond vs baseline; BH; hit q < Q_HIT;
#     matched enrichment (regions per gene, N_BINS bins, N_PERMUTATIONS) in Hallmark, KEGG, Reactome, GO BP,
#     IntOGen and DepMap PRAD essential. Raw delta only (hyper/hypo are defined on delta).
# Outputs: analyses/PRAD_METEOR/variance_change_bootstrap.tsv, signed_excess_gene_tests.tsv, signed_excess_enrichment.tsv
# Run on the cluster from the project folder with the pilot env:  python - < variance_change_and_signed_excess_PRAD.py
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

# ================= (1) paired bootstrap of the variance ratio, raw vs residual
def ratios(f_raw, f_res, n_raw, n_res):
    return np.var(f_raw, ddof=1) / np.var(n_raw, ddof=1), np.var(f_res, ddof=1) / np.var(n_res, ddof=1)

f_raw, f_res = functional["observation"].to_numpy(), functional["residual"].to_numpy()
n_raw, n_res = nonfunctional["observation"].to_numpy(), nonfunctional["residual"].to_numpy()
ratio_raw, ratio_res = ratios(f_raw, f_res, n_raw, n_res)
boot = []
for _ in range(N_BOOT):
    fi = rng.integers(0, len(f_raw), len(f_raw))
    ni = rng.integers(0, len(n_raw), len(n_raw))
    boot.append(ratios(f_raw[fi], f_res[fi], n_raw[ni], n_res[ni]))
boot = np.array(boot)
difference = boot[:, 1] - boot[:, 0]
fold = boot[:, 1] / boot[:, 0]
variance_table = pd.DataFrame([{
    "ratio_raw": ratio_raw, "ratio_raw_CI_low": np.quantile(boot[:, 0], 0.025), "ratio_raw_CI_high": np.quantile(boot[:, 0], 0.975),
    "ratio_residual": ratio_res, "ratio_residual_CI_low": np.quantile(boot[:, 1], 0.025), "ratio_residual_CI_high": np.quantile(boot[:, 1], 0.975),
    "difference": ratio_res - ratio_raw, "difference_CI_low": np.quantile(difference, 0.025), "difference_CI_high": np.quantile(difference, 0.975),
    "fold_change": ratio_res / ratio_raw, "fold_CI_low": np.quantile(fold, 0.025), "fold_CI_high": np.quantile(fold, 0.975),
    "bootstrap_fraction_difference_le_0": (difference <= 0).mean(), "n_boot": N_BOOT}])
variance_table.to_csv(f"{OUT_DIR}/variance_change_bootstrap.tsv", sep="\t", index=False)
print("(1) variance ratio functional / nonfunctional, raw vs residual (paired bootstrap):")
print(variance_table.T.to_string(header=False, float_format=lambda x: "%.4g" % x))
print(f"SD raw: functional {f_raw.std(ddof=1):.4f}, nonfunctional {n_raw.std(ddof=1):.4f}; "
      f"SD residual: functional {f_res.std(ddof=1):.4f}, nonfunctional {n_res.std(ddof=1):.4f}")

# ================= (3) signed excess beyond the nonfunctional regions of the same sign
nf_delta = nonfunctional["observation"]
nf_hyper, nf_hypo = nf_delta[nf_delta > 0], nf_delta[nf_delta < 0]
threshold = {"hyper": nf_hyper.mean() + nf_hyper.std(), "hypo": nf_hypo.mean() - nf_hypo.std()}
baseline = {"hyper": (nf_delta > threshold["hyper"]).mean(), "hypo": (nf_delta < threshold["hypo"]).mean()}
print(f"\n(3) nonfunctional regions: hyper {len(nf_hyper):,} (mean {nf_hyper.mean():.4f}, SD {nf_hyper.std():.4f}), "
      f"hypo {len(nf_hypo):,} (mean {nf_hypo.mean():.4f}, SD {nf_hypo.std():.4f})")
print(f"thresholds: hyper delta > {threshold['hyper']:.4f}, hypo delta < {threshold['hypo']:.4f}; "
      f"nonfunctional baseline fractions beyond: hyper {baseline['hyper']:.4f}, hypo {baseline['hypo']:.4f}")

matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
regions = functional.join(matrix, how="left")
if regions["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")
regions["hyper"] = regions["observation"] > threshold["hyper"]
regions["hypo"] = regions["observation"] < threshold["hypo"]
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
genes.to_csv(f"{OUT_DIR}/signed_excess_gene_tests.tsv", sep="\t", index=False)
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
enrichment.to_csv(f"{OUT_DIR}/signed_excess_enrichment.tsv", sep="\t", index=False)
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
