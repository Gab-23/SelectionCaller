# Burner (18/12/2026): do genes whose FUNCTIONAL CpG regions are over-predicted by the functional model carry more
# nonvariable (NT) CpG regions? No model is run on nonvariable CpGs (Gab).
# Gab's choices (18/12/2026):
#   over-predicted region: |prediction| > |observation| (out-of-fold, functional_ge2 LinearRegression);
#   baseline = fraction of NONFUNCTIONAL regions with |prediction| > |observation| under the nonfunctional model;
#   per gene (METEOR ENST label -> GENCODE v45 gene): one-sided binomial of k over-predicted of n functional regions vs
#   the baseline; BH over genes; hit = q < Q_HIT;
#   NT regions (/hpcnfs/scratch/MS/METEOR/cpg_lists/regions_nonvariable_NT.bed) assigned to GENCODE v45 protein-coding
#   gene bodies by overlap (a region in several genes counts in each); measure = NT regions per kb of gene body;
#   hit genes vs other genes: (1) one-sided Mann-Whitney (hits greater), (2) matched permutation of the difference in
#   mean NT per kb (hit labels shuffled within N_BINS bins of functional regions per gene, N_PERMUTATIONS).
# Genes kept: those with functional regions AND a protein-coding gene body (others are logged and left out).
# Outputs: analyses/PRAD_METEOR/overpredicted_vs_nonvariable_NT_genes.tsv, overpredicted_vs_nonvariable_NT_summary.tsv
# Run on the cluster from the project folder with the pilot env:  python - < overpredicted_vs_nonvariable_NT_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
import gzip
import re
import numpy as np
import pandas as pd
import scipy.stats as st
from statsmodels.stats.multitest import multipletests

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
NT_BED = "/hpcnfs/scratch/MS/METEOR/cpg_lists/regions_nonvariable_NT.bed"
GTF = "resources/reference_data/gencode/gencode.v45.annotation.gtf.gz"
OUT_DIR = "analyses/PRAD_METEOR"
Q_HIT = 0.05
N_BINS = 20
N_PERMUTATIONS = 100000
BATCH = 1000
rng = np.random.default_rng(1)

functional = pd.read_csv(CALLS.format(DATASET_ID, "functional_ge2"), sep="\t", index_col=0)
nonfunctional = pd.read_csv(CALLS.format(DATASET_ID, "nonfunctional"), sep="\t", index_col=0)

# ---- over-prediction per region and nonfunctional baseline
functional["overpredicted"] = functional["prediction"].abs() > functional["observation"].abs()
baseline = (nonfunctional["prediction"].abs() > nonfunctional["observation"].abs()).mean()
print(f"over-predicted (|pred| > |obs|): functional {functional['overpredicted'].mean():.4f} of {len(functional):,}; "
      f"nonfunctional baseline {baseline:.4f} of {len(nonfunctional):,}")

# ---- functional regions -> gene (ENST label -> GENCODE v45 gene name)
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
regions = functional.join(matrix, how="left")
if regions["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")
regions["transcript_id"] = regions["clusterID"].str.split("_").str[0]
transcript_to_gene = {}
gene_bodies = []
with gzip.open(GTF, "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 9)
        if fields[2] == "transcript":
            transcript = re.search(r'transcript_id "([^".]+)', fields[8]).group(1)
            transcript_to_gene[transcript] = re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
        elif fields[2] == "gene" and 'gene_type "protein_coding"' in fields[8]:
            gene_bodies.append((fields[0], int(fields[3]) - 1, int(fields[4]),
                                re.search(r'gene_name "([^"]+)"', fields[8]).group(1)))
regions["gene_name"] = regions["transcript_id"].map(transcript_to_gene)
print(f"functional regions whose transcript is not in GENCODE v45: {regions['gene_name'].isna().sum():,} (left out)")
regions = regions.dropna(subset=["gene_name"])

# ---- NT regions -> protein-coding gene bodies (overlap)
bodies = pd.DataFrame(gene_bodies, columns=["chrom", "start", "end", "gene_name"])
nt = pd.read_csv(NT_BED, sep="\t", header=None, names=["chrom", "start", "end", "name", "n_cpgs"])
print(f"NT regions: {len(nt):,} ({nt['n_cpgs'].sum():,} CpGs)")
nt_per_body = np.zeros(len(bodies), dtype=int)
nt_in_any_gene = np.zeros(len(nt), dtype=bool)
for chrom, nt_chrom in nt.groupby("chrom"):
    body_index = np.where(bodies["chrom"].to_numpy() == chrom)[0]
    if len(body_index) == 0:
        continue
    b_start = bodies["start"].to_numpy()[body_index]
    b_end = bodies["end"].to_numpy()[body_index]
    # half-open overlap: region start < body end and region end > body start
    overlap = (nt_chrom["start"].to_numpy()[:, None] < b_end[None, :]) & (nt_chrom["end"].to_numpy()[:, None] > b_start[None, :])
    nt_per_body[body_index] += overlap.sum(axis=0)
    nt_in_any_gene[nt_chrom.index.to_numpy()] = overlap.any(axis=1)
print(f"NT regions inside at least one protein-coding gene body: {nt_in_any_gene.sum():,} ({nt_in_any_gene.mean():.3f})")
bodies["n_NT"] = nt_per_body
bodies["length"] = bodies["end"] - bodies["start"]
n_duplicated = bodies["gene_name"].duplicated(keep=False).sum()
print(f"protein-coding gene bodies: {len(bodies):,}; entries sharing a gene name: {n_duplicated:,} (summed per name)")
per_gene_body = bodies.groupby("gene_name").agg(n_NT=("n_NT", "sum"), body_length=("length", "sum"))

# ---- per-gene binomial
genes = regions.groupby("gene_name").agg(n_regions=("overpredicted", "size"), n_overpredicted=("overpredicted", "sum"))
genes = genes.join(per_gene_body, how="left")
missing = genes["body_length"].isna()
print(f"genes with functional regions: {len(genes):,}; without a protein-coding gene body: {missing.sum():,} (left out)")
genes = genes[~missing].copy()
genes["fraction_overpredicted"] = genes["n_overpredicted"] / genes["n_regions"]
genes["p_value"] = st.binom.sf(genes["n_overpredicted"] - 1, genes["n_regions"], baseline)
genes["q_value"] = multipletests(genes["p_value"], method="fdr_bh")[1]
genes["hit"] = genes["q_value"] < Q_HIT
genes["NT_per_kb"] = genes["n_NT"] / (genes["body_length"] / 1000)
genes = genes.reset_index()
genes.to_csv(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_genes.tsv", sep="\t", index=False)
hits, others = genes[genes["hit"]], genes[~genes["hit"]]
print(f"genes tested: {len(genes):,}; over-predicted hit genes (q < {Q_HIT}): {len(hits):,}")

# ---- (1) Mann-Whitney, hits greater
mw = st.mannwhitneyu(hits["NT_per_kb"], others["NT_per_kb"], alternative="greater")

# ---- (2) matched permutation of the difference in mean NT per kb
values = genes["NT_per_kb"].to_numpy()
hit_vector = genes["hit"].to_numpy().astype(np.float64)
n_hits = hit_vector.sum()
observed_difference = values[hit_vector == 1].mean() - values[hit_vector == 0].mean()
bins = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop").to_numpy()
bin_members = [np.where(bins == b)[0] for b in np.unique(bins)]
total = values.sum()
n_ge = 0
permuted_differences = []
for start in range(0, N_PERMUTATIONS, BATCH):
    n_batch = min(BATCH, N_PERMUTATIONS - start)
    permuted = np.zeros((len(genes), n_batch))
    for members in bin_members:   # shuffle hit labels within each bin of functional regions per gene
        permuted[members, :] = rng.permuted(np.tile(hit_vector[members][:, None], (1, n_batch)), axis=0)
    sum_hits = values @ permuted
    difference = sum_hits / n_hits - (total - sum_hits) / (len(genes) - n_hits)
    permuted_differences.append(difference)
permuted_differences = np.concatenate(permuted_differences)
p_matched = (1 + (permuted_differences >= observed_difference - 1e-12).sum()) / (1 + N_PERMUTATIONS)

summary = pd.DataFrame([{
    "baseline_nonfunctional": baseline, "functional_fraction_overpredicted": regions["overpredicted"].mean(),
    "n_genes": len(genes), "n_hits": len(hits),
    "mean_NT_per_kb_hits": hits["NT_per_kb"].mean(), "mean_NT_per_kb_others": others["NT_per_kb"].mean(),
    "median_NT_per_kb_hits": hits["NT_per_kb"].median(), "median_NT_per_kb_others": others["NT_per_kb"].median(),
    "fraction_with_NT_hits": (hits["n_NT"] > 0).mean(), "fraction_with_NT_others": (others["n_NT"] > 0).mean(),
    "difference_mean": observed_difference, "expected_difference_matched": permuted_differences.mean(),
    "p_mann_whitney_greater": mw.pvalue, "p_matched_permutation": p_matched, "n_permutations": N_PERMUTATIONS}])
summary.to_csv(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_summary.tsv", sep="\t", index=False)
print(summary.T.to_string(header=False, float_format=lambda x: "%.4g" % x))
print("done")
