# Burner (17/12/2026): functional regions whose LinearRegression residual falls outside mean +- 1 SD of the
# NONFUNCTIONAL residuals, and the genes they belong to (clusterID starts with the ENST transcript ID).
# Residual = predicted delta - observed delta: residual > upper bound -> observed delta LOWER than predicted;
# residual < lower bound -> observed delta HIGHER than predicted.
# Inputs : significance_calls.tsv of the two runs, functional feature matrix (binID -> clusterID),
#          METEOR functional delta file (N, T, n_CpGs), GENCODE v45 GTF, IntOGen compendium.
# Outputs: analyses/PRAD_METEOR/functional_excess_regions.tsv, functional_excess_genes.tsv
# Run on the cluster from the project folder with the pilot env:  python - < functional_excess_genes_PRAD.py
import gzip
import re
import numpy as np
import pandas as pd

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"

# thresholds from the nonfunctional residuals
nonfunctional = pd.read_csv(CALLS.format(DATASET_ID, "nonfunctional"), sep="\t", index_col=0)
nf_mean = nonfunctional["residual"].mean()
nf_sd = nonfunctional["residual"].std()
lower, upper = nf_mean - nf_sd, nf_mean + nf_sd
print(f"nonfunctional residuals: mean {nf_mean:.4f}, SD {nf_sd:.4f} -> interval [{lower:.4f}, {upper:.4f}]")

# functional residuals + clusterID (from the feature matrix) + METEOR columns
functional = pd.read_csv(CALLS.format(DATASET_ID, "functional_ge2"), sep="\t", index_col=0)
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", usecols=["binID", "clusterID"]).set_index("binID")
functional = functional.join(matrix, how="left")
if functional["clusterID"].isna().any():
    raise ValueError("some functional binIDs have no clusterID in the feature matrix")
meteor = pd.read_csv("resources/METEOR/functional_ge2/delta_N_vs_T.tsv", sep="\t")
functional = functional.reset_index().merge(meteor, on="clusterID", how="left", validate="one_to_one")
if functional["N"].isna().any():
    raise ValueError("some clusterIDs are missing from the METEOR file")
max_difference = (functional["observation"] - functional["delta"]).abs().max()
if max_difference > 1e-9:
    raise ValueError(f"observation (pipeline) and delta (METEOR) differ by up to {max_difference}: clusterID join is wrong")
functional["transcript_id"] = functional["clusterID"].str.split("_").str[0]

outside = functional[(functional["residual"] < lower) | (functional["residual"] > upper)].copy()
outside["side"] = np.where(outside["residual"] > upper, "observed_below_predicted", "observed_above_predicted")
print(f"functional regions: {len(functional):,}; outside the interval: {len(outside):,} "
      f"({len(outside) / len(functional):.1%}); expected if functional had the nonfunctional spread: about 32% for a normal")
print(outside["side"].value_counts().to_string())

# transcript -> gene from GENCODE v45 (transcript lines only)
transcript_to_gene = {}
with gzip.open("resources/reference_data/gencode/gencode.v45.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 8)
        if fields[2] != "transcript":
            continue
        attributes = fields[8]
        transcript_id = re.search(r'transcript_id "([^".]+)', attributes).group(1)
        gene_name = re.search(r'gene_name "([^"]+)"', attributes).group(1)
        gene_type = re.search(r'gene_type "([^"]+)"', attributes).group(1)
        transcript_to_gene[transcript_id] = (gene_name, gene_type)
for table in (functional, outside):
    table["gene_name"] = table["transcript_id"].map(lambda t: transcript_to_gene.get(t, (None, None))[0])
    table["gene_type"] = table["transcript_id"].map(lambda t: transcript_to_gene.get(t, (None, None))[1])
n_unmapped = functional["gene_name"].isna().sum()
print(f"transcripts not found in GENCODE v45: {n_unmapped:,} regions (kept, gene_name = NA)")

# IntOGen drivers: PRAD and any cancer type
intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
prad_drivers = set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"])
any_drivers = set(intogen["SYMBOL"])
print(f"IntOGen PRAD drivers: {len(prad_drivers)}; any cancer type: {len(any_drivers)}")

# per gene: regions in the functional set, regions outside, direction, mean values of the regions outside
regions_per_gene = functional.groupby("gene_name").size().rename("n_regions_functional")
genes = outside.groupby(["gene_name", "gene_type"]).agg(
    n_regions_outside=("residual", "size"),
    n_observed_below_predicted=("side", lambda s: (s == "observed_below_predicted").sum()),
    n_observed_above_predicted=("side", lambda s: (s == "observed_above_predicted").sum()),
    mean_residual_outside=("residual", "mean"),
    mean_delta_outside=("observation", "mean"),
    mean_N_outside=("N", "mean"),
    mean_T_outside=("T", "mean"),
).reset_index()
genes = genes.merge(regions_per_gene, left_on="gene_name", right_index=True, how="left")
genes["fraction_outside"] = genes["n_regions_outside"] / genes["n_regions_functional"]
genes["is_PRAD_driver"] = genes["gene_name"].isin(prad_drivers)
genes["is_driver_any_cancer"] = genes["gene_name"].isin(any_drivers)
genes = genes.sort_values(["n_regions_outside", "fraction_outside"], ascending=False)

outside.to_csv(f"{OUT_DIR}/functional_excess_regions.tsv", sep="\t", index=False)
genes.to_csv(f"{OUT_DIR}/functional_excess_genes.tsv", sep="\t", index=False)

genes_all = functional.groupby("gene_name").size()
print(f"genes with functional regions: {len(genes_all):,}; genes with >= 1 region outside: {len(genes):,}")
print(f"PRAD drivers with functional regions: {len(set(genes_all.index) & prad_drivers)}; "
      f"with >= 1 region outside: {genes['is_PRAD_driver'].sum()}")
print("gene types (genes with regions outside):")
print(genes["gene_type"].value_counts().head(8).to_string())
print(f"written {OUT_DIR}/functional_excess_regions.tsv and functional_excess_genes.tsv")
