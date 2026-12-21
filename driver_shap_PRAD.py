# Burner (17/12/2026): which features drive the LinearRegression predictions of delta for the regions of driver genes
# (functional_ge2 set). Out-of-fold SHAP values from train_cv_plus_models (LinearExplainer: per region, SHAP of a
# feature = its contribution to the predicted delta relative to the average prediction; contributions sum to
# prediction - base value).
# Groups: regions of IntOGen PRAD drivers, of drivers of any cancer (excluding PRAD drivers), and of all other genes.
# Per feature and group: mean |SHAP| (how much it moves the prediction), mean signed SHAP (in which direction),
# and the raw feature value (median).
# Output: analyses/PRAD_METEOR/driver_shap_summary.tsv
# Run on the cluster from the project folder with the pilot env:  python - < driver_shap_PRAD.py
import gzip
import re
import numpy as np
import pandas as pd

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
BASE = f"results/ML/{DATASET_ID}_functional_ge2/genome_wide/all/target/delta/significance/0.1"
OUT_DIR = "analyses/PRAD_METEOR"

shap = pd.read_csv(f"{BASE}/shap/shap_values.tsv", sep="\t", index_col=0)
calls = pd.read_csv(f"{BASE}/significance_calls.tsv", sep="\t", index_col=0)
matrix = pd.read_csv(f"data/feature_matrix/{DATASET_ID}_functional_ge2", sep="\t", index_col="binID",
                     usecols=["binID", "clusterID"] + shap.columns.tolist())
if not shap.index.equals(calls.index):
    shap = shap.loc[calls.index]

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
gene = matrix.loc[shap.index, "clusterID"].str.split("_").str[0].map(transcript_to_gene)

intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
prad_drivers = set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"])
any_drivers = set(intogen["SYMBOL"]) - prad_drivers
group = pd.Series("other genes", index=shap.index)
group[gene.isin(any_drivers)] = "drivers other cancers"
group[gene.isin(prad_drivers)] = "PRAD drivers"
group[gene.isna()] = "no gene"
print(group.value_counts().to_string())

# sanity check: base + sum of SHAP = prediction (per fold the base differs; check the spread of the difference)
difference = calls["prediction"] - shap.sum(axis=1)
print(f"prediction - sum(SHAP): mean {difference.mean():.4f}, SD {difference.std():.2e} (should be ~ the fold base values)")

rows = []
for g in ["PRAD drivers", "drivers other cancers", "other genes"]:
    in_group = group == g
    summary = pd.DataFrame({
        "mean_abs_shap": shap[in_group].abs().mean(),
        "mean_signed_shap": shap[in_group].mean(),
        "median_feature_value": matrix.loc[shap.index[in_group], shap.columns].median(),
        "fraction_NA_feature": matrix.loc[shap.index[in_group], shap.columns].isna().mean(),
    })
    summary["group"] = g
    summary["n_regions"] = int(in_group.sum())
    summary["mean_observed_delta"] = calls.loc[in_group, "observation"].mean()
    summary["mean_predicted_delta"] = calls.loc[in_group, "prediction"].mean()
    rows.append(summary.rename_axis("feature").reset_index())
table = pd.concat(rows)
table.to_csv(f"{OUT_DIR}/driver_shap_summary.tsv", sep="\t", index=False)

wide = table.pivot(index="feature", columns="group")
pd.set_option("display.width", 250)
for g in ["PRAD drivers", "drivers other cancers", "other genes"]:
    t = table[table["group"] == g].iloc[0]
    print(f"{g}: n regions {t['n_regions']:,}, mean observed delta {t['mean_observed_delta']:.3f}, mean predicted {t['mean_predicted_delta']:.3f}")
out = pd.DataFrame({
    "abs_PRAD": wide[("mean_abs_shap", "PRAD drivers")],
    "abs_otherdrv": wide[("mean_abs_shap", "drivers other cancers")],
    "abs_others": wide[("mean_abs_shap", "other genes")],
    "signed_PRAD": wide[("mean_signed_shap", "PRAD drivers")],
    "signed_otherdrv": wide[("mean_signed_shap", "drivers other cancers")],
    "signed_others": wide[("mean_signed_shap", "other genes")],
    "median_PRAD": wide[("median_feature_value", "PRAD drivers")],
    "median_others": wide[("median_feature_value", "other genes")],
    "NA_others": wide[("fraction_NA_feature", "other genes")],
})
print("\n--- top 12 features by mean |SHAP| in PRAD driver regions")
print(out.sort_values("abs_PRAD", ascending=False).head(12).round(4).to_string())
print("\n--- difference in mean signed SHAP, PRAD drivers - other genes (what makes their prediction different)")
out["signed_diff_PRAD_vs_others"] = out["signed_PRAD"] - out["signed_others"]
print(out.reindex(out["signed_diff_PRAD_vs_others"].abs().sort_values(ascending=False).index).head(10)[
    ["signed_PRAD", "signed_others", "signed_diff_PRAD_vs_others", "median_PRAD", "median_others"]].round(4).to_string())
print(f"sum of signed differences (PRAD drivers - others): {out['signed_diff_PRAD_vs_others'].sum():.4f}")
