# Burner (17/12/2026): LinearRegression coefficients (delta, PRAD) of the features selected by BOTH models,
# functional_ge2 vs nonfunctional, grouped as in shap_shared_features_grouped_PRAD.py.
# Unit: change in predicted delta for +1 POOLED SD of the feature (SD over functional + nonfunctional regions together,
# NA excluded), so that the two sets share the same unit and features are comparable with each other.
#   coefficient on the raw scale = model coef / StandardScaler scale (per set and fold); x pooled SD.
# Mean over the 5 models of the residual step (cv_plus_models/0-4.pkl); error bar = SD over the 5 folds.
# The x-axis is cut at +-X_MAX: bars beyond it are drawn to the edge with their value written next to them.
# Output: analyses/PRAD_METEOR/coefficients_shared_features_grouped.pdf/.png/.tsv
# Run on the cluster from the project folder with the pilot env:  python - < coefficients_shared_features_grouped_PRAD.py
import joblib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
MODELS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/cv_plus_models/{}.pkl"
OUT_DIR = "analyses/PRAD_METEOR"
SETS = ["functional_ge2", "nonfunctional"]
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230"}
N_FOLDS = 5
X_MAX = 0.04
GROUPS = {
    "Chromatin state (Roadmap ChromHMM)": ["2_PromU", "5_Tx5'", "7_Tx3'", "8_TxWk", "17_EnhW2", "23_PromBiv", "25_Quies"],
    "Sequence": ["GC_content"],
    "Gene context (distance / overlap)": ["dist.to.closest.gene_protein_coding", "dist.to.closest.gene_lncRNA",
                                          "dist.to.closest.gene_miRNA", "dist.to.closest.gene_rRNA",
                                          "num.overlapping.genes_protein_coding"],
    "Essential and cancer genes": ["dist.to.closest.essential", "dist.to.closest.OG"],
    "Gene duplication (paralogs / ohnologs)": ["mean_n_paralogs_trans", "mean_n_ohnologs.mmpaper_trans"],
    "Expression and interactions": ["GTEx_genes", "complex_density", "n_complex_partners_trans"],
}
NOTES = {"mean_n_paralogs_trans": "functional: collinear with mean_n_paralogs (selected only by functional)",
         "GC_content": "regions are CpG clusters: GC content is ~1 almost always (median 1, IQR 0)"}
features = [f for fs in GROUPS.values() for f in fs]

# raw-scale coefficients per set and fold
raw_coefficients = {}
for region_set in SETS:
    per_fold = []
    for fold in range(N_FOLDS):
        pipe = joblib.load(MODELS.format(DATASET_ID, region_set, fold))
        names = list(pipe.named_steps["imputation"].feature_names_in_)
        raw = pd.Series(pipe.named_steps["model"].coef_ / pipe.named_steps["scaling"].scale_, index=names)
        missing = set(features) - set(names)
        if missing:
            raise ValueError(f"{region_set} fold {fold}: shared features missing from the model: {sorted(missing)}")
        per_fold.append(raw[features])
    raw_coefficients[region_set] = pd.concat(per_fold, axis=1)

# pooled SD of each feature over both sets
pooled = pd.concat([pd.read_csv(f"data/feature_matrix/{DATASET_ID}_{s}", sep="\t", usecols=features) for s in SETS])
pooled_sd = pooled.std()

table = pd.DataFrame({"pooled_SD": pooled_sd})
for region_set in SETS:
    scaled = raw_coefficients[region_set].mul(pooled_sd, axis=0)
    table[f"{region_set}_mean"] = scaled.mean(axis=1)
    table[f"{region_set}_sd_folds"] = scaled.std(axis=1)
    table[f"{region_set}_raw_coef_mean"] = raw_coefficients[region_set].mean(axis=1)
table.to_csv(f"{OUT_DIR}/coefficients_shared_features_grouped.tsv", sep="\t")

rows = []
for group, group_features in GROUPS.items():
    rows.append(("header", group))
    order = table.loc[group_features, [f"{s}_mean" for s in SETS]].abs().max(axis=1).sort_values(ascending=False).index
    rows.extend(("feature", f) for f in order)

fig, ax = plt.subplots(figsize=(12, 0.34 * len(rows) + 2))
y = len(rows)
y_positions, y_labels = [], []
for kind, name in rows:
    y -= 1
    if kind == "header":
        ax.text(-X_MAX * 1.17, y, name, ha="right", va="center", fontsize=9, fontweight="bold")
        ax.axhline(y + 0.5, color="#dddddd", linewidth=0.8)
        continue
    for offset, region_set in [(0.18, "functional_ge2"), (-0.18, "nonfunctional")]:
        value = table.loc[name, f"{region_set}_mean"]
        error = table.loc[name, f"{region_set}_sd_folds"]
        clipped = float(np.clip(value, -X_MAX, X_MAX))
        ax.barh(y + offset, clipped, 0.34, color=COLORS[region_set],
                xerr=error if abs(value) <= X_MAX else None, error_kw={"elinewidth": 0.8, "capsize": 2, "ecolor": "#333333"})
        if abs(value) > X_MAX:
            ax.text(clipped, y + offset, f" {value:+.3f} \u2192" if value > 0 else f"\u2190 {value:+.3f} ",
                    va="center", ha="left" if value > 0 else "right", fontsize=7)
    y_positions.append(y)
    y_labels.append(name + ("  *" if name in NOTES else ""))
ax.axvline(0, color="#555555", linewidth=0.8)
ax.set_yticks(y_positions, y_labels, fontsize=8)
ax.set_xlim(-X_MAX * 1.15, X_MAX * 1.15)
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlabel(f"coefficient: change in predicted delta per +1 pooled SD of the feature (mean \u00b1 SD over {N_FOLDS} folds; axis cut at \u00b1{X_MAX})")
ax.legend(handles=[Patch(color=COLORS[s], label=s) for s in SETS], frameon=False, fontsize=9, loc="lower right")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="x", color="#eeeeee", linewidth=0.6)
ax.set_axisbelow(True)
notes = "\n".join(f"* {k}: {v}" for k, v in NOTES.items())
ax.set_title("LinearRegression on delta (PRAD): coefficients of the features selected by both models\n"
             "negative = higher feature value predicts more methylation loss (lower delta)\n" + notes, fontsize=9, loc="left")
fig.subplots_adjust(left=0.36, right=0.97, top=0.9, bottom=0.07)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/coefficients_shared_features_grouped.{ext}", dpi=120)
pd.set_option("display.width", 200)
print(table[[f"{s}_{k}" for s in SETS for k in ["mean", "sd_folds"]]].round(4).to_string())
print(f"written {OUT_DIR}/coefficients_shared_features_grouped.pdf/.png/.tsv")
