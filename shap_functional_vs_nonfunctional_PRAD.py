# Burner (17/12/2026): mean |SHAP| per feature of the LinearRegression models predicting delta, functional_ge2 vs
# nonfunctional (out-of-fold SHAP from train_cv_plus_models). Each model keeps its own consensus features: a feature
# selected by only one model has no bar for the other ("not selected").
# Left panel: linear axis; right panel: the same values on a log axis (the two paralog features are ~10x the others).
# Output: analyses/PRAD_METEOR/shap_functional_vs_nonfunctional.pdf/.png and .tsv
# Run on the cluster from the project folder with the pilot env:  python - < shap_functional_vs_nonfunctional_PRAD.py
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
SHAP = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/shap/shap_values.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
SETS = ["functional_ge2", "nonfunctional"]
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230"}

mean_abs = {}
for region_set in SETS:
    shap = pd.read_csv(SHAP.format(DATASET_ID, region_set), sep="\t", index_col=0)
    mean_abs[region_set] = shap.abs().mean()
    print(f"{region_set}: {shap.shape[0]:,} regions, {shap.shape[1]} features")
table = pd.DataFrame(mean_abs)  # NaN = feature not selected by that model
table["max"] = table.max(axis=1)
table = table.sort_values("max")
table.drop(columns="max").to_csv(f"{OUT_DIR}/shap_functional_vs_nonfunctional.tsv", sep="\t")
only = {s: table.index[table[s].notna() & table[[o for o in SETS if o != s][0]].isna()].tolist() for s in SETS}
print("selected only by functional:", only["functional_ge2"])
print("selected only by nonfunctional:", only["nonfunctional"])

y = np.arange(len(table))
fig, axes = plt.subplots(1, 2, figsize=(16, 0.28 * len(table) + 2), sharey=True)
for ax, scale in zip(axes, ["linear", "log"]):
    for offset, region_set in [(0.2, "functional_ge2"), (-0.2, "nonfunctional")]:
        ax.barh(y + offset, table[region_set].fillna(0), 0.38, color=COLORS[region_set], label=region_set)
        for yi, value in zip(y + offset, table[region_set]):
            if np.isnan(value):
                ax.text(ax.get_xlim()[0] if scale == "log" else 0, yi, "  not selected", va="center", fontsize=6, color="#999999")
    ax.set_xscale(scale)
    ax.set_xlabel(f"mean |SHAP| (change in predicted delta){' - log scale' if scale == 'log' else ''}")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#eeeeee", linewidth=0.6)
    ax.set_axisbelow(True)
axes[0].set_yticks(y, table.index, fontsize=8)
axes[0].legend(frameon=False, fontsize=9, loc="lower right")
axes[0].set_title("linear axis", loc="left", fontsize=10)
axes[1].set_title("same values, log axis", loc="left", fontsize=10)
fig.suptitle("LinearRegression on delta (PRAD): mean |SHAP| per feature, functional_ge2 vs nonfunctional\n"
             "out-of-fold SHAP over all regions of each set; each model uses its own selected features", fontsize=11)
fig.subplots_adjust(left=0.2, right=0.98, top=0.92, bottom=0.06, wspace=0.08)  # NOTE: tight_layout cut the long feature names
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/shap_functional_vs_nonfunctional.{ext}", dpi=120)
print(table.drop(columns="max").iloc[::-1].round(4).to_string())
print(f"written {OUT_DIR}/shap_functional_vs_nonfunctional.pdf/.png/.tsv")
