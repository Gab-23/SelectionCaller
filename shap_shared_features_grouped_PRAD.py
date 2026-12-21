# Burner (17/12/2026): mean |SHAP| of the features selected by BOTH LinearRegression models (functional_ge2 and
# nonfunctional, delta, PRAD), grouped by feature type. Reads the table written by shap_functional_vs_nonfunctional_PRAD.py.
# The x-axis is cut at X_MAX: a bar beyond it is drawn to the edge and its value is written next to it.
# Output: analyses/PRAD_METEOR/shap_shared_features_grouped.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < shap_shared_features_grouped_PRAD.py
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUT_DIR = "analyses/PRAD_METEOR"
SETS = ["functional_ge2", "nonfunctional"]
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230"}
X_MAX = 0.03
GROUPS = {  # group -> features (order of the groups = order in the figure)
    "Chromatin state (Roadmap ChromHMM)": ["2_PromU", "5_Tx5'", "7_Tx3'", "8_TxWk", "17_EnhW2", "23_PromBiv", "25_Quies"],
    "Sequence": ["GC_content"],
    "Gene context (distance / overlap)": ["dist.to.closest.gene_protein_coding", "dist.to.closest.gene_lncRNA",
                                          "dist.to.closest.gene_miRNA", "dist.to.closest.gene_rRNA",
                                          "num.overlapping.genes_protein_coding"],
    "Essential and cancer genes": ["dist.to.closest.essential", "dist.to.closest.OG"],
    "Gene duplication (paralogs / ohnologs)": ["mean_n_paralogs_trans", "mean_n_ohnologs.mmpaper_trans"],
    "Expression and interactions": ["GTEx_genes", "complex_density", "n_complex_partners_trans"],
}
ARTEFACT = {"mean_n_paralogs_trans": "functional value inflated: cancels with mean_n_paralogs (selected only by functional)"}

table = pd.read_csv(f"{OUT_DIR}/shap_functional_vs_nonfunctional.tsv", sep="\t", index_col=0)
shared = table.dropna()
grouped_features = [f for features in GROUPS.values() for f in features]
missing = set(shared.index) - set(grouped_features)
extra = set(grouped_features) - set(shared.index)
if missing or extra:
    raise ValueError(f"group table does not match the shared features: ungrouped {sorted(missing)}, not shared {sorted(extra)}")
print(f"features selected by both models: {len(shared)}")

# rows: group header + its features sorted by the larger of the two values
rows = []
for group, features in GROUPS.items():
    rows.append(("header", group))
    for feature in shared.loc[features].max(axis=1).sort_values(ascending=False).index:
        rows.append(("feature", feature))
fig, ax = plt.subplots(figsize=(11, 0.34 * len(rows) + 1.5))
y_positions, y_labels = [], []
y = len(rows)
for kind, name in rows:
    y -= 1
    if kind == "header":
        ax.text(-0.001, y, name, ha="right", va="center", fontsize=9, fontweight="bold")
        ax.axhline(y + 0.5, color="#dddddd", linewidth=0.8)
        continue
    for offset, region_set in [(0.18, "functional_ge2"), (-0.18, "nonfunctional")]:
        value = shared.loc[name, region_set]
        ax.barh(y + offset, min(value, X_MAX), 0.34, color=COLORS[region_set])
        if value > X_MAX:
            ax.text(X_MAX, y + offset, f" {value:.3f} \u2192", va="center", fontsize=7)
    y_positions.append(y)
    y_labels.append(name + ("  *" if name in ARTEFACT else ""))
ax.set_yticks(y_positions, y_labels, fontsize=8)
ax.set_xlim(0, X_MAX * 1.12)
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlabel(f"mean |SHAP| (change in predicted delta); axis cut at {X_MAX}")
# explicit legend patches (empty barh calls did not carry the colours)
ax.legend(handles=[Patch(color=COLORS[s], label=s) for s in SETS], frameon=False, fontsize=9, loc="lower right")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="x", color="#eeeeee", linewidth=0.6)
ax.set_axisbelow(True)
note = "\n".join(f"* {k}: {v}" for k, v in ARTEFACT.items()).replace("value inflated: ", "value inflated,\n   ")
ax.set_title(f"LinearRegression on delta (PRAD): mean |SHAP| of the {len(shared)} features selected by both models\n{note}",
             fontsize=9, loc="left")
fig.subplots_adjust(left=0.42, right=0.97, top=0.93, bottom=0.06)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/shap_shared_features_grouped.{ext}", dpi=120)
print(shared.assign(group=[next(g for g, f in GROUPS.items() if i in f) for i in shared.index]).round(4).to_string())
print(f"written {OUT_DIR}/shap_shared_features_grouped.pdf/.png")
