# Burner (18/12/2026): panel of Gab's points 1-3 WITHOUT the nonvariable set (functional_ge2 vs nonfunctional only).
#  Row 1: (A) observed delta and (B) residual distributions; (C) variance ratio functional / nonfunctional before and
#         after the model (paired bootstrap, from variance_change_bootstrap.tsv).
#  Row 2: (D) observed delta with the same-sign nonfunctional thresholds (mean +- 1 SD of the nonfunctional regions with
#         delta > 0 / delta < 0) and the fraction of each set beyond / between them.
#  Row 3: (E) matched enrichment of the functional hyper and hypo hit genes (from signed_excess_enrichment.tsv).
# NOTE (18/12/2026, latest): new row 4 (G, Gab): % essential / housekeeping genes per group of NT nonvariable regions
# per kb of gene body (regions_nonvariable_NT_paired.bed), read from essential_housekeeping_overpred_and_NT_paired_groups.tsv
# (essential_housekeeping_overpred_and_NT_PRAD.py). Rows 1-3 moved up unchanged (figure 15 -> 20 inches high).
# NOTE (18/12/2026, later): point 3 switched to the RESIDUALS (Gab): D = |residual| with threshold = mean + 1 SD of the
# nonfunctional |residual|; beyond regions split into hyper / hypo by the sign of the OBSERVED delta; E/F read
# residual_excess_enrichment.tsv (residual_excess_signed_PRAD.py). The observed-delta version was not asked for.
# NOTE (18/12/2026): layout redone (Gab: "it looks bad"): height ratios, readable gene-set names, legends off the data,
# fractions drawn as text in D, q-values written next to the points in E. Same numbers as before.
# Inputs : significance_calls.tsv (functional_ge2, nonfunctional), analyses/PRAD_METEOR/variance_change_bootstrap.tsv,
#          signed_excess_enrichment.tsv
# Output : analyses/PRAD_METEOR/summary_points_1_to_3_without_nonvariable.pdf/.png
# Run on the cluster from the project folder with the pilot env:  python - < summary_points_1_to_3_without_nonvariable_PRAD.py
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
CALLS = "results/ML/{}_{}/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv"
OUT_DIR = "analyses/PRAD_METEOR"
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230", "hyper": "#c0392b", "hypo": "#2c6fbb"}
LABELS = {"functional_ge2": "functional", "nonfunctional": "nonfunctional"}
MAX_SETS_PER_SIDE = 9   # non-GO sets with q_matched < 0.05 (up to 9; top 3 by p if none), plus IntOGen / DepMap always
X_RANGE = (-0.6, 0.6)
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10, "legend.fontsize": 9})

tables = {name: pd.read_csv(CALLS.format(DATASET_ID, name), sep="\t", index_col=0) for name in ["functional_ge2", "nonfunctional"]}
variance = pd.read_csv(f"{OUT_DIR}/variance_change_bootstrap.tsv", sep="\t").iloc[0]
signed = pd.read_csv(f"{OUT_DIR}/residual_excess_enrichment.tsv", sep="\t")

# threshold on |residual| from the nonfunctional regions; sign of the observed delta splits hyper / hypo
nf_abs = tables["nonfunctional"]["residual"].abs()
threshold = nf_abs.mean() + nf_abs.std()
fractions = {}
for name, t in tables.items():
    beyond = t["residual"].abs() > threshold
    fractions[name] = {"within": (~beyond).mean(), "hyper": (beyond & (t["observation"] > 0)).mean(),
                       "hypo": (beyond & (t["observation"] < 0)).mean()}

def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", linewidth=0.6)
    ax.set_axisbelow(True)

fig = plt.figure(figsize=(16, 20))
# rows 1-2 in a grid with fixed left/right edges; row 3 = two equal halves placed by hand below it (symmetric layout)
LEFT, RIGHT = 0.06, 0.98
grid = fig.add_gridspec(2, 3, height_ratios=[1, 0.85], hspace=0.45, wspace=0.3, left=LEFT, right=RIGHT, top=0.9475, bottom=0.565)
bins = np.linspace(*X_RANGE, 121)

# ---------------- (A), (B) distributions
for column, (value_column, xlabel, letter, ratio) in enumerate([
        ("observation", "observed delta (tumour - normal)", "A", variance["ratio_raw"]),
        ("residual", "residual (predicted - observed delta)", "B", variance["ratio_residual"])]):
    ax = fig.add_subplot(grid[0, column])
    for name, table in tables.items():
        values = table[value_column]
        ax.hist(values, bins=bins, density=True, histtype="step", linewidth=1.8, color=COLORS[name],
                label=f"{LABELS[name]}\nSD {values.std():.3f}")
    ax.set_xlim(*X_RANGE)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("density")
    ax.legend(frameon=False, loc="upper left", fontsize=8, handlelength=1.2, borderaxespad=0.2)
    ax.set_title(f"({letter}) {'before' if letter == 'A' else 'after'} the model\nvariance ratio functional / nonfunctional = {ratio:.2f}",
                 loc="left")
    style(ax)

# ---------------- (C) variance ratio before / after
ax = fig.add_subplot(grid[0, 2])
points = [("before\n(observed delta)", variance["ratio_raw"], variance["ratio_raw_CI_low"], variance["ratio_raw_CI_high"], "#9db7d6"),
          ("after\n(residuals)", variance["ratio_residual"], variance["ratio_residual_CI_low"], variance["ratio_residual_CI_high"], COLORS["functional_ge2"])]
for x, (label, value, low, high, color) in enumerate(points):
    ax.bar(x, value, 0.55, color=color)
    ax.errorbar(x, value, yerr=[[value - low], [high - value]], color="#333333", capsize=5, linewidth=1.2)
    ax.text(x, high + 0.04, f"{value:.2f}\n[{low:.2f}, {high:.2f}]", ha="center", fontsize=9)
ax.axhline(1, color="#999999", linestyle="--", linewidth=0.8)
ax.set_xticks([0, 1], [p[0] for p in points])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 2.1)
ax.set_ylabel("variance functional / variance nonfunctional")
ax.set_title(f"(C) the model widens the gap\n+{variance['difference']:.2f} [{variance['difference_CI_low']:.2f}, "
             f"{variance['difference_CI_high']:.2f}], paired bootstrap", loc="left")
style(ax)

# ---------------- (D) |residual| with the nonfunctional threshold
ax = fig.add_subplot(grid[1, :])
abs_bins = np.linspace(0, 0.6, 121)
for name, table in tables.items():
    ax.hist(table["residual"].abs(), bins=abs_bins, density=True, histtype="step", linewidth=1.8, color=COLORS[name], label=LABELS[name])
ax.axvspan(threshold, 0.6, color="#888888", alpha=0.07)
ax.axvline(threshold, color="#333333", linestyle="--", linewidth=1)
ax.set_xlim(0, 0.6)
top = ax.get_ylim()[1]
f, n = fractions["functional_ge2"], fractions["nonfunctional"]
ax.text(0.115, top * 0.95, f"within\n|residual| < {threshold:.3f}", ha="center", va="top", fontweight="bold")
ax.text(0.115, top * 0.72, f"functional {f['within']:.1%}", ha="center", va="top", color=COLORS["functional_ge2"])
ax.text(0.115, top * 0.64, f"nonfunctional {n['within']:.1%}", ha="center", va="top", color=COLORS["nonfunctional"])
for x_text, side, title in [(0.27, "hypo", "beyond, observed delta < 0 (hypo)"), (0.47, "hyper", "beyond, observed delta > 0 (hyper)")]:
    ax.text(x_text, top * 0.95, title, ha="center", va="top", fontweight="bold", color=COLORS[side])
    ax.text(x_text, top * 0.84, f"functional {f[side]:.1%}", ha="center", va="top", color=COLORS["functional_ge2"])
    ax.text(x_text, top * 0.76, f"nonfunctional {n[side]:.1%}", ha="center", va="top", color=COLORS["nonfunctional"])
    ax.text(x_text, top * 0.68, f"ratio {f[side] / n[side]:.2f}x", ha="center", va="top")
ax.set_xlabel("|residual| = |predicted - observed delta|")
ax.set_ylabel("density")
ax.legend(frameon=False, loc="center right")
ax.set_title("(D) threshold = mean + 1 SD of the nonfunctional |residual|; beyond regions split by the sign of the observed delta", loc="left")
style(ax)

# ---------------- (E) enrichment of the hyper / hypo hit genes
ACRONYMS = {"ecm": "ECM", "pdgf": "PDGF", "prad": "PRAD", "iv": "IV", "tgf": "TGF", "hcm": "HCM"}
def pretty(collection, name):
    for prefix in ["HALLMARK_", "KEGG_", "REACTOME_", "GOBP_"]:
        name = name.replace(prefix, "")
    words = [ACRONYMS.get(w.lower(), w.lower()) for w in name.split("_")]
    text = " ".join(words)
    text = text[0].upper() + text[1:]
    return textwrap.fill(f"{text} ({collection})", 42)

rows = []
for side in ["hyper", "hypo"]:
    non_go = signed[(signed["side"] == side) & (signed["collection"] != "GO_BP") & ~signed["collection"].isin(["DepMap", "IntOGen"])].sort_values("p_value_matched")
    block = non_go[non_go["q_value_matched"] < 0.05].head(MAX_SETS_PER_SIDE)
    if len(block) == 0:
        block = non_go.head(3)
    always = signed[(signed["side"] == side) & signed["collection"].isin(["DepMap", "IntOGen"]) & ~signed["gene_set"].isin(block["gene_set"])]
    rows.append((side, pd.concat([block, always])))
LABEL_WIDTH = 0.21          # fraction of the figure width kept for the gene-set names of each half
half = (RIGHT - LEFT) / 2
for k, (side, block) in enumerate(rows):
    x0 = LEFT + k * half + LABEL_WIDTH
    ax = fig.add_axes([x0, 0.2875, half - LABEL_WIDTH - 0.01, 0.191])
    n_hits = int(block["n_hits"].iloc[0])
    n_rows = max(len(b) for _, b in rows)          # same row spacing in both halves; the shorter one is centred vertically
    offset = (n_rows - len(block)) / 2
    y = n_rows - 1 - offset - np.arange(len(block))
    for yi, (_, r) in zip(y, block.iterrows()):
        significant = r["q_value_matched"] < 0.05
        ax.scatter(r["fold_enrichment_matched"], yi, s=55, facecolors=COLORS[side] if significant else "white",
                   edgecolors=COLORS[side], linewidths=1.4, zorder=3)
        ax.annotate(f"{int(r['overlap'])} genes, q = {r['q_value_matched']:.2g}", (r["fold_enrichment_matched"], yi),
                    xytext=(9, 0), textcoords="offset points", va="center", fontsize=8,
                    color="#333333" if significant else "#999999")
    ax.axvline(1, color="#999999", linewidth=0.8)
    ax.set_xscale("log")
    ax.set_xlim(0.4, 80)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
    ax.set_yticks(y, [pretty(r["collection"], r["gene_set"]) for _, r in block.iterrows()], fontsize=9)
    ax.set_ylim(-0.7, n_rows - 0.3)
    ax.set_xlabel("fold enrichment among hit genes\n(matched on regions per gene; log scale)")
    title = "Hypermethylated" if side == "hyper" else "Hypomethylated"
    ax.set_title(f"({'E' if k == 0 else 'F'}) {title}: {n_hits:,} hit genes", loc="left", color=COLORS[side], fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#eeeeee", linewidth=0.6)
    ax.set_axisbelow(True)
    if k == 1:
        ax.legend(handles=[Line2D([], [], marker="o", linestyle="", markerfacecolor="#555555", markeredgecolor="#555555", label="q < 0.05"),
                           Line2D([], [], marker="o", linestyle="", markerfacecolor="white", markeredgecolor="#555555", label="not significant")],
                  frameon=False, loc="lower right")
fig.text(LEFT, 0.516, "Gene sets enriched among genes with an excess of functional regions beyond the residual threshold, by sign of the observed delta\n"
         "(per-gene binomial vs the nonfunctional fraction, hit q < 0.05; 8,805 genes tested)", fontsize=11)

# ---------------- (G) essential / housekeeping genes by density of nonvariable regions
nt_groups = pd.read_csv(f"{OUT_DIR}/essential_housekeeping_overpred_and_NT_paired_groups.tsv", sep="\t")
nt_groups = nt_groups[nt_groups["analysis"] == "NT regions per kb (all protein-coding genes)"].reset_index(drop=True)
ax = fig.add_axes([LEFT, 0.045, RIGHT - LEFT, 0.17])
x = np.arange(len(nt_groups))
for set_name, color in [("essential", "#c0392b"), ("housekeeping", "#8e44ad")]:
    overall = 100 * nt_groups[f"n_{set_name}"].sum() / nt_groups["n_genes"].sum()
    ax.plot(x, nt_groups[f"percent_{set_name}"], "o-", color=color, label=f"{set_name} (all genes: {overall:.1f}%)")
    ax.axhline(overall, color=color, linestyle=":", linewidth=1)
labels = [f"no nonvariable\nregions ({n:,} genes)" if g == "0 NT" else f"{g}: {lo:.3f}-{hi:.3f}" for g, lo, hi, n in
          zip(nt_groups["group"], nt_groups["metric_min"], nt_groups["metric_max"], nt_groups["n_genes"])]
ax.set_xticks(x, labels, fontsize=8)
ax.set_ylim(bottom=0)
ax.set_xlabel(f"nonvariable regions per kb of gene body: genes without nonvariable regions, then the "
              f"{nt_groups['n_genes'].iloc[1:].sum():,} genes with >= 1 in deciles (density range)")
ax.set_ylabel("% of genes in the group")
ax.legend(frameon=False, loc="center right")
ax.set_title(f"(G) essential and housekeeping genes by density of nonvariable regions "
             f"({nt_groups['n_genes'].sum():,} protein-coding genes; dotted = % among all genes)", loc="left")
style(ax)

fig.suptitle("PRAD METEOR, LinearRegression on delta: functional vs nonfunctional CpG regions", fontsize=14, y=0.99)
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/summary_points_1_to_3_without_nonvariable.{ext}", dpi=110)
print("written analyses/PRAD_METEOR/summary_points_1_to_3_without_nonvariable.pdf/.png")
