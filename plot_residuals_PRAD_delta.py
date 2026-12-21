# Burner (16/12/2026): distribution of the out-of-fold residuals (prediction - observation) of the
# LinearRegression models predicting delta (PRAD METEOR regions), superimposed per region set, with model performance.
# Input : results/ML/<dataset_id>_<set>/genome_wide/all/target/delta/significance/0.1/significance_calls.tsv
# Output: analyses/PRAD_METEOR/residuals_LR_delta.png / .pdf
# Run on the cluster from the project folder with the pilot env:  python - < plot_residuals_PRAD_delta.py
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import itertools
import scipy.stats as st

DATASET_ID = ("hg38_custom_0_0_20_50_500000_none_none_15_200_1_6_PRAD_male_50_0.2_m_prostate_carcinoma_PRAD_Male_0.5_4_"
              "v45_anyTissueW_PrimaryTissue_hg38lift_mnemonics_PRAD_0.2_PRAD_v11")
SETS = ["functional_ge2", "nonfunctional", "nonvariable"]
OUT_DIR = "analyses/PRAD_METEOR"
N_BINS = 200

# NOTE (16/12/2026): panels superimposed in one plot; model performance added; significant calls removed.
# Performance = mean +- SD over the 5 folds of the residual step (train_cv_plus_models), read from its
# warning log: these are the same folds that produced the residuals (metrics on the held-out fold).
COLORS = {"functional_ge2": "#257de0", "nonfunctional": "#f47230", "nonvariable": "#00b894"}

def read_fold_metric(log_path, metric):
    values = []
    with open(log_path) as f:
        for line in f:
            if f" on {metric} with " in line:
                values.append(float(line.split(" scored ")[1].split(" on ")[0]))
    if len(values) == 0:
        raise ValueError(f"metric {metric} not found in {log_path}")
    return np.array(values)

residuals = {}
performance = {}
for region_set in SETS:
    base = f"results/ML/{DATASET_ID}_{region_set}/genome_wide/all/target/delta/significance/0.1"
    path = f"{base}/significance_calls.tsv"
    if not os.path.isfile(path):
        print(f"SKIPPED {region_set}: {path} not found (run not finished?)")
        continue
    calls = pd.read_csv(path, sep="\t", index_col=0)
    residuals[region_set] = calls["residual"].to_numpy()
    r2 = read_fold_metric(f"{base}/logs/cv_plus_warning.log", "train_r2")
    rmse = -read_fold_metric(f"{base}/logs/cv_plus_warning.log", "train_neg_root_mean_squared_error")
    performance[region_set] = (r2, rmse)

# shared bins over all sets, so the curves are directly comparable
all_values = np.concatenate(list(residuals.values()))
bins = np.linspace(all_values.min(), all_values.max(), N_BINS + 1)

# NOTE (17/12/2026): boxplots of the same residuals added below the densities (shared x-axis).
fig, (ax, ax_box) = plt.subplots(2, 1, figsize=(9, 4.5 + 0.6 * len(residuals)), sharex=True,
                                 gridspec_kw={"height_ratios": [4.5, 0.6 * len(residuals)]})
for region_set, values in residuals.items():
    r2, rmse = performance[region_set]
    sd = values.std()
    mad_sigma = 1.4826 * np.median(np.abs(values - np.median(values)))  # robust SD used for the z-scores
    label = (f"{region_set} (n = {len(values):,})\n"
             f"R\u00b2 = {r2.mean():.3f} \u00b1 {r2.std():.3f}, RMSE = {rmse.mean():.3f} \u00b1 {rmse.std():.3f}\n"
             f"SD = {sd:.3f}, robust SD = {mad_sigma:.3f}")
    # step outlines, not filled bars, so the superimposed distributions do not hide each other
    ax.hist(values, bins=bins, density=True, histtype="step", linewidth=2, color=COLORS[region_set], label=label)
ax.axvline(0, color="#9c9c9c", linewidth=0.8, linestyle="--")
# horizontal boxplots, one per set, same order (top to bottom) and colours as the legend.
# Box = 25th-75th percentile, line = median, whiskers = 1.5 x IQR, points = residuals beyond the whiskers.
box_sets = list(residuals.keys())[::-1]
boxes = ax_box.boxplot([residuals[k] for k in box_sets], vert=False, widths=0.6, patch_artist=True,
                       flierprops={"marker": ".", "markersize": 2, "alpha": 0.3, "markeredgecolor": "none"})
for patch, median, region_set in zip(boxes["boxes"], boxes["medians"], box_sets):
    patch.set_facecolor(COLORS[region_set])
    patch.set_alpha(0.35)
    patch.set_edgecolor(COLORS[region_set])
    median.set_color(COLORS[region_set])
    median.set_linewidth(2)
for i, region_set in enumerate(box_sets):
    for line in boxes["whiskers"][2 * i:2 * i + 2] + boxes["caps"][2 * i:2 * i + 2]:
        line.set_color(COLORS[region_set])
    boxes["fliers"][i].set_markerfacecolor(COLORS[region_set])
ax_box.set_yticks(range(1, len(box_sets) + 1), box_sets, fontsize=8)
ax_box.axvline(0, color="#9c9c9c", linewidth=0.8, linestyle="--")
ax_box.spines[["top", "right"]].set_visible(False)
ax_box.set_xlabel("residual = predicted delta - observed delta")
ax.set_ylabel("density")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e5e5e5", linewidth=0.5)
ax.set_axisbelow(True)
ax.legend(loc="upper right", fontsize=8, frameon=False, labelspacing=1.0)

# NOTE (17/12/2026): equality of variances, for every pair of sets: Brown-Forsythe test (Levene centred on the
# median, robust to the non-normal residuals) + variance ratio with a bootstrap 95% CI (2,000 resamples).
test_lines = ["Equal variances? Brown-Forsythe test"]
rng = np.random.default_rng(1)
for set_a, set_b in itertools.combinations(residuals.keys(), 2):
    values_a, values_b = residuals[set_a], residuals[set_b]
    bf_stat, bf_p = st.levene(values_a, values_b, center="median")
    ratio = values_a.var(ddof=1) / values_b.var(ddof=1)
    boot = [rng.choice(values_a, len(values_a)).var() / rng.choice(values_b, len(values_b)).var() for _ in range(2000)]
    ci_low, ci_high = np.quantile(boot, [0.025, 0.975])
    p_text = "p < 1e-300" if bf_p == 0 else f"p = {bf_p:.2g}"
    test_lines.append(f"{set_a} vs {set_b}: W = {bf_stat:,.0f}, {p_text}")
    test_lines.append(f"   variance ratio = {ratio:.3f} (95% CI {ci_low:.3f}-{ci_high:.3f})")
    print(test_lines[-2], "|", test_lines[-1].strip())
ax.text(0.99, 0.62, "\n".join(test_lines), transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#333333")
ax.set_title("LinearRegression on delta (PRAD): out-of-fold residuals\n"
             "performance = mean \u00b1 SD over the 5 held-out folds of the residual step", fontsize=10)
fig.tight_layout()

os.makedirs(OUT_DIR, exist_ok=True)
for ext in ["png", "pdf"]:
    fig.savefig(f"{OUT_DIR}/residuals_LR_delta.{ext}", dpi=150)
for region_set, values in residuals.items():
    print(f"{region_set}: n={len(values)} R2 folds={np.round(performance[region_set][0], 3)} "
          f"RMSE folds={np.round(performance[region_set][1], 3)}")
print(f"written {OUT_DIR}/residuals_LR_delta.png/.pdf")
