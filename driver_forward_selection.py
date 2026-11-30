"""
BURNER (30/11/2026) - forward selection on the driver-separability test (Gab, 30/11/2026).
Same test as driver_separability.py (coding bins, driver bins vs other coding bins, chromosome-fold out-of-fold AUC),
but features are added one at a time; the AUC at each step shows WHICH features make the separability (the sponge)
grow fastest.

Order (Gab's choice): GREEDY FORWARD. At each step, the candidate feature that raises the out-of-fold AUC of the
logistic model most is added (logistic: cheap, and linear ~ XGBoost in driver_separability.py). XGBoost is then
evaluated along the same path (same feature order), not re-selected.
Groups: any / OG / TSG (each its own path).
Selection bias: choosing each step on the same CV makes the curve optimistic. Reference: N_NULL_PATHS greedy paths
run on circularly shifted driver labels (same procedure, logistic): the grey curves are what greedy selection reaches
with no real signal.
Steepness: delta AUC of each step; the TOP_STEPS largest increments per group and model are printed and marked.

Same bins / labels / features / NA rules / folds / models as driver_separability.py (copied: burner, no imports).
Inputs (hardcoded, cluster): data/feature_matrix/<dataset of the cohort> (20 kb, v4).
Outputs: analyses/v4/<C>/20000bp/driver_forward_selection/
  forward_path.tsv  (group, step, feature, auc_logistic, auc_xgboost, delta_logistic, delta_xgboost)
  null_paths.tsv    (group, null_path, step, auc_logistic)
  forward_auc.png / .pdf  (one panel per group: AUC vs step, feature names on the x axis)
Usage: python driver_forward_selection.py <BRCA|LUAD> [n_jobs]   (n_jobs default: SLURM_CPUS_PER_TASK or 1)
"""
import sys, os, time
import numpy as np, pandas as pd
import xgboost as xgb
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATASETS = {
    "BRCA": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
    "LUAD": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11",
}
MIN_CDS_BP = 500
N_FOLDS = 5
N_NULL_PATHS = 3
TOP_STEPS = 5
SEED = 1
XGB_PARAMS = dict(objective="binary:logistic", max_depth=3, eta=0.05, subsample=0.8, colsample_bytree=0.8,
                  eval_metric="auc", seed=SEED)
N_ROUNDS = 200

if len(sys.argv) not in (2, 3) or sys.argv[1] not in DATASETS:
    sys.exit(f"Usage: python driver_forward_selection.py <{'|'.join(DATASETS)}> [n_jobs]")
cohort = sys.argv[1]
n_jobs = int(sys.argv[2]) if len(sys.argv) == 3 else int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
XGB_PARAMS["nthread"] = n_jobs
out_dir = f"analyses/v4/{cohort}/20000bp/driver_forward_selection"
os.makedirs(out_dir, exist_ok=True)
rng = np.random.default_rng(SEED)
t0 = time.time()

# ---- data, coding bins in genome order (as driver_separability.py) ----
D = pd.read_csv(DATASETS[cohort], sep="\t")
for col in ("cds_bp", "dist.to.closest.OG", "dist.to.closest.TSG"):
    if col not in D.columns:
        sys.exit(f"ERROR: column {col} missing from {DATASETS[cohort]}")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
D = D.sort_values(["chr", "idx"]).reset_index(drop=True)
n_all = len(D)
D = D[D["cds_bp"].fillna(0) >= MIN_CDS_BP].reset_index(drop=True)
print(f"{cohort}: {len(D)} coding bins (cds_bp >= {MIN_CDS_BP}) of {n_all}")

# ---- features: same exclusions and NA rules as driver_separability.py ----
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
EXCLUDE = set(ALT + ["dist.to.closest.OG", "dist.to.closest.TSG", "cds_bp", "binID", "chr", "idx"]
              + [c for c in D.columns if c.startswith(("sites_", "wsites_"))])
FEATS = [c for c in D.columns if c not in EXCLUDE]
GENE_LEVEL_NA_TO_ZERO = [c for c in FEATS
                         if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                                  "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
                         or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs",
                                          "total_n_paralogs"))]
X = D[FEATS].astype(float).copy()
for c in GENE_LEVEL_NA_TO_ZERO:
    X[c] = X[c].fillna(0.0)
for c in [c for c in FEATS if c.startswith("dist")]:
    X[c] = X[c].fillna(2e6)
dropped = [c for c in FEATS if X[c].isna().mean() >= 0.5]
if dropped:
    print(f"features dropped (>= 50% NA): {dropped}")
FEATS = [c for c in FEATS if c not in dropped]
X = X[FEATS]
if X.isna().sum().sum():
    X = X.fillna(X.median())
constant = [c for c in FEATS if X[c].nunique() <= 1]
if constant:
    print(f"constant features in the coding bins, left out: {constant}")
    FEATS = [c for c in FEATS if c not in constant]
    X = X[FEATS]
X_raw = X.to_numpy()
R = X.rank(method="average")
X_rank = ((R - R.mean()) / R.std(ddof=0)).to_numpy()
print(f"{len(FEATS)} features")

# ---- chromosome folds (same seed and rule as driver_separability.py) ----
chroms = np.array(sorted(D["chr"].unique()))
rng.shuffle(chroms)
fold_of_chrom = {c: i % N_FOLDS for i, c in enumerate(chroms)}
fold = D["chr"].map(fold_of_chrom).to_numpy()


def oof_auc_logistic(y, cols):
    pred = np.zeros(len(y))
    for f in range(N_FOLDS):
        train, test = fold != f, fold == f
        clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)
        clf.fit(X_rank[np.ix_(train, cols)], y[train])
        pred[test] = clf.predict_proba(X_rank[np.ix_(test, cols)])[:, 1]
    return roc_auc_score(y, pred)


def oof_auc_xgboost(y, cols):
    pred = np.zeros(len(y))
    for f in range(N_FOLDS):
        train, test = fold != f, fold == f
        booster = xgb.train(XGB_PARAMS, xgb.DMatrix(X_raw[np.ix_(train, cols)], label=y[train]),
                            num_boost_round=N_ROUNDS)
        pred[test] = booster.predict(xgb.DMatrix(X_raw[np.ix_(test, cols)]))
    return roc_auc_score(y, pred)


def greedy_path(y):
    """Greedy forward selection on the logistic OOF AUC. Returns (feature indices in order, AUC after each step)."""
    chosen, aucs = [], []
    remaining = list(range(len(FEATS)))
    while remaining:
        cand_auc = Parallel(n_jobs=n_jobs)(delayed(oof_auc_logistic)(y, chosen + [j]) for j in remaining)
        best = int(np.argmax(cand_auc))              # ties: first candidate in column order
        chosen.append(remaining.pop(best))
        aucs.append(cand_auc[best])
    return chosen, aucs


flags = pd.DataFrame({"OG": (D["dist.to.closest.OG"] == 0).to_numpy(),
                      "TSG": (D["dist.to.closest.TSG"] == 0).to_numpy()})
flags["any"] = flags.OG | flags.TSG
print(f"driver bins: OG {int(flags.OG.sum())}, TSG {int(flags.TSG.sum())}, any {int(flags['any'].sum())}")
n = len(D)
min_shift = max(1, n // 20)
null_shifts = rng.integers(min_shift, n - min_shift, N_NULL_PATHS)

GROUPS = [g for g in ("any", "OG", "TSG") if flags[g].sum() >= 10]
path_rows, null_rows = [], []
for group in GROUPS:
    y = flags[group].to_numpy().astype(int)
    order, auc_log = greedy_path(y)
    print(f"[{time.time() - t0:.0f}s] {group}: greedy logistic path done")
    auc_xgb = [oof_auc_xgboost(y, order[:k + 1]) for k in range(len(order))]
    print(f"[{time.time() - t0:.0f}s] {group}: XGBoost along the path done")
    for k, j in enumerate(order):
        path_rows.append(dict(group=group, step=k + 1, feature=FEATS[j], auc_logistic=auc_log[k], auc_xgboost=auc_xgb[k],
                              delta_logistic=auc_log[k] - (auc_log[k - 1] if k else 0.5),
                              delta_xgboost=auc_xgb[k] - (auc_xgb[k - 1] if k else 0.5)))
    for i, shift in enumerate(null_shifts):
        _, auc_null = greedy_path(np.roll(y, shift))
        null_rows += [dict(group=group, null_path=i + 1, step=k + 1, auc_logistic=a) for k, a in enumerate(auc_null)]
    print(f"[{time.time() - t0:.0f}s] {group}: {N_NULL_PATHS} null paths done")

P = pd.DataFrame(path_rows)
N = pd.DataFrame(null_rows)
P.to_csv(f"{out_dir}/forward_path.tsv", sep="\t", index=False)
N.to_csv(f"{out_dir}/null_paths.tsv", sep="\t", index=False)

# ---- printed summary: path and steepest steps ----
for group in GROUPS:
    g = P[P.group == group]
    print(f"\n=== {group}: greedy path (step feature: AUC logistic / XGBoost) ===")
    for r in g.itertuples():
        print(f"  {r.step:>2} {r.feature:<32} {r.auc_logistic:.3f} / {r.auc_xgboost:.3f}")
    null_final = N[N.group == group].groupby("null_path").auc_logistic.max()
    print(f"  null paths (shifted labels): max AUC reached {', '.join(f'{v:.3f}' for v in null_final)}")
    for model in ("logistic", "xgboost"):
        top = g.nlargest(TOP_STEPS, f"delta_{model}")
        print(f"  steepest {model} steps: " + ", ".join(f"#{r.step} {r.feature} {getattr(r, 'delta_' + model):+.3f}"
                                                        for r in top.itertuples()))

# ---- plot: one panel per group, AUC vs step ----
fig, axes = plt.subplots(len(GROUPS), 1, figsize=(max(10, 0.22 * len(FEATS)), 4.2 * len(GROUPS)), squeeze=False)
for ax, group in zip(axes[:, 0], GROUPS):
    g = P[P.group == group]
    for i, (_, nn) in enumerate(N[N.group == group].groupby("null_path")):
        ax.plot(nn.step, nn.auc_logistic, color="0.7", lw=1, label="greedy on shifted labels (null)" if i == 0 else None)
    ax.plot(g.step, g.auc_logistic, color="#1f77b4", lw=1.8, marker="o", ms=3, label="logistic (greedy)")
    ax.plot(g.step, g.auc_xgboost, color="#d62728", lw=1.8, marker="o", ms=3, label="XGBoost (same order)")
    top = g.nlargest(TOP_STEPS, "delta_logistic")
    ax.scatter(top.step, top.auc_logistic, s=70, facecolors="none", edgecolors="black", zorder=3,
               label=f"{TOP_STEPS} steepest logistic steps")
    ax.axhline(0.5, color="black", lw=0.6, ls=":")
    ax.set_ylim(0.4, 1.0)
    ax.set_xlim(0.5, len(FEATS) + 0.5)
    ax.set_xticks(g.step)
    ax.set_xticklabels(g.feature, rotation=90, fontsize=6)
    ax.set_ylabel("out-of-fold AUC")
    ax.set_title(f"{cohort} 20 kb coding bins - drivers: {group} (n = {int(flags[group].sum())} bins)")
    ax.legend(fontsize=7, loc="lower right")
axes[-1, 0].set_xlabel("feature added at each step (greedy forward order)")
fig.tight_layout()
fig.savefig(f"{out_dir}/forward_auc.png", dpi=150)
fig.savefig(f"{out_dir}/forward_auc.pdf")
print(f"\n[{time.time() - t0:.0f}s] written {out_dir}/forward_path.tsv, null_paths.tsv, forward_auc.png/.pdf")
