"""
BURNER (30/11/2026) - how well do ALL the features together recognise driver bins among coding bins? (Gab, 30/11/2026)
Context: pca_gene_axis.py found PC3 as the single axis most aligned with driver bins in coding bins (AUC ~0.24, i.e.
~1 SD shift). One unsupervised linear axis is only a lower bound: the background model (XGBoost) uses nonlinear
combinations of all features, so the "sponge" may be spread over several axes. This script measures the SUPERVISED
separability: if the features can recognise driver bins well, a background model trained on them can absorb selection.

Bins   : coding bins (cds_bp >= 500, the mutation models' bins).
Labels : driver bins = bins overlapping a cohort IntOGen gene (dist.to.closest.OG == 0 / dist.to.closest.TSG == 0, same
         rule as pca_gene_axis.py); groups any / OG / TSG, each vs all other coding bins. Used ONLY as the target here.
Features: the pilot's agnostic features with the pilot's NA rules (copied from pca_gene_axis.py: alteration targets,
         length_*, mut_n_*, sites_*, cds_bp and the OG/TSG distances excluded; gene-level NA -> 0; dist NA -> 2 Mb;
         >= 50% NA dropped; remaining NA -> median).
Models : logistic regression (L2, C = 1, balanced class weights) on standardised ranks = best single LINEAR combination;
         XGBoost (binary:logistic, depth 3, eta 0.05, 200 rounds, subsample/colsample 0.8) on the imputed values =
         nonlinear combinations, as the background model can use.
CV     : out-of-fold predictions with chromosomes as folds (5 folds of whole chromosomes), so bins of the same gene
         never sit in training and test at the same time.
Metrics: OOF AUC; OOF average precision (AP) vs the base rate (drivers are rare: AP is what "locating them" means).
Null   : the driver labels circularly shifted along the genome-ordered coding bins (N_SHIFTS shifts, >= 5% of the
         bins away), which keeps the clustering of driver bins; the whole CV is rerun per shift; p one-sided
         (null AUC >= observed AUC).
Extra  : XGBoost total-gain importance (top 15), refit on all coding bins, to see WHICH features recognise drivers.
Inputs (hardcoded, cluster): data/feature_matrix/<dataset of the cohort> (20 kb, v4).
Outputs: analyses/v4/<C>/20000bp/driver_separability/{separability.tsv, xgb_importance.tsv}
Usage  : python driver_separability.py <BRCA|LUAD> [n_jobs]   (n_jobs default: SLURM_CPUS_PER_TASK or 1)
"""
import sys, os, time
import numpy as np, pandas as pd
import xgboost as xgb
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score

DATASETS = {
    "BRCA": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
    "LUAD": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11",
}
MIN_CDS_BP = 500
N_FOLDS = 5
N_SHIFTS = 50
SEED = 1
XGB_PARAMS = dict(objective="binary:logistic", max_depth=3, eta=0.05, subsample=0.8, colsample_bytree=0.8,
                  eval_metric="auc", seed=SEED)
N_ROUNDS = 200

if len(sys.argv) not in (2, 3) or sys.argv[1] not in DATASETS:
    sys.exit(f"Usage: python driver_separability.py <{'|'.join(DATASETS)}> [n_jobs]")
cohort = sys.argv[1]
n_jobs = int(sys.argv[2]) if len(sys.argv) == 3 else int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
XGB_PARAMS["nthread"] = n_jobs
out_dir = f"analyses/v4/{cohort}/20000bp/driver_separability"
os.makedirs(out_dir, exist_ok=True)
rng = np.random.default_rng(SEED)
t0 = time.time()

# ---- data, coding bins in genome order ----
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

# ---- features: same exclusions and NA rules as pilot_omics_background.py / pca_gene_axis.py ----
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
n_na = X.isna().sum()
if n_na.sum():
    print(f"remaining NA -> median (bins per feature): {n_na[n_na > 0].to_dict()}")
    X = X.fillna(X.median())
constant = [c for c in FEATS if X[c].nunique() <= 1]
if constant:
    print(f"constant features in the coding bins, left out: {constant}")
    FEATS = [c for c in FEATS if c not in constant]
    X = X[FEATS]
X_raw = X.to_numpy()
R = X.rank(method="average")
X_rank = ((R - R.mean()) / R.std(ddof=0)).to_numpy()    # label-free transform: no leakage across folds
print(f"{len(FEATS)} features")

# ---- chromosome folds ----
chroms = np.array(sorted(D["chr"].unique()))
rng.shuffle(chroms)
fold_of_chrom = {c: i % N_FOLDS for i, c in enumerate(chroms)}
fold = D["chr"].map(fold_of_chrom).to_numpy()
for f in range(N_FOLDS):
    print(f"  fold {f}: chromosomes {sorted([c for c in chroms if fold_of_chrom[c] == f])}, {int((fold == f).sum())} bins")


def oof_predictions(y, model):
    """Out-of-fold probabilities with chromosome folds. A training fold without positives cannot be fitted: error."""
    pred = np.zeros(len(y))
    for f in range(N_FOLDS):
        train, test = fold != f, fold == f
        if y[train].sum() == 0:
            raise RuntimeError(f"fold {f}: no driver bins in the training chromosomes")
        if model == "logistic":
            clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)
            clf.fit(X_rank[train], y[train])
            pred[test] = clf.predict_proba(X_rank[test])[:, 1]
        else:
            booster = xgb.train(XGB_PARAMS, xgb.DMatrix(X_raw[train], label=y[train]), num_boost_round=N_ROUNDS)
            pred[test] = booster.predict(xgb.DMatrix(X_raw[test]))
    return pred


flags = pd.DataFrame({"OG": (D["dist.to.closest.OG"] == 0).to_numpy(),
                      "TSG": (D["dist.to.closest.TSG"] == 0).to_numpy()})
flags["any"] = flags.OG | flags.TSG
print(f"driver bins: OG {int(flags.OG.sum())}, TSG {int(flags.TSG.sum())}, any {int(flags['any'].sum())}")

n = len(D)
min_shift = max(1, n // 20)
shifts = rng.integers(min_shift, n - min_shift, N_SHIFTS)   # same shifts for every group and model
rows = []
for group in ("any", "OG", "TSG"):
    y = flags[group].to_numpy().astype(int)
    if y.sum() < 10:
        print(f"{group}: only {int(y.sum())} driver bins, skipped")
        continue
    for model in ("logistic", "xgboost"):
        pred = oof_predictions(y, model)
        auc = roc_auc_score(y, pred)
        ap = average_precision_score(y, pred)
        null_auc, null_ap = [], []
        for k in shifts:
            y_null = np.roll(y, k)
            p_null = oof_predictions(y_null, model)
            null_auc.append(roc_auc_score(y_null, p_null))
            null_ap.append(average_precision_score(y_null, p_null))
        null_auc, null_ap = np.array(null_auc), np.array(null_ap)
        row = dict(group=group, model=model, n_driver_bins=int(y.sum()), base_rate=y.mean(),
                   auc=auc, null_auc_mean=null_auc.mean(), null_auc_q95=np.quantile(null_auc, 0.95),
                   p_auc=(1 + np.sum(null_auc >= auc)) / (1 + N_SHIFTS),
                   ap=ap, ap_over_base=ap / y.mean(), null_ap_mean=null_ap.mean(),
                   p_ap=(1 + np.sum(null_ap >= ap)) / (1 + N_SHIFTS))
        rows.append(row)
        print(f"[{time.time() - t0:.0f}s] {group:>3} {model:>8}: AUC {auc:.3f} (null mean {row['null_auc_mean']:.3f}, "
              f"q95 {row['null_auc_q95']:.3f}, p {row['p_auc']:.3f}); AP {ap:.4f} = {row['ap_over_base']:.1f}x base "
              f"rate {y.mean():.4f} (null AP mean {row['null_ap_mean']:.4f}, p {row['p_ap']:.3f})")
pd.DataFrame(rows).to_csv(f"{out_dir}/separability.tsv", sep="\t", index=False)

# ---- which features recognise drivers: XGBoost gain on all coding bins ----
imp_rows = []
for group in ("any", "OG", "TSG"):
    y = flags[group].to_numpy().astype(int)
    if y.sum() < 10:
        continue
    booster = xgb.train(XGB_PARAMS, xgb.DMatrix(X_raw, label=y, feature_names=[f"f{i}" for i in range(len(FEATS))]),
                        num_boost_round=N_ROUNDS)
    gain = booster.get_score(importance_type="total_gain")
    gain = pd.Series({FEATS[int(k[1:])]: v for k, v in gain.items()}).sort_values(ascending=False)
    share = gain / gain.sum()
    print(f"\n{group}: top 15 features by XGBoost total gain (share): "
          + ", ".join(f"{f} {s:.2f}" for f, s in share.head(15).items()))
    imp_rows += [dict(group=group, feature=f, gain_share=s) for f, s in share.items()]
pd.DataFrame(imp_rows).to_csv(f"{out_dir}/xgb_importance.tsv", sep="\t", index=False)
print(f"\n[{time.time() - t0:.0f}s] written {out_dir}/separability.tsv, xgb_importance.tsv")
