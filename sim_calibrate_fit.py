#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab) - quick calibration fit of one simulated world (sim_semisynthetic_dataset.py): the chained
model's BACKGROUND only (no selection model, no shadows, no null reruns), to compare the simulated worlds with the real
cohort before running the S test on them. Same features, folds (interleaved blocks of 100 bins, buffer rule), XGBoost
settings and exposure as pilot_interaction_identity.py, 1 seed.
Metrics (held-out, as model_fit.tsv of the pilot):
  dev_bg_on_syn       deviance explained by the background on synonymous counts (vs the constant rate)
  dev_offset_on_mis   deviance explained by the background offset on missense (class scale fitted per fold)
  + the count summaries of world.tsv (totals, zero share, variance / mean, share and obs/exp of the selected bins)
Real targets (n2000 runs, mean of 3 seeds): LUAD bg 0.213, offset 0.312; BRCA bg 0.032, offset 0.040; LUAD synonymous
  variance / mean 3.83, zero share 0.374 (world.tsv real_* columns give them per cohort).
Output: <world_dir>/calibration_fit.tsv
Usage : python sim_calibrate_fit.py --world_dir <dir with sim_dataset.tsv and world.tsv> [--n_jobs 30]
"""
import argparse, os, sys
import numpy as np, pandas as pd
import xgboost as xgb

sys.path.insert(0, os.getcwd())
try:
    from workflow.scripts.helpers.INTERLEAVED_KFOLD_IDXS import INTERLEAVED_KFOLD_IDXS
except ImportError:
    sys.exit("workflow/scripts/helpers/INTERLEAVED_KFOLD_IDXS.py is needed: run from the root of the repository.")
p_ = argparse.ArgumentParser()
p_.add_argument("--world_dir", required=True)
p_.add_argument("--n_jobs", type=int, default=30)
p_.add_argument("--n_trees", type=int, default=300)
p_.add_argument("--block_bins", type=int, default=100)
p_.add_argument("--max_buffer_bins", type=int, default=2)
a = p_.parse_args()
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")

d = pd.read_csv(f"{a.world_dir}/sim_dataset.tsv", sep="\t")
FEATS = [c for c in d.columns if not c.startswith(("mut_n_", "sites_")) and c not in ("binID", "cds_bp")]
y_syn, s_syn = d["mut_n_syn"].to_numpy(float), d["sites_syn"].to_numpy(float)
y_mis, s_mis = d["mut_n_mis"].to_numpy(float), d["sites_mis"].to_numpy(float)
X = d[FEATS].to_numpy(float)
chroms = d["binID"].str.split("_").str[0].to_numpy()


def corr_len(y, max_lag=3000):   # as the pilot (buffer of the CV)
    y = y - y.mean(); v = np.dot(y, y)
    if v == 0: return 1
    for lag in range(1, min(max_lag, len(y) - 1)):
        if np.dot(y[:-lag], y[lag:]) / v < 0.5: return lag
    return max_lag


rate = y_mis / s_mis
buffer = min(int(np.median([corr_len(rate[chroms == c]) for c in np.unique(chroms)])), a.max_buffer_bins)
folds = list(INTERLEAVED_KFOLD_IDXS(d["binID"].to_numpy(), 5, a.block_bins, buffer, MIN_TRAIN_FRACTION=0.05).values())


def deviance_poisson(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


lograte, pred_syn, pred_off = np.full(len(d), np.nan), np.full(len(d), np.nan), np.full(len(d), np.nan)
for tr, te in folds:
    syn_mean = np.log(max(y_syn[tr].sum(), 1e-12) / s_syn[tr].sum())
    params = dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs, seed=1)
    b = xgb.train(params, xgb.DMatrix(X[tr], label=y_syn[tr], base_margin=np.log(s_syn[tr]) + syn_mean),
                  num_boost_round=a.n_trees)
    lograte[te] = b.predict(xgb.DMatrix(X[te], base_margin=np.full(len(te), syn_mean)), output_margin=True)
    pred_syn[te] = s_syn[te] * np.exp(lograte[te])
for tr, te in folds:   # offset of the class: class scale fitted on the training bins of each fold (as the pilot)
    expected = s_mis * np.exp(lograte)
    scale = y_mis[tr].sum() / expected[tr].sum()
    pred_off[te] = expected[te] * scale
const_syn = s_syn * y_syn.sum() / s_syn.sum()
const_mis = s_mis * y_mis.sum() / s_mis.sum()
W = pd.read_csv(f"{a.world_dir}/world.tsv", sep="\t").iloc[0]
out = dict(world_dir=a.world_dir, scenario=W["scenario"], rep=W["rep"], overrides=W.get("overrides", ""),
           SD_LOG_SUPPLY=W["SD_LOG_SUPPLY"], SD_NOISE=W.get("SD_NOISE", 0.0), n_bins=len(d), n_features=len(FEATS),
           dev_bg_on_syn=1 - deviance_poisson(y_syn, pred_syn) / deviance_poisson(y_syn, const_syn),
           dev_offset_on_mis=1 - deviance_poisson(y_mis, pred_off) / deviance_poisson(y_mis, const_mis),
           syn_zero_share_real=W["real_syn_zero_share"], syn_zero_share_sim=W["sim_syn_zero_share"],
           syn_var_mean_real=W["real_syn_var_mean"], syn_var_mean_sim=W["sim_syn_var_mean"],
           share_bins_pos_sel=W["share_bins_positive_selection"], oe_pos_sel=W["oe_positive_selection_bins"])
pd.DataFrame([out]).to_csv(f"{a.world_dir}/calibration_fit.tsv", sep="\t", index=False)
print("  ".join(f"{k}={v:.4f}" if isinstance(v, float) else f"{k}={v}" for k, v in out.items()))
