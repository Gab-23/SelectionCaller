#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab: "add chaining vs no chaining") - the UNCHAINED reference model of one simulated world
(sim_semisynthetic_dataset.py): a single XGBoost Poisson model on the MISSENSE counts with offset log(sites_mis) only,
all features, no synonymous background (no chain). Its feature importance is compared, in sim_study_score.py, with the
selection model of the chained pilot (imp_sel of pilot_interaction_identity.py): if the chain is what separates the
roles, the unchained ranking should put the planted O (supply) features among its top "S" features, the chained
selection ranking should not.
Same features, folds (interleaved blocks of 100 bins, buffer rule), XGBoost settings and seeds (1 2 3) as the pilot;
importance = mean |SHAP| on the held-out bins of each fold, mean over seeds (as imp_sel).
Output: <world_dir>/unchained_importance.tsv (feature, imp_unchained, imp_unchained_sd, dev_expl_unchained_on_mis)
Usage : python sim_unchained_fit.py --world_dir <dir with sim_dataset.tsv> [--n_jobs 30]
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
p_.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
p_.add_argument("--block_bins", type=int, default=100)
p_.add_argument("--max_buffer_bins", type=int, default=2)
p_.add_argument("--contrast", default="mut_mis", choices=["mut_mis", "mut_trunc"],
                help="NOTE (02/12/2026): the class modelled (mut_trunc for the truncating-like scenario)")
a = p_.parse_args()
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")

d = pd.read_csv(f"{a.world_dir}/sim_dataset.tsv", sep="\t")
FEATS = [c for c in d.columns if not c.startswith(("mut_n_", "sites_")) and c not in ("binID", "cds_bp")]
cls = a.contrast.split("_")[1]
y, s = d[f"mut_n_{cls}"].to_numpy(float), d[f"sites_{cls}"].to_numpy(float)
X = d[FEATS].to_numpy(float)
chroms = d["binID"].str.split("_").str[0].to_numpy()


def corr_len(v, max_lag=3000):   # as the pilot (buffer of the CV)
    v = v - v.mean(); var = np.dot(v, v)
    if var == 0: return 1
    for lag in range(1, min(max_lag, len(v) - 1)):
        if np.dot(v[:-lag], v[lag:]) / var < 0.5: return lag
    return max_lag


rate = y / s
buffer = min(int(np.median([corr_len(rate[chroms == c]) for c in np.unique(chroms)])), a.max_buffer_bins)
folds = list(INTERLEAVED_KFOLD_IDXS(d["binID"].to_numpy(), 5, a.block_bins, buffer, MIN_TRAIN_FRACTION=0.05).values())


def deviance_poisson(yy, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(yy > 0, yy * np.log(np.where(yy > 0, yy, 1) / mu), 0.0) - (yy - mu))


imps, devs = [], []
for seed in a.seeds:
    imp, pred = np.zeros(len(FEATS)), np.full(len(d), np.nan)
    for tr, te in folds:
        mean_rate = np.log(y[tr].sum() / s[tr].sum())
        params = dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs, seed=seed)
        b = xgb.train(params, xgb.DMatrix(X[tr], label=y[tr], base_margin=np.log(s[tr]) + mean_rate),
                      num_boost_round=a.n_trees)
        dte = xgb.DMatrix(X[te], base_margin=np.log(s[te]) + mean_rate)
        imp += np.abs(b.predict(dte, pred_contribs=True)[:, :len(FEATS)]).sum(axis=0)
        pred[te] = b.predict(dte)
    imps.append(imp / len(d))
    const = s * y.sum() / s.sum()
    devs.append(1 - deviance_poisson(y, pred) / deviance_poisson(y, const))
imps = np.array(imps)
out = pd.DataFrame({"feature": FEATS, "imp_unchained": imps.mean(axis=0),
                    "imp_unchained_sd": imps.std(axis=0, ddof=1) if len(a.seeds) > 1 else np.nan,
                    "dev_expl_unchained_on_mis": np.mean(devs), "contrast": a.contrast})
out.to_csv(f"{a.world_dir}/unchained_importance.tsv", sep="\t", index=False)
print(f"unchained model ({a.contrast}): {len(FEATS)} features, seeds {a.seeds}, held-out deviance explained "
      f"{np.mean(devs):.4f}; written {a.world_dir}/unchained_importance.tsv")
