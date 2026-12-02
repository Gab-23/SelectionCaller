#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab) - tuning of the BACKGROUND (O) shadow threshold of the chained identity model by performance
recovery, and comparison of the feature sets (full / only O / O+S / S isolated + random control).
Reads a finished max-of-shadows run of pilot_interaction_identity.py (chained_identity.tsv) and REFITS models only (no
null reruns, no shadows in the refits). Same data rules, folds (interleaved blocks, same buffer rule), XGBoost settings
and seeds as the pilot.

1. Sweep (background model only, synonymous counts, offset log(sites)): candidate thresholds = quantiles of the shadow
   importances of the background model of the run (SWEEP_QUANTILES, fixed before seeing any result: 0.50, 0.55, ...,
   1.00 = max, the old rule). Feature set of a threshold = real features with imp_bg (run) > threshold. Each set is
   refitted; metric = held-out deviance explained on synonymous counts (vs the constant rate, as model_fit.tsv),
   per fold (mean over seeds). Reference = the model with all real features (69).
   Tuned threshold (1-SE rule, as glmnet lambda.1se): the HIGHEST threshold (fewest features) whose mean fold
   deviance explained is >= mean of the full model - 1 SE of the full model (SE = sd over folds / sqrt(n folds)).
   If no candidate qualifies, the tuned set = all features (logged).
   Limit: the ranking (imp_bg of the run) and the evaluation use the same folds (mildly optimistic, no nested CV).
2. Labels with the tuned background threshold: O-set = imp_bg > tuned threshold. Selection call UNCHANGED (as decided
   01/12): imp_sel > max of the selection shadows (thr_sel of the run) AND p < 0.05, for three corrections (uncorrected
   p_sel, BH p_sel_bh, max-T p_sel_maxT), reported side by side (decision pending with the supervisor). S-set = S + both.
3. Comparison (Gab's grid, 02/12): chained model refitted with (background features / selection features):
     full        all / all
     only_O      O-set / O-set
     O_plus_S    O-set + S-set / O-set + S-set               (per correction)
     S_isolated  O-set / S-set                               (per correction)
     control     O-set / random non-S sets of the size of the S-set, --n_random draws (per correction): the null of
                 "S predictors find drivers" at equal number of features (pool = all features minus the S-set).
   Metrics (mean over seeds): deviance explained of the background on synonymous, of the background offset on the
   contrast class, of the selection model on top of the offset; driver check of the out-of-fold selection multiplier
   (AUC and AP / base rate, OG / TSG / any, driver bins = dist.to.closest.OG/TSG == 0, as the pilot --driver_check).
   S_isolated vs control: empirical p = (1 + #control >= S_isolated) / (1 + n_random), per metric, one-sided.
   Controls use the seeds of --control_seeds (default the first seed) for speed; S_isolated is compared with its own
   value on the same seeds (column control_seeds of the output).
NOTE (02/12/2026, Gab: "separate the whole ideas"): two ways of finding drivers, scored separately.
  A. detection by EXCESS (background only, no selection model): expected count of the class = O-set background
     offset (sites x background rate x class scale, out of fold). Score of a bin = -log10 of the Poisson upper-tail
     mid-p of its OBSERVED count given the expected (P(Y > y) + 0.5 P(Y = y); mid-p breaks the ties of small counts).
     Configs bg_O (O-set) and bg_all (all features, reference). Metrics: AUC / AP of the score on driver bins;
     observed / expected (sum y / sum expected) in driver bins (OG, TSG, any) and in non-driver bins.
     Output detection_excess.tsv.
  B. MODELLED selection (selection layer on top of the background): the selection model predicts the excess from the
     features. Columns added to comparison.tsv (computed on the predictions averaged over seeds):
       auc_* / ap_over_base_*        (as before) ranking by the modelled multiplier f(x) (features only: the bin's
                                     own count never enters)
       resid_auc_* / resid_ap_*      excess LEFT after the selection model: same Poisson score with expected = the
                                     selection prediction; if the layer models the drivers it should drop vs A
       oe_resid_<g>                  observed / selection prediction in the bins of group g (1 = nothing left)
       oe_offset_<g>                 observed / background offset in the bins of group g (excess before selection)
       localdev_<g>                  deviance explained by the selection model over the offset IN the bins of group g
                                     (g = OG, TSG, any, nondriver): positive = the layer explains the excess there
       *_se                          SE by bootstrap over driver clusters (runs of driver bins on one chromosome with
                                     gaps <= GENE_GAP_BINS, a proxy for genes: the dataset has no gene name per bin),
                                     N_BOOT resamples; not computed for the control draws
     New config sel_all: background O-set / selection all features (separates the background from the selection
     features in the "full" row, which changes both).
  Driver labels as before (dist.to.closest.OG / TSG == 0 = the bin overlaps the IntOGen transcript span of a cohort
  driver; ambiguous-role drivers and other cancer types are in the negative class).
Outputs (--out_dir)
  sweep.tsv         per candidate threshold: quantile, threshold, n_features, dev_expl per fold (mean over seeds), mean,
                    se, recovery (% of the full model), chosen
  tuned_labels.tsv  per real feature: imp_bg, imp_sel, p values, bg_sig_tuned, label_<correction> (O/S/both/none)
  comparison.tsv    per config (and correction): feature counts, deviance explained, driver AUC / AP
  control_null.tsv  per random draw: correction, draw, metrics
  detection_excess.tsv  (02/12) part A, per background config
  bins.tsv          (02/12, only with --save_bins) per bin: binID, observed count of the class, background offset of
                    the O-set (expected, seed mean), selection prediction of each main config (seed mean), driver flags
                    and the values of every S-set feature; for figures of single cases (e.g. plot_haplo_case.py)
  settings.tsv      the arguments
Usage (cluster, pilot env, repository root; same arguments as the pilot run, plus --run_dir):
  python tune_bg_threshold_identity.py --dataset data/feature_matrix/<20 kb dataset> --gene_na_to_zero \
      --exposure_file analyses/v4/<C>/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv --block_bins 100 \
      --contrast mut_mis --run_dir analyses/v4/<C>/20000bp/chained_identity_wsites_n2000/mut_mis \
      --n_jobs 60 --out_dir analyses/v4/<C>/20000bp/bg_threshold_tuning/mut_mis
"""
import argparse, os, sys, time, threading
import numpy as np, pandas as pd
import xgboost as xgb
from sklearn.metrics import roc_auc_score, average_precision_score
from scipy.stats import poisson
from joblib import Parallel, delayed

sys.path.insert(0, os.getcwd())
try:
    from workflow.scripts.helpers.INTERLEAVED_KFOLD_IDXS import INTERLEAVED_KFOLD_IDXS
except ImportError:
    sys.exit("workflow/scripts/helpers/INTERLEAVED_KFOLD_IDXS.py is needed: run from the root of the repository.")

p = argparse.ArgumentParser()
p.add_argument("--dataset", required=True)
p.add_argument("--exposure_file", required=True, help="bin_weighted_sites.tsv (wsites_* exposure, as the wsites runs)")
p.add_argument("--run_dir", required=True, help="<run>/<contrast> folder with chained_identity.tsv (max-of-shadows run)")
p.add_argument("--contrast", required=True, choices=["mut_mis", "mut_trunc"])
p.add_argument("--gene_na_to_zero", action="store_true")
p.add_argument("--min_exonic_bp", type=float, default=500)
p.add_argument("--n_splits", type=int, default=5)
p.add_argument("--block_bins", type=int, default=100)
p.add_argument("--max_buffer_bins", type=int, default=2)
p.add_argument("--n_trees", type=int, default=300)
p.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
p.add_argument("--control_seeds", type=int, nargs="+", default=None, help="seeds of the control draws (default: first seed)")
p.add_argument("--n_random", type=int, default=100, help="random non-S feature sets per correction (control)")
p.add_argument("--alpha", type=float, default=0.05)
p.add_argument("--random_seed", type=int, default=1)
p.add_argument("--n_jobs", type=int, default=4)
p.add_argument("--workers", type=int, default=1, help="control draws fitted in parallel threads")
p.add_argument("--save_bins", action="store_true",
               help="NOTE (02/12/2026): write bins.tsv (per-bin observed, offset and predictions of the main configs)")
p.add_argument("--out_dir", required=True)
a = p.parse_args()
control_seeds = a.control_seeds if a.control_seeds is not None else a.seeds[:1]
os.makedirs(a.out_dir, exist_ok=True)
pd.DataFrame([vars(a)]).to_csv(f"{a.out_dir}/settings.tsv", sep="\t", index=False)
t0 = time.time()
def log(msg): print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)

SWEEP_QUANTILES = [round(q, 2) for q in np.arange(0.50, 1.0001, 0.05)]   # fixed grid (1.00 = max, the old rule)
CORRECTIONS = [("uncorrected", "p_sel"), ("BH", "p_sel_bh"), ("maxT", "p_sel_maxT")]
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")
syn_count, syn_sites = "mut_n_syn", "wsites_syn"
con_count, con_sites = {"mut_mis": ("mut_n_mis", "wsites_mis"), "mut_trunc": ("mut_n_trunc", "wsites_trunc")}[a.contrast]

# ============================ data and feature set (copied from pilot_interaction_identity.py) ============================
# NOTE (02/12/2026, Gab): progress log lines (reading, every background fit, every config, control draws with ETA)
log(f"reading dataset {a.dataset}")
D = pd.read_csv(a.dataset, sep="\t")
log(f"  dataset read: {len(D)} rows, {D.shape[1]} columns; reading exposure {a.exposure_file}")
W = pd.read_csv(a.exposure_file, sep="\t", dtype={"binID": str})
need = ["binID", "wsites_syn", "wsites_mis", "wsites_trunc"]
if [c for c in need if c not in W.columns]:
    sys.exit(f"ERROR: {a.exposure_file} lacks {[c for c in need if c not in W.columns]}")
D = D.merge(W[need], on="binID", how="left")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
chrom_order = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
D = D.sort_values(["chr", "idx"], key=lambda s: s.map(chrom_order) if s.name == "chr" else s).reset_index(drop=True)
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
VALIDATION_ONLY = [c for c in ("dist.to.closest.OG", "dist.to.closest.TSG") if c in D.columns]
EXPOSURE = [c for c in D.columns if c.startswith(("sites_", "wsites_"))]
FEATS = [c for c in D.columns if c not in ALT + VALIDATION_ONLY + EXPOSURE + ["cds_bp", "binID", "chr", "idx"]]
if a.gene_na_to_zero:
    gene_level = [c for c in FEATS
                  if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                           "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
                  or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
    for c in gene_level:
        D[c] = D[c].fillna(0)
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = D[c].fillna(2e6)
too_many_na = [c for c in FEATS if D[c].isna().mean() >= 0.5]
constant = [c for c in FEATS if c not in too_many_na and D[c].nunique() <= 1]
FEATS = [c for c in FEATS if c not in too_many_na + constant]
eig = [c for c in FEATS if c.startswith("eigen_")]
if eig and "GC_content" in FEATS:
    for ch, rows in D.groupby("chr").groups.items():
        for c in eig:
            r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0:
                D.loc[rows, c] = -D.loc[rows, c]

# run results: real features must be the same as here (same dataset and options as the run)
R = pd.read_csv(f"{a.run_dir}/chained_identity.tsv", sep="\t")
R = R[R["contrast"] == a.contrast]
if R["feature"].astype(str).str.startswith("SHADOW").any():
    sys.exit(f"ERROR: {a.run_dir} is a per_feature shadow run: this script needs a max-of-shadows run")
SH = R[R["shadow"].astype(bool)]
R = R[~R["shadow"].astype(bool)].set_index("feature")
if sorted(R.index) != sorted(FEATS):
    sys.exit(f"ERROR: features of {a.run_dir} differ from the dataset here (only run: {sorted(set(R.index) - set(FEATS))}, "
             f"only here: {sorted(set(FEATS) - set(R.index))}): use the dataset and options of the run")
log(f"{len(D)} bins, {len(FEATS)} features (same as the run); {len(SH)} shadows in the run")

keep = (D["cds_bp"] >= a.min_exonic_bp) & (D[syn_sites] > 0) & (D[con_sites] > 0) & D[syn_count].notna() & D[con_count].notna()
d = D[keep].reset_index(drop=True)
log(f"{a.contrast}: {len(D) - len(d)} of {len(D)} bins removed (cds_bp < {a.min_exonic_bp:g}, no sites or NA count); "
    f"{len(d)} bins")
n_bins = len(d)
chroms = d["chr"].to_numpy()
y_syn = d[syn_count].to_numpy(float); s_syn = d[syn_sites].to_numpy(float)
y_con = d[con_count].to_numpy(float); s_con = d[con_sites].to_numpy(float)
flags = {"OG": (d["dist.to.closest.OG"] == 0).to_numpy(), "TSG": (d["dist.to.closest.TSG"] == 0).to_numpy()}
flags["any"] = flags["OG"] | flags["TSG"]


def corr_len(y, max_lag=3000):
    y = y - y.mean(); v = np.dot(y, y)
    if v == 0: return 1
    for lag in range(1, min(max_lag, len(y) - 1)):
        if np.dot(y[:-lag], y[lag:]) / v < 0.5: return lag
    return max_lag


rate = y_con / s_con
buffer = min(int(np.median([corr_len(rate[chroms == c]) for c in np.unique(chroms)])), a.max_buffer_bins)
folds = list(INTERLEAVED_KFOLD_IDXS(d["binID"].to_numpy(), a.n_splits, a.block_bins, buffer, MIN_TRAIN_FRACTION=0.05).values())
log(f"buffer {buffer} bins, {len(folds)} folds, seeds {a.seeds}")


def deviance_poisson(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def fit_poisson(X, y, log_offset, seed, nthread):
    params = dict(XGB_PARAMS, objective="count:poisson", nthread=nthread, seed=seed)
    return xgb.train(params, xgb.DMatrix(X, label=y, base_margin=log_offset), num_boost_round=a.n_trees)


const_syn = s_syn * y_syn.sum() / s_syn.sum()   # constant rate (as model_fit.tsv of the pilot)
const_con = s_con * y_con.sum() / s_con.sum()


def background(feats, seed, nthread):
    """Out-of-fold background log-rate per site (no offset) and predicted synonymous counts (as the pilot)."""
    X = d[feats].to_numpy(float)
    lograte, pred = np.full(n_bins, np.nan), np.full(n_bins, np.nan)
    for tr, te in folds:
        syn_mean = np.log(max(y_syn[tr].sum(), 1e-12) / s_syn[tr].sum())
        booster = fit_poisson(X[tr], y_syn[tr], np.log(s_syn[tr]) + syn_mean, seed, nthread)
        lograte[te] = booster.predict(xgb.DMatrix(X[te], base_margin=np.full(len(te), syn_mean)), output_margin=True)
        pred[te] = s_syn[te] * np.exp(lograte[te])
    return lograte, pred


def selection(feats, bg_lograte, seed, nthread):
    """Out-of-fold selection model on top of the background offset (as the pilot); returns predictions and offsets."""
    X = d[feats].to_numpy(float)
    expected = s_con * np.exp(bg_lograte)
    pred_con, pred_off = np.full(n_bins, np.nan), np.full(n_bins, np.nan)
    for tr, te in folds:
        scale = np.log(max(y_con[tr].sum(), 1e-12) / expected[tr].sum())
        offset = np.log(expected) + scale
        booster = fit_poisson(X[tr], y_con[tr], offset[tr], seed, nthread)
        pred_con[te] = booster.predict(xgb.DMatrix(X[te], base_margin=offset[te]))
        pred_off[te] = np.exp(offset[te])
    return pred_con, pred_off


def fold_dev_expl(y, pred, const):
    return np.array([1 - deviance_poisson(y[te], pred[te]) / deviance_poisson(y[te], const[te]) for _, te in folds])


def driver_metrics(log_mult):
    out = {}
    for g, f in flags.items():
        if f.sum() < 10:
            continue
        out[f"auc_{g}"] = roc_auc_score(f.astype(int), log_mult)
        out[f"ap_over_base_{g}"] = average_precision_score(f.astype(int), log_mult) / f.mean()
    return out


# NOTE (02/12/2026): helpers of parts A and B (excess detection, residual excess, local deviance, cluster bootstrap)
GENE_GAP_BINS = 10   # driver bins closer than this (in bins, same chromosome) are one cluster (~ one gene)
N_BOOT = 200


def class_offset(bg_lograte):
    """Out-of-fold expected count of the class from the background (same formula as selection(): class scale fitted
    on the training bins of each fold)."""
    expected = s_con * np.exp(bg_lograte)
    off = np.full(n_bins, np.nan)
    for tr, te in folds:
        scale = np.log(max(y_con[tr].sum(), 1e-12) / expected[tr].sum())
        off[te] = expected[te] * np.exp(scale)
    return off


def excess_score(y, mu):
    """-log10 Poisson upper-tail mid-p of the observed count y given the expected mu (higher = more excess)."""
    midp = poisson.sf(y, mu) + 0.5 * poisson.pmf(y, mu)
    return -np.log10(np.clip(midp, 1e-300, None))


def ranking_metrics(score, prefix):
    out = {}
    for g, f in flags.items():
        if f.sum() < 10:
            continue
        out[f"{prefix}auc_{g}"] = roc_auc_score(f.astype(int), score)
        out[f"{prefix}ap_over_base_{g}"] = average_precision_score(f.astype(int), score) / f.mean()
    return out


def driver_clusters(mask):
    """Cluster id per bin of the mask: consecutive driver bins (genome order) on one chromosome, gap <= GENE_GAP_BINS."""
    rows = np.where(mask)[0]
    cid, ids, last_chr, last_idx = -1, np.full(len(rows), -1), None, None
    idx = d["idx"].to_numpy()
    for k, r in enumerate(rows):
        if chroms[r] != last_chr or idx[r] - last_idx > GENE_GAP_BINS:
            cid += 1
        ids[k] = cid
        last_chr, last_idx = chroms[r], idx[r]
    return rows, ids


CLUSTERS = {g: driver_clusters(f) for g, f in flags.items()}
NONDRIVER = ~flags["any"]


def local_dev(y, pc, po):
    den = deviance_poisson(y, po)
    return 1 - deviance_poisson(y, pc) / den if den > 0 else np.nan


def group_metrics(pred_con, pred_off, boot, rng_boot):
    """obs/exp (offset and residual) and local deviance explained per group; bootstrap SE over clusters if boot."""
    out = {}
    groups = {g: f for g, f in flags.items() if f.sum() >= 10}
    for g, f in list(groups.items()) + [("nondriver", NONDRIVER)]:
        y, pc, po = y_con[f], pred_con[f], pred_off[f]
        out[f"oe_offset_{g}"] = y.sum() / po.sum()
        out[f"oe_resid_{g}"] = y.sum() / pc.sum()
        out[f"localdev_{g}"] = local_dev(y, pc, po)
        out[f"n_bins_{g}"] = int(f.sum())
        if boot and g != "nondriver":
            rows, ids = CLUSTERS[g]
            n_cl = ids.max() + 1
            out[f"n_clusters_{g}"] = int(n_cl)
            bs = {"oe_offset": [], "oe_resid": [], "localdev": []}
            for _ in range(N_BOOT):
                pick = rng_boot.integers(0, n_cl, n_cl)
                rr = np.concatenate([rows[ids == c] for c in pick])
                bs["oe_offset"].append(y_con[rr].sum() / pred_off[rr].sum())
                bs["oe_resid"].append(y_con[rr].sum() / pred_con[rr].sum())
                bs["localdev"].append(local_dev(y_con[rr], pred_con[rr], pred_off[rr]))
            for k_, v in bs.items():
                out[f"{k_}_{g}_se"] = np.nanstd(v, ddof=1)
    return out


# ================================== 1. sweep of the background threshold ==================================
bg_cache = {}   # (feature set, seed) -> (lograte, pred_syn): each background is fitted once


def background_all_seeds(feats, seeds):
    for s in seeds:
        if (tuple(feats), s) not in bg_cache:
            t_fit = time.time()
            bg_cache[(tuple(feats), s)] = background(feats, s, a.n_jobs)
            log(f"    background fit: {len(feats)} features, seed {s}: {time.time() - t_fit:.0f}s")
        else:
            log(f"    background fit: {len(feats)} features, seed {s}: cached")
    return [bg_cache[(tuple(feats), s)] for s in seeds]


sweep_rows = []
candidates = [("all", 0.0, list(FEATS))]
for q in SWEEP_QUANTILES:
    thr = float(np.quantile(SH["imp_bg"], q))
    candidates.append((q, thr, [f for f in FEATS if R.loc[f, "imp_bg"] > thr]))
log(f"=== 1. sweep: {len(candidates)} candidate sets ({len(set(tuple(f) for _, _, f in candidates))} distinct), "
    f"{len(a.seeds)} seeds each")
for i_c, (q, thr, feats) in enumerate(candidates):
    log(f"  sweep {i_c + 1}/{len(candidates)}: q {q}, threshold {thr:.4g}, {len(feats)} features")
    if not feats:
        log(f"  sweep q {q}: threshold {thr:.4g} leaves no feature: skipped")
        sweep_rows.append(dict(quantile=q, threshold=thr, n_features=0))
        continue
    runs = background_all_seeds(feats, a.seeds)
    per_fold = np.mean([fold_dev_expl(y_syn, pred, const_syn) for _, pred in runs], axis=0)
    pooled = np.mean([1 - deviance_poisson(y_syn, pred) / deviance_poisson(y_syn, const_syn) for _, pred in runs])
    row = dict(quantile=q, threshold=thr, n_features=len(feats), dev_expl_mean=per_fold.mean(),
               dev_expl_se=per_fold.std(ddof=1) / np.sqrt(len(per_fold)), dev_expl_pooled=pooled,
               features=",".join(feats))
    row.update({f"dev_expl_fold{k + 1}": v for k, v in enumerate(per_fold)})
    sweep_rows.append(row)
    log(f"  sweep q {q}: threshold {thr:.4g}, {len(feats)} features, fold-mean deviance explained {row['dev_expl_mean']:.4f} "
        f"(se {row['dev_expl_se']:.4f}), pooled {pooled:.4f}")
S_ = pd.DataFrame(sweep_rows)
full = S_[S_["quantile"] == "all"].iloc[0]
bar = full["dev_expl_mean"] - full["dev_expl_se"]
S_["recovery_pct"] = 100 * S_["dev_expl_mean"] / full["dev_expl_mean"]
S_["one_se_bar"] = bar
grid = S_[(S_["quantile"] != "all") & (S_["n_features"] > 0)].copy()
ok = grid[grid["dev_expl_mean"] >= bar]
if ok.empty:
    tuned_q, tuned_thr = "all", 0.0
    log(f"  WARNING: no candidate threshold within 1 SE of the full model (bar {bar:.4f}): tuned set = all features")
else:
    best = ok.sort_values("threshold").iloc[-1]   # highest threshold = fewest features
    tuned_q, tuned_thr = best["quantile"], float(best["threshold"])
S_["chosen"] = S_["quantile"].astype(str) == str(tuned_q)
S_.to_csv(f"{a.out_dir}/sweep.tsv", sep="\t", index=False)
log(f"tuned background threshold: shadow quantile {tuned_q} = {tuned_thr:.4g} (full model {full['dev_expl_mean']:.4f}, "
    f"1-SE bar {bar:.4f}); old rule (max) = {SH['imp_bg'].max():.4g}")

# ================================== 2. labels with the tuned threshold ==================================
log("=== 2. labels with the tuned background threshold")
O_set = [f for f in FEATS if R.loc[f, "imp_bg"] > tuned_thr]
beats_sel_shadow = R["imp_sel"] > R["thr_sel"]   # selection bar unchanged (max of the selection shadows)
L = R[["imp_bg", "imp_sel", "thr_sel", "p_sel", "p_sel_bh", "p_sel_maxT"]].copy()
L["thr_bg_tuned"], L["tuned_quantile"] = tuned_thr, tuned_q
L["bg_sig_tuned"] = L.index.isin(O_set)
S_sets = {}
for corr, pcol in CORRECTIONS:
    sel = beats_sel_shadow & (R[pcol] < a.alpha)
    L[f"sel_sig_{corr}"] = sel
    L[f"label_{corr}"] = np.select([L["bg_sig_tuned"] & sel, L["bg_sig_tuned"], sel], ["both", "O", "S"], "none")
    S_sets[corr] = [f for f in FEATS if sel[f]]
    log(f"  {corr}: O-set {len(O_set)}, S-set {len(S_sets[corr])} {S_sets[corr]}; labels "
        f"{pd.Series(L[f'label_{corr}']).value_counts().to_dict()}")
L.to_csv(f"{a.out_dir}/tuned_labels.tsv", sep="\t")

# ================================== 3. comparison of the feature sets ==================================
def chained_metrics(bg_feats, sel_feats, seeds, nthread, boot=False):
    """Mean over seeds of the fit and driver metrics of the chained model with these feature sets.
    NOTE (02/12/2026): + part B metrics (residual excess, obs/exp, local deviance) on the predictions averaged over
    seeds; bootstrap SE only with boot=True (not for the control draws)."""
    rows, pc_s, po_s = [], [], []
    for s in seeds:
        # background from the cache (filled in the main thread before the parallel control draws: read only there)
        lograte, pred_syn = bg_cache[(tuple(bg_feats), s)] if (tuple(bg_feats), s) in bg_cache \
            else background_all_seeds(bg_feats, [s])[0]
        pred_con, pred_off = selection(sel_feats, lograte, s, nthread)
        r = dict(dev_expl_bg_on_syn=1 - deviance_poisson(y_syn, pred_syn) / deviance_poisson(y_syn, const_syn),
                 dev_expl_bg_offset_on_contrast=1 - deviance_poisson(y_con, pred_off) / deviance_poisson(y_con, const_con),
                 dev_expl_sel_on_top=1 - deviance_poisson(y_con, pred_con) / deviance_poisson(y_con, pred_off))
        r.update(driver_metrics(np.log(pred_con / pred_off)))
        rows.append(r)
        pc_s.append(pred_con); po_s.append(pred_off)
    out = pd.DataFrame(rows).mean().to_dict()
    pc, po = np.mean(pc_s, axis=0), np.mean(po_s, axis=0)
    if boot:   # NOTE (02/12/2026): main configs only (main thread, never the parallel control draws), for --save_bins
        LAST_PRED["pc"], LAST_PRED["po"] = pc, po
    out.update(ranking_metrics(excess_score(y_con, pc), "resid_"))
    out.update(group_metrics(pc, po, boot, np.random.default_rng(a.random_seed + 7)))
    return out


comp_rows, null_rows = [], []
LAST_PRED, BIN_COLS = {}, {}   # NOTE (02/12/2026): seed-mean predictions of the main configs (--save_bins)
def add(config, corr, bg_feats, sel_feats, seeds, **extra):
    log(f"  fitting {config} [{corr}]: bg {len(bg_feats)} / sel {len(sel_feats)} features, seeds {seeds}")
    t_cfg = time.time()
    m = chained_metrics(bg_feats, sel_feats, seeds, a.n_jobs, boot=True)   # NOTE (02/12/2026): SE for the configs
    log(f"    {config} [{corr}] done in {time.time() - t_cfg:.0f}s")
    if a.save_bins and config != "S_isolated_control_seeds":
        tag = config if corr == "-" else f"{config}_{corr}"
        BIN_COLS[f"pred_{tag}"] = LAST_PRED["pc"]
        BIN_COLS[f"offset_{tag}"] = LAST_PRED["po"]
    comp_rows.append(dict(config=config, correction=corr, n_bg_features=len(bg_feats), n_sel_features=len(sel_feats),
                          seeds=" ".join(map(str, seeds)), bg_features=",".join(bg_feats),
                          sel_features=",".join(sel_feats), **m, **extra))
    log(f"  {config} [{corr}] bg {len(bg_feats)} / sel {len(sel_feats)}: dev bg {m['dev_expl_bg_on_syn']:.4f}, offset "
        f"{m['dev_expl_bg_offset_on_contrast']:.4f}, sel on top {m['dev_expl_sel_on_top']:.4f}, AUC any "
        f"{m.get('auc_any', np.nan):.3f}; residual-excess AUC any {m.get('resid_auc_any', np.nan):.3f}, local deviance "
        f"any {m.get('localdev_any', np.nan):.4f}, obs/exp any offset {m.get('oe_offset_any', np.nan):.2f} -> residual "
        f"{m.get('oe_resid_any', np.nan):.2f}")
    return m


log(f"=== 3. comparison of the feature sets (control: {a.n_random} draws per distinct S-set, seeds {control_seeds}, "
    f"{a.workers} workers)")
add("full", "-", FEATS, FEATS, a.seeds)
add("sel_all", "-", O_set, FEATS, a.seeds)   # NOTE (02/12/2026): background O-set, selection all features
add("only_O", "-", O_set, O_set, a.seeds)
done_sets = {}
CORR_CODE = {"uncorrected": 1, "BH": 2, "maxT": 3}
for corr, _ in CORRECTIONS:
    S_set = S_sets[corr]
    if not S_set:
        log(f"  {corr}: empty S-set: O_plus_S = only_O, S_isolated and control skipped")
        continue
    OS = [f for f in FEATS if f in set(O_set) | set(S_set)]
    add("O_plus_S", corr, OS, OS, a.seeds)
    add("S_isolated", corr, O_set, S_set, a.seeds)
    # S_isolated on the control seeds (comparison with the control draws)
    s_iso_ctrl = add("S_isolated_control_seeds", corr, O_set, S_set, control_seeds)
    key = tuple(S_set)
    if key in done_sets:   # same S-set as a previous correction: same draws, same null (not refitted)
        null_c = [dict(r, correction=corr) for r in null_rows if r["correction"] == done_sets[key]]
        null_rows += null_c
        log(f"  {corr}: same S-set as {done_sets[key]}: control draws reused")
    else:
        rng = np.random.default_rng([a.random_seed, CORR_CODE[corr]])
        pool = [f for f in FEATS if f not in S_set]
        k = len(S_set)
        if len(pool) < k:
            sys.exit(f"ERROR: {corr}: pool of non-S features ({len(pool)}) smaller than the S-set ({k})")
        draws = [sorted(rng.choice(pool, size=k, replace=False), key=FEATS.index) for _ in range(a.n_random)]
        nthread = max(1, a.n_jobs // a.workers)
        background_all_seeds(O_set, control_seeds)   # fitted once here, shared by all draws
        # progress of the control draws: one line every ~10% of the draws, with elapsed time and a linear ETA
        n_done, lock, t_ctrl = [0], threading.Lock(), time.time()
        step = max(1, a.n_random // 10)

        def one_draw(dr):
            m = chained_metrics(O_set, list(dr), control_seeds, nthread)
            with lock:
                n_done[0] += 1
                if n_done[0] % step == 0 or n_done[0] == a.n_random:
                    el = time.time() - t_ctrl
                    log(f"    {corr}: control draws {n_done[0]}/{a.n_random} done, {el:.0f}s elapsed, ETA "
                        f"{el / n_done[0] * (a.n_random - n_done[0]):.0f}s")
            return m

        log(f"  {corr}: fitting {a.n_random} control draws of {k} non-S features ({a.workers} workers x {nthread} threads)")
        res = Parallel(n_jobs=a.workers, backend="threading")(delayed(one_draw)(dr) for dr in draws)
        for i, (dr, m) in enumerate(zip(draws, res)):
            null_rows.append(dict(correction=corr, draw=i, sel_features=",".join(dr), **m))
        done_sets[key] = corr
        log(f"  {corr}: {a.n_random} control draws of {k} non-S features fitted")
    N = pd.DataFrame([r for r in null_rows if r["correction"] == corr])
    p_row = dict(config="S_isolated_vs_control_p", correction=corr, n_bg_features=len(O_set), n_sel_features=len(S_set),
                 seeds=" ".join(map(str, control_seeds)))
    for col in [c for c in N.columns if c.startswith(("auc_", "ap_over_base_", "dev_expl_sel_on_top", "localdev_"))
                and not c.endswith("_se") and c in s_iso_ctrl]:
        p_row[col] = (1 + (N[col] >= s_iso_ctrl[col]).sum()) / (1 + len(N))
    comp_rows.append(p_row)
    log(f"  {corr}: S_isolated vs control, empirical p: AUC any {p_row.get('auc_any', np.nan):.3f}, "
        f"selection on top {p_row.get('dev_expl_sel_on_top', np.nan):.3f}")
# ================================== 4. part A: driver detection by excess ==================================
# NOTE (02/12/2026, Gab): background only, no selection model; observed count vs background offset
log("=== 4. A. driver detection by excess over the background (no selection model)")
exc_rows = []
for config, bg_feats in (("bg_O", O_set), ("bg_all", FEATS)):
    offs = [class_offset(lograte) for lograte, _ in background_all_seeds(bg_feats, a.seeds)]
    po = np.mean(offs, axis=0)
    row = dict(config=config, n_bg_features=len(bg_feats), bg_features=",".join(bg_feats),
               dev_expl_bg_offset_on_contrast=1 - deviance_poisson(y_con, po) / deviance_poisson(y_con, const_con))
    row.update(ranking_metrics(excess_score(y_con, po), "excess_"))
    gm = group_metrics(po, po, True, np.random.default_rng(a.random_seed + 7))   # pred_con = offset: residual = offset
    row.update({k_: v for k_, v in gm.items() if k_.startswith(("oe_offset", "n_bins", "n_clusters"))})
    exc_rows.append(row)
    log(f"  {config} ({len(bg_feats)} features): excess AUC any {row.get('excess_auc_any', np.nan):.3f} (OG "
        f"{row.get('excess_auc_OG', np.nan):.3f}, TSG {row.get('excess_auc_TSG', np.nan):.3f}), AP any "
        f"{row.get('excess_ap_over_base_any', np.nan):.2f}x; obs/exp any {row['oe_offset_any']:.2f} "
        f"(se {row.get('oe_offset_any_se', np.nan):.2f}), non-driver {row['oe_offset_nondriver']:.3f}")
pd.DataFrame(exc_rows).to_csv(f"{a.out_dir}/detection_excess.tsv", sep="\t", index=False)
if a.save_bins:   # NOTE (02/12/2026)
    B = pd.DataFrame({"binID": d["binID"], "chr": d["chr"], "idx": d["idx"], "observed": y_con, "sites": s_con,
                      "driver_OG": flags["OG"], "driver_TSG": flags["TSG"]})
    for f_ in sorted(set(sum(S_sets.values(), [])), key=FEATS.index):
        B[f_] = d[f_].to_numpy()
    for k_, v in BIN_COLS.items():
        B[k_] = v
    B.to_csv(f"{a.out_dir}/bins.tsv", sep="\t", index=False)
    log(f"  written bins.tsv ({len(B)} bins, {len(BIN_COLS) // 2} configs)")
pd.DataFrame(comp_rows).to_csv(f"{a.out_dir}/comparison.tsv", sep="\t", index=False)
pd.DataFrame(null_rows).to_csv(f"{a.out_dir}/control_null.tsv", sep="\t", index=False)
log(f"written sweep.tsv, tuned_labels.tsv, comparison.tsv, control_null.tsv, detection_excess.tsv, settings.tsv in "
    f"{a.out_dir}")
