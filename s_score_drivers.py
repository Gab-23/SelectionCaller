#!/usr/bin/env python
"""
BURNER (07/12/2026, Gab) - S score: do the S features, COMBINED, flag driver bins better than one S feature alone?
Motivation: haplo-top bins in BRCA truncating had a large driver OR but low specificity (175 non-driver bins pushed more
than any driver). Channel 2 of the two-channel reading: the S layer explains part of the excess over the background.

Choices (Gab, 07/12/2026)
  S features   real features (shadows excluded) with p_sel_bh < --fdr (default 0.2) in the finished n2000 run of the
               chained identity test, WITHOUT the shadow bar. One set per class (missense, truncating).
Choices made here (Claude, to be checked by Gab)
  background   E_O per bin = context-weighted sites of the class x exp(out-of-fold background log-rate) of the SAME n2000
               run (selection_multiplier.tsv, column background_lograte, mean over seeds): nothing is refitted.
  S layer      negative-binomial GLM (statsmodels NegativeBinomial, NB2, dispersion estimated), counts of the class ~
               intercept + S features, offset log E_O. Features as rank-normal scores within the model bins (robust to
               the heavy tails of the PPI / partner counts; same transform as the simulation study), NA -> 0 after the
               pilot's own NA rules. Linear, no interactions: few features, readable coefficients.
  out of fold  leave one chromosome out (LOCO): the score of a bin comes from a GLM that never saw its chromosome.
  score        log(E_OS / E_O) of the held-out bin = sum_j beta_j z_j (the intercept is a class constant and does not
               change the ranking). Also each S feature ALONE (same GLM with one feature): "haplo alone" etc.
  combined     per bin, sum of the missense and truncating S scores (product of the two multipliers) and their max;
               computed on the bins present in both classes.
  references   full selection model of the n2000 run (XGBoost on all features, log_selection_multiplier) per class and
               summed; the background log-rate (should be ~ random for drivers).
  drivers      driver_OG / driver_TSG columns of selection_multiplier.tsv (bin overlaps a cohort IntOGen OG / TSG, as
               --driver_check). Never used to fit anything.
  metrics      per score and driver group (any / OG / TSG), on the common bins of the two classes: AUC, AP / base rate,
               p by circular shift of the driver labels along the genome-ordered bins (as the pilot's driver_check);
               in the top 10% and top 5% of bins by score: n driver bins, precision, odds ratio and Fisher p vs the rest.
Inputs  --dataset        20 kb feature matrix (as the n2000 run)
        --exposure_file  bin_weighted_sites.tsv (context_weighted_sites.py), as the n2000 run
        --chained_dir    n2000 run folder with <contrast>/chained_identity.tsv and <contrast>/selection_multiplier.tsv
Outputs (--out_dir)
        s_score_metrics.tsv   score x group: AUC, AP/base, p_shift, top 10% / 5% counts, precision, OR, Fisher p
        s_score_coefs.tsv     NB GLM fitted on ALL model bins, per contrast and model (joint / alone): coef, se, p, alpha
        s_score_bins.tsv.gz   per bin: observed counts, E_O and E_OS per class (for the two-channel split), scores,
                              driver flags
Usage (cluster, pilot env, repository root)
  python s_score_drivers.py --cohort BRCA --dataset data/feature_matrix/<20 kb BRCA dataset> \
      --exposure_file analyses/v4/BRCA/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv \
      --chained_dir analyses/v4/BRCA/20000bp/chained_identity_wsites_n2000 \
      --out_dir analyses/v4/BRCA/20000bp/s_score_drivers
NOTE (07/12/2026, Gab: "do E_O using only O predictors vs E_OS"): --bg_labels <dir> replaces the n2000 background (fitted
  on synonymous counts with ALL features) by a background refitted here on the O-set only:
    O-set     features with bg_sig_tuned = True in <dir>/<contrast>/tuned_labels.tsv (tune_bg_threshold_identity.py,
              02/12: background shadow threshold tuned by the 1-SE rule on held-out synonymous deviance; Gab 07/12: tuned
              set, not the max-of-shadows labels)
    S layer   the S features (BH < --fdr) MINUS those in the O-set (Gab 07/12: a feature in both sets stays in the
              background only)
    refit     XGBoost Poisson on synonymous counts, offset log(wsites_syn) + fold mean, the same bins (those of the n2000
              run), folds (INTERLEAVED_KFOLD_IDXS, --block_bins, buffer rule), XGBoost settings and seeds as the pilot;
              out-of-fold log-rate per site averaged over seeds (as background_lograte of the pilot). No shadow columns
              (the pilot's background also had the shadows as columns, so an all-features refit is close to, not
              identical with, the n2000 background: logged as a check, see --bg_check_all).
  Everything downstream (E_O, S layer, scores, outputs) is unchanged; background_lograte_<class> in s_score_bins.tsv.gz
  is then the O-only background.
"""
import argparse, os, sys, time, warnings
import numpy as np, pandas as pd
from scipy.stats import norm, fisher_exact
from sklearn.metrics import roc_auc_score, average_precision_score
import statsmodels.api as sm

p_ = argparse.ArgumentParser()
p_.add_argument("--cohort", required=True)
p_.add_argument("--dataset", required=True)
p_.add_argument("--exposure_file", required=True)
p_.add_argument("--chained_dir", required=True)
p_.add_argument("--out_dir", required=True)
p_.add_argument("--fdr", type=float, default=0.2, help="S features: p_sel_bh < fdr (Gab, 07/12/2026: 0.2)")
p_.add_argument("--contrasts", nargs="+", default=["mut_mis", "mut_trunc"])
p_.add_argument("--n_label_shifts", type=int, default=1000)
p_.add_argument("--seed", type=int, default=1)
p_.add_argument("--bg_labels", default=None,
                help="NOTE (07/12/2026): bg_threshold_tuning folder; refit the background on its tuned O-set (see header)")
p_.add_argument("--bg_check_all", action="store_true",
                help="NOTE (07/12/2026): also refit with all features and log the agreement with the n2000 background")
p_.add_argument("--block_bins", type=int, default=100, help="as the n2000 runs")
p_.add_argument("--n_splits", type=int, default=5)
p_.add_argument("--max_buffer_bins", type=int, default=2)
p_.add_argument("--n_trees", type=int, default=300)
p_.add_argument("--bg_seeds", type=int, nargs="+", default=[1, 2, 3])
p_.add_argument("--n_jobs", type=int, default=2)
a = p_.parse_args()
os.makedirs(a.out_dir, exist_ok=True)
t0 = time.time()
def log(msg): print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)

COUNT_COL = {"mut_mis": "mut_n_mis", "mut_trunc": "mut_n_trunc"}
SITES_COL = {"mut_mis": "wsites_mis", "mut_trunc": "wsites_trunc"}
SHORT = {"mut_mis": "mis", "mut_trunc": "trunc"}
TOP_FRACS = [0.10, 0.05]

# ------------------------------- data, with the same NA rules as pilot_interaction_identity.py -------------------------
D = pd.read_csv(a.dataset, sep="\t", dtype={"binID": str})
W = pd.read_csv(a.exposure_file, sep="\t", dtype={"binID": str})
# NOTE (07/12/2026): wsites_syn added (exposure of the O-only background refit, --bg_labels)
missing = [c for c in ["binID", "wsites_syn"] + list(SITES_COL.values()) if c not in W.columns]
if missing:
    sys.exit(f"ERROR: {a.exposure_file} lacks {missing} (expected bin_weighted_sites.tsv of context_weighted_sites.py)")
D = D.merge(W[["binID", "wsites_syn"] + list(SITES_COL.values())], on="binID", how="left")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
# --gene_na_to_zero (used by the n2000 runs): same column list as the pilot
gene_level = [c for c in D.columns
              if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                       "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in gene_level:
    D[c] = D[c].fillna(0)
for c in [c for c in D.columns if c.startswith("dist")]:
    D[c] = D[c].fillna(2e6)
# Hi-C eigenvectors oriented by GC per chromosome, as the pilot
eig = [c for c in D.columns if c.startswith("eigen_")]
if eig and "GC_content" in D.columns:
    for ch, rows in D.groupby("chr").groups.items():
        for c in eig:
            r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0:
                D.loc[rows, c] = -D.loc[rows, c]
D = D.set_index("binID")
log(f"{a.cohort}: dataset {len(D)} bins; gene-level NA -> 0 in {len(gene_level)} columns, distances NA -> 2e6")


def rank_normal(x):
    """Rank-normal score within the model bins; NA -> 0 (the middle of the distribution)."""
    s = pd.Series(x)
    r = s.rank(pct=True, method="average")
    z = norm.ppf(np.clip(r * len(s) / (len(s) + 1), 1e-6, 1 - 1e-6))
    return pd.Series(z, index=s.index).fillna(0.0).to_numpy()


def fit_nb(y, Z, log_offset):
    """NB2 GLM, intercept + columns of Z, offset. Fails loudly if the optimiser does not converge."""
    X = sm.add_constant(Z, has_constant="add")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = sm.NegativeBinomial(y, X, loglike_method="nb2", offset=log_offset)
        res = model.fit(method="bfgs", maxiter=2000, disp=0)
    if not res.mle_retvals.get("converged", False):
        sys.exit("ERROR: negative-binomial fit did not converge (check the S features for constant / degenerate columns)")
    return res   # params: const, features..., alpha


def loco_score(y, Z, log_offset, chroms):
    """Held-out (leave one chromosome out) fit of the GLM without the bin's chromosome. Returns the score Z beta
    (ranking; the intercept is a constant) and the full log multiplier intercept + Z beta (for E_OS = E_O_raw x
    exp(it), so that E_OS keeps the class total)."""
    score, full = np.full(len(y), np.nan), np.full(len(y), np.nan)
    for c in np.unique(chroms):
        te = chroms == c
        res = fit_nb(y[~te], Z[~te], log_offset[~te])
        beta = res.params[1:1 + Z.shape[1]]
        score[te] = Z[te] @ beta
        full[te] = res.params[0] + Z[te] @ beta
    return score, full


# NOTE (07/12/2026): O-only background refit (--bg_labels), same procedure as pilot_interaction_identity.py
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")


def corr_len(v, max_lag=3000):
    """Lag at which the autocorrelation drops below 0.5 (buffer rule of the pilot)."""
    v = v - v.mean(); var = np.dot(v, v)
    if var == 0: return 1
    for lag in range(1, min(max_lag, len(v) - 1)):
        if np.dot(v[:-lag], v[lag:]) / var < 0.5: return lag
    return max_lag


def refit_background(d, feats, y_con, s_con):
    """Out-of-fold background log-rate per site on synonymous counts with these features, mean over --bg_seeds."""
    import xgboost as xgb
    sys.path.insert(0, os.getcwd())
    try:
        from workflow.scripts.helpers.INTERLEAVED_KFOLD_IDXS import INTERLEAVED_KFOLD_IDXS
    except ImportError:
        sys.exit("ERROR: workflow/scripts/helpers/INTERLEAVED_KFOLD_IDXS.py is needed: run from the repository root")
    chroms = d["chr"].to_numpy()
    rate = y_con / s_con
    buffer = min(int(np.median([corr_len(rate[chroms == c]) for c in np.unique(chroms)])), a.max_buffer_bins)
    folds = list(INTERLEAVED_KFOLD_IDXS(d.index.to_numpy(), a.n_splits, a.block_bins, buffer,
                                        MIN_TRAIN_FRACTION=0.05).values())
    y_syn = d["mut_n_syn"].to_numpy(float); s_syn = d["wsites_syn"].to_numpy(float)
    if np.isnan(y_syn).any() or (s_syn <= 0).any():
        sys.exit("ERROR: NA synonymous counts or non-positive wsites_syn in the model bins")
    X = d[feats].to_numpy(float)
    per_seed = []
    for seed in a.bg_seeds:
        lograte = np.full(len(d), np.nan)
        for tr, te in folds:
            syn_mean = np.log(max(y_syn[tr].sum(), 1e-12) / s_syn[tr].sum())
            params = dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs, seed=seed)
            booster = xgb.train(params, xgb.DMatrix(X[tr], label=y_syn[tr], base_margin=np.log(s_syn[tr]) + syn_mean),
                                num_boost_round=a.n_trees)
            lograte[te] = booster.predict(xgb.DMatrix(X[te], base_margin=np.full(len(te), syn_mean)), output_margin=True)
        if np.isnan(lograte).any():
            sys.exit("ERROR: some bins are in no test fold of the background refit")
        per_seed.append(lograte)
    lograte = np.mean(per_seed, axis=0)
    pred = s_syn * np.exp(lograte)
    const = s_syn * y_syn.sum() / s_syn.sum()
    dev = lambda mu: 2 * np.sum(np.where(y_syn > 0, y_syn * np.log(np.where(y_syn > 0, y_syn, 1) / mu), 0) - (y_syn - mu))
    log(f"  background refit: {len(feats)} features, {len(folds)} folds, buffer {buffer}, seeds {a.bg_seeds}; held-out "
        f"deviance explained on synonymous {1 - dev(pred) / dev(const):.4f}")
    return lograte


# ------------------------------------------------- per class -------------------------------------------------------
bins_tabs, coef_rows, scores = {}, [], {}
for contrast in a.contrasts:
    f_lab = f"{a.chained_dir}/{contrast}/chained_identity.tsv"
    f_mult = f"{a.chained_dir}/{contrast}/selection_multiplier.tsv"
    for f in (f_lab, f_mult):
        if not os.path.exists(f):
            sys.exit(f"ERROR: {f} not found (n2000 run with --driver_check expected)")
    R = pd.read_csv(f_lab, sep="\t")
    real = R[~R["shadow"].astype(bool)]
    S_feats = sorted(real.loc[real["p_sel_bh"] < a.fdr, "feature"])
    if not S_feats:
        log(f"{contrast}: no S feature at BH < {a.fdr}: no S score for this class")
        continue
    not_in_data = [f for f in S_feats if f not in D.columns]
    if not_in_data:
        sys.exit(f"ERROR: S features {not_in_data} of {f_lab} are not columns of {a.dataset} (another dataset?)")
    M = pd.read_csv(f_mult, sep="\t", dtype={"binID": str})
    M = M[M["contrast"] == contrast].set_index("binID")
    absent = M.index.difference(D.index)
    if len(absent):
        sys.exit(f"ERROR: {len(absent)} bins of {f_mult} are not in the dataset (e.g. {list(absent[:3])}): another dataset?")
    d = D.loc[M.index]
    y = d[COUNT_COL[contrast]].to_numpy(float)
    sites = d[SITES_COL[contrast]].to_numpy(float)
    if np.isnan(y).any() or (sites <= 0).any() or np.isnan(sites).any():
        sys.exit(f"ERROR: {contrast}: NA counts or non-positive sites in the bins of the n2000 run (other exposure file?)")
    bg_lograte = M["background_lograte"].to_numpy(float)
    chroms = d["chr"].to_numpy()
    if a.bg_labels:   # NOTE (07/12/2026): O-only background and S layer without the O-set features
        order_ok = (pd.Series(chroms).map(lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])).diff().fillna(0) >= 0).all()
        if not order_ok:
            sys.exit(f"ERROR: bins of {f_mult} are not in genome order: folds would differ from the pilot's")
        f_tl = f"{a.bg_labels}/{contrast}/tuned_labels.tsv"
        if not os.path.exists(f_tl):
            sys.exit(f"ERROR: {f_tl} not found (tune_bg_threshold_identity.py output expected)")
        TL = pd.read_csv(f_tl, sep="\t", index_col=0)
        O_set = sorted(TL.index[TL["bg_sig_tuned"].astype(bool)])
        missing_O = [f for f in O_set if f not in D.columns]
        if missing_O:
            sys.exit(f"ERROR: O-set features {missing_O} of {f_tl} are not dataset columns")
        moved = [f for f in S_feats if f in O_set]
        S_feats = [f for f in S_feats if f not in O_set]
        log(f"{contrast}: O-set (tuned) {len(O_set)} features {O_set}; S features also in the O-set, kept in the "
            f"background only: {moved}")
        if not S_feats:
            log(f"{contrast}: no S feature left after removing the O-set: class skipped")
            continue
        if a.bg_check_all:
            all_feats = [c for c in TL.index if c in D.columns]
            lr_all = refit_background(d, all_feats, y, sites)
            log(f"  check: all-features refit vs n2000 background log-rate: Pearson r {np.corrcoef(lr_all, bg_lograte)[0, 1]:.4f}, "
                f"median |diff| {np.median(np.abs(lr_all - bg_lograte)):.4f}")
        bg_lograte = refit_background(d, O_set, y, sites)
        M["background_lograte"] = bg_lograte
    log_EO = np.log(sites) + bg_lograte
    n_na = {f: int(d[f].isna().sum()) for f in S_feats if d[f].isna().any()}
    Z = np.column_stack([rank_normal(d[f].to_numpy(float)) for f in S_feats])
    log(f"{contrast}: {len(d)} bins, {int(y.sum())} events; S features (BH < {a.fdr}, no shadow bar): {S_feats}"
        + (f"; NA -> 0 after rank-normal: {n_na}" if n_na else ""))

    # NB GLMs on all bins: readable coefficients (joint model and each feature alone)
    for model_name, cols in [("joint", list(range(len(S_feats))))] + [(f"alone:{f}", [j]) for j, f in enumerate(S_feats)]:
        res = fit_nb(y, Z[:, cols], log_EO)
        for i, j in enumerate(cols):
            coef_rows.append(dict(contrast=contrast, model=model_name, feature=S_feats[j], coef=res.params[1 + i],
                                  se=res.bse[1 + i], p=res.pvalues[1 + i], alpha_nb=res.params[-1], n_bins=len(y)))

    # held-out scores
    tab = pd.DataFrame(index=d.index)
    tab["chr"] = chroms
    tab["idx"] = d["idx"].to_numpy()
    tab[f"obs_{SHORT[contrast]}"] = y
    s_joint, full_joint = loco_score(y, Z, log_EO, chroms)
    scale = np.log(y.sum() / np.exp(log_EO).sum())   # class constant, so that sum E_O = sum observed
    tab[f"E_O_{SHORT[contrast]}"] = np.exp(log_EO + scale)
    # E_OS with the held-out S model's own intercept: sum E_OS ~ observed total (logged below; held-out, so not exact)
    tab[f"E_OS_{SHORT[contrast]}"] = np.exp(log_EO + full_joint)
    tab[f"S_score_{SHORT[contrast]}"] = s_joint
    log(f"  sum E_O {tab[f'E_O_{SHORT[contrast]}'].sum():.0f}, sum E_OS {tab[f'E_OS_{SHORT[contrast]}'].sum():.0f}, "
        f"observed {y.sum():.0f}")
    for j, f in enumerate(S_feats):
        tab[f"alone:{f}_{SHORT[contrast]}"] = loco_score(y, Z[:, [j]], log_EO, chroms)[0]
    tab[f"full_selection_{SHORT[contrast]}"] = M["log_selection_multiplier"].to_numpy(float)
    tab[f"background_lograte_{SHORT[contrast]}"] = M["background_lograte"].to_numpy(float)
    tab["driver_OG"] = M["driver_OG"].astype(bool).to_numpy()
    tab["driver_TSG"] = M["driver_TSG"].astype(bool).to_numpy()
    bins_tabs[contrast] = tab

if not bins_tabs:
    sys.exit("ERROR: no class has S features: nothing to score")

# ------------------------------------------ common bins and combined scores ------------------------------------------
B = None
for contrast, tab in bins_tabs.items():
    if B is None:
        B = tab
    else:
        n_before = (len(B), len(tab))
        flags_old = B[["driver_OG", "driver_TSG"]]
        B = B.join(tab.drop(columns=["chr", "idx", "driver_OG", "driver_TSG"]), how="inner")
        if not (flags_old.loc[B.index] == tab.loc[B.index, ["driver_OG", "driver_TSG"]]).all().all():
            sys.exit("ERROR: driver flags differ between the classes for the same bins (different runs?)")
        log(f"common bins of the classes: {len(B)} (bins in one class only, dropped from the evaluation: "
            f"{n_before[0] - len(B)} + {n_before[1] - len(B)})")
chrom_order = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
B = B.assign(_c=B["chr"].map(chrom_order)).sort_values(["_c", "idx"]).drop(columns="_c")   # genome order for the shifts
if len(bins_tabs) == 2:
    B["S_score_sum"] = B["S_score_mis"] + B["S_score_trunc"]
    B["S_score_max"] = np.maximum(B["S_score_mis"], B["S_score_trunc"])
    B["full_selection_sum"] = B["full_selection_mis"] + B["full_selection_trunc"]
B["driver_any"] = B["driver_OG"] | B["driver_TSG"]
score_cols = [c for c in B.columns if c.startswith(("S_score", "alone:", "full_selection", "background_lograte"))]

# ---------------------------------------------------- metrics -------------------------------------------------------
rng = np.random.default_rng(a.seed)
n = len(B)
shifts = rng.integers(max(1, n // 20), n - max(1, n // 20), a.n_label_shifts)
metric_rows = []
for score_name in score_cols:
    score = B[score_name].to_numpy(float)
    order = np.argsort(-score, kind="stable")
    for group in ["any", "OG", "TSG"]:
        y = B[f"driver_{group}"].to_numpy(int)
        if y.sum() < 10:
            continue
        auc = roc_auc_score(y, score)
        null = np.array([roc_auc_score(np.roll(y, k), score) for k in shifts])
        row = dict(cohort=a.cohort, score=score_name, group=group, n_bins=n, n_driver_bins=int(y.sum()), auc=auc,
                   ap_over_base=average_precision_score(y, score) / y.mean(),
                   p_shift=(1 + np.sum(np.abs(null - 0.5) >= abs(auc - 0.5))) / (1 + a.n_label_shifts))
        for q in TOP_FRACS:
            top = np.zeros(n, bool)
            top[order[:int(round(q * n))]] = True
            a_, b_ = int((top & (y == 1)).sum()), int((top & (y == 0)).sum())
            c_, d_ = int((~top & (y == 1)).sum()), int((~top & (y == 0)).sum())
            odds, pf = fisher_exact([[a_, b_], [c_, d_]])
            tag = f"top{int(q * 100)}"
            row.update({f"{tag}_n_driver": a_, f"{tag}_precision": a_ / max(a_ + b_, 1), f"{tag}_OR": odds,
                        f"{tag}_fisher_p": pf})
        metric_rows.append(row)
    log(f"metrics done: {score_name}")

pd.DataFrame(metric_rows).to_csv(f"{a.out_dir}/s_score_metrics.tsv", sep="\t", index=False)
pd.DataFrame(coef_rows).to_csv(f"{a.out_dir}/s_score_coefs.tsv", sep="\t", index=False)
B.reset_index().to_csv(f"{a.out_dir}/s_score_bins.tsv.gz", sep="\t", index=False, float_format="%.6g")
log(f"written {a.out_dir}/s_score_metrics.tsv, s_score_coefs.tsv, s_score_bins.tsv.gz")
