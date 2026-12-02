#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab) - SIMULATION of the "stained background": the synonymous pool used to learn the background is
gradually "stained" with non-synonymous events sampled at random, and the importance of each feature in the background
is followed along the dose p. Question: does the background absorb the selection excess THROUGH the features that
carry it (transfer = S candidates), while excess that no feature predicts stays in the residual (enrichment)?

Simulated genome (all choices fixed here, before any run)
  bins on N_CHROM chromosomes; genes = runs of 1-5 consecutive bins (GENE_FRAC of the bins are genic)
  features
    O1, O2, O3   smooth supply features (autocorrelated along the chromosome), act on ALL classes      truth: O
    O1b          O1 + noise (collinear with O1, NO own effect)                                             truth: O (proxy)
    G            gene-class score in [0, 1] (pLI-like), one value per gene, 0 outside genes               truth: S (and proxy)
    C            non-synonymous-specific supply (context-like): acts on non-synonymous counts only,
                 NOT selection                                                                             truth: nonsyn supply
    N1..N5       smooth noise                                                                              truth: none
  counts
    synonymous     Poisson(sites_syn * base * supply)
    non-synonymous Poisson(sites_con * base * K_CLASS * supply * exp(GAMMA_C * C) * selection)
    supply = exp(B_O1 O1 + B_O2 O2 + B_O3 O3)
    selection = M_TIED in "tied" driver genes (genes with G > 0.9, each a driver with prob Q_TIED)
                M_FREE in "free" driver genes (random genes, independent of every feature, prob Q_FREE), 1 elsewhere
Dial (Gab, 02/12): for p in P_GRID, R_REPS times: sample exactly round(p * total) non-synonymous EVENTS without
  replacement (multivariate hypergeometric over the bins) and add them to the synonymous counts; background model =
  XGBoost Poisson on the stained counts with exposure sites_syn + p * k * sites_con (k = non-syn / syn rate per site,
  estimated on the training folds; the class enters only through the exposure, never as a feature). Out of fold
  (interleaved blocks as the pilot); importance = mean |SHAP| on held-out bins.
Null (as the pilot's parametric bootstrap): a background fitted on ALL synonymous counts generates synonymous and
  non-synonymous counts with NO selection and NO class-specific supply (it cannot know C); the same dial is run on
  N_NULL simulated datasets (one thinning each). Transfer of feature j is measured on the CHANGE from p = 0:
  d_j(p) = imp(p) - imp(0), in the observed and in each null dataset; z_j(p) = (d_obs(p) - mean d_null(p)) /
  sd d_null(p); T_j = mean of z_j over p > 0; empirical p of T_j against the null datasets (each null scored
  against the other nulls).
  NOTE (02/12/2026, first run): on LEVELS the null did not match the observed data even at p = 0 (the generator
  carries its own fitted structure, noise features included, so noise features had "real" effects in the null and
  came out below it, O1 above it): transfer is now the change along the dial, not the level.
Checks of the two mechanisms (truth known, only in the simulation)
  enrichment  obs / exp of the class in FREE driver bins vs p (exp = sites_con * k * background rate): should stay
              ~M_FREE (not absorbed); in TIED driver bins it should fall towards 1 (absorbed through G)
  background  correlation between the learned log-rate and the TRUE log-supply on held-out bins; held-out deviance
              explained on synonymous counts (the clean target)
Outputs (--out_dir): trajectories.tsv, null_trajectories.tsv, transfer.tsv, quality.tsv, settings.tsv, and
  sim_stained_background.png (importance obs vs null band, z, transfer T_j by truth role, background quality, obs/exp)
Usage (workstation, simulation only; pilot-like env with xgboost):
  python sim_stained_background.py --out_dir <dir> [--n_null 10 --r_reps 5 --n_jobs 8]
"""
import argparse, os, sys, time
import numpy as np, pandas as pd
import xgboost as xgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.getcwd())
try:
    from workflow.scripts.helpers.INTERLEAVED_KFOLD_IDXS import INTERLEAVED_KFOLD_IDXS
except ImportError:
    sys.exit("workflow/scripts/helpers/INTERLEAVED_KFOLD_IDXS.py is needed: run from the root of the repository.")

p_ = argparse.ArgumentParser()
p_.add_argument("--out_dir", required=True)
p_.add_argument("--n_chrom", type=int, default=10)
p_.add_argument("--bins_per_chrom", type=int, default=2000)
p_.add_argument("--base", type=float, default=0.01, help="synonymous rate per site (sets the sparsity)")
p_.add_argument("--r_reps", type=int, default=5, help="thinning repeats per p (observed data)")
p_.add_argument("--n_null", type=int, default=10, help="simulated no-selection datasets")
p_.add_argument("--n_trees", type=int, default=300)
p_.add_argument("--n_jobs", type=int, default=8)
p_.add_argument("--seed", type=int, default=1)
a = p_.parse_args()
os.makedirs(a.out_dir, exist_ok=True)
pd.DataFrame([vars(a)]).to_csv(f"{a.out_dir}/settings.tsv", sep="\t", index=False)
t0 = time.time()
def log(msg): print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)

P_GRID = [0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0]
GENE_FRAC, K_CLASS = 0.15, 2.5
B_O1, B_O2, B_O3, GAMMA_C = 0.5, 0.4, 0.3, 0.3
Q_TIED, M_TIED, Q_FREE, M_FREE = 0.3, 4.0, 0.01, 4.0
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")
TRUTH = {"O1": "O", "O2": "O", "O3": "O", "O1b": "O (collinear proxy)", "G": "S (tied drivers)",
         "C": "nonsyn supply (not selection)", **{f"N{i}": "none" for i in range(1, 6)}}
FEATS = list(TRUTH)
rng = np.random.default_rng(a.seed)

# ------------------------------------------------ simulated genome ------------------------------------------------
n = a.n_chrom * a.bins_per_chrom
chrom = np.repeat(np.arange(1, a.n_chrom + 1), a.bins_per_chrom)
idx = np.tile(np.arange(a.bins_per_chrom), a.n_chrom)
binID = np.array([f"{c}_{i}" for c, i in zip(chrom, idx)])


def smooth(k=25):
    x = np.convolve(rng.normal(size=n + k), np.ones(k) / k, mode="same")[:n]
    return (x - x.mean()) / x.std()


D = pd.DataFrame({"binID": binID, "chr": chrom, "idx": idx})
D["O1"], D["O2"], D["O3"] = smooth(), smooth(), smooth()
D["O1b"] = D["O1"] + 0.5 * rng.normal(size=n)
D["C"] = smooth()
for i in range(1, 6):
    D[f"N{i}"] = smooth()
# genes: runs of 1-5 bins until GENE_FRAC of the bins are genic
gene = np.full(n, -1)
gid, pos = 0, 0
while pos < n:
    pos += rng.integers(1, int(2 / GENE_FRAC * 3))          # gap
    length = rng.integers(1, 6)
    if pos + length > n:
        break
    gene[pos:pos + length] = gid
    gid, pos = gid + 1, pos + length
n_genes = gid
G_gene = rng.beta(0.6, 0.6, n_genes)                         # pLI-like: mass near 0 and 1
D["G"] = np.where(gene >= 0, G_gene[np.clip(gene, 0, None)], 0.0)
tied_genes = np.where((G_gene > 0.9) & (rng.random(n_genes) < Q_TIED))[0]
free_genes = np.where(rng.random(n_genes) < Q_FREE)[0]
free_genes = np.setdiff1d(free_genes, tied_genes)
tied = np.isin(gene, tied_genes) & (gene >= 0)
free = np.isin(gene, free_genes) & (gene >= 0)
selection = np.where(tied, M_TIED, np.where(free, M_FREE, 1.0))
log_supply = B_O1 * D["O1"] + B_O2 * D["O2"] + B_O3 * D["O3"]
s_syn = rng.uniform(30, 90, n)
s_con = s_syn * rng.uniform(2.0, 3.0, n)                     # non-syn sites per bin (ratio varies by bin)
mu_syn = s_syn * a.base * np.exp(log_supply)
mu_con = s_con * a.base * K_CLASS * np.exp(log_supply + GAMMA_C * D["C"]) * selection
y_syn = rng.poisson(mu_syn).astype(float)
y_con = rng.poisson(mu_con).astype(float)
X = D[FEATS].to_numpy(float)
log(f"{n} bins, {n_genes} genes; tied driver genes {len(tied_genes)} ({int(tied.sum())} bins), free driver genes "
    f"{len(free_genes)} ({int(free.sum())} bins); totals syn {y_syn.sum():.0f}, non-syn {y_con.sum():.0f}; excess "
    f"events in driver bins {(y_con[tied | free] - mu_con[tied | free] / selection[tied | free]).sum():.0f}")
folds = list(INTERLEAVED_KFOLD_IDXS(binID, 5, 100, 2, MIN_TRAIN_FRACTION=0.05).values())


def deviance_poisson(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def background(y_pool, y_add_frac, ys, yc, seed=1):
    """Out-of-fold stained background. y_pool = syn + added non-syn; exposure = s_syn + p * k * s_con with k from the
    training folds. Returns held-out mean |SHAP| per feature, log-rate per syn-site, predicted syn counts."""
    imp, lograte = np.zeros(len(FEATS)), np.full(n, np.nan)
    for tr, te in folds:
        k = (yc[tr].sum() / s_con[tr].sum()) / (ys[tr].sum() / s_syn[tr].sum())
        expo = s_syn + y_add_frac * k * s_con
        mean_rate = np.log(y_pool[tr].sum() / expo[tr].sum())
        params = dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs, seed=seed)
        booster = xgb.train(params, xgb.DMatrix(X[tr], label=y_pool[tr], base_margin=np.log(expo[tr]) + mean_rate),
                            num_boost_round=a.n_trees)
        dte = xgb.DMatrix(X[te], base_margin=np.full(len(te), mean_rate))
        lograte[te] = booster.predict(dte, output_margin=True)
        imp += np.abs(booster.predict(dte, pred_contribs=True)[:, :len(FEATS)]).sum(axis=0)
    return imp / n, lograte


def dial(ys, yc, reps, rng_dial):
    """Importance and quality along P_GRID for one dataset (syn ys, non-syn yc)."""
    rows, qrows = [], []
    total = int(yc.sum())
    for p in P_GRID:
        for r in range(reps if 0 < p < 1 else 1):            # p = 0 and p = 1: no sampling randomness
            m = int(round(p * total))
            y_add = rng_dial.multivariate_hypergeometric(yc.astype(np.int64), m).astype(float) if 0 < m < total \
                else (yc.copy() if m == total else np.zeros(n))
            imp, lograte = background(ys + y_add, p, ys, yc)
            rows += [dict(p=p, rep=r, feature=f, imp=imp[j]) for j, f in enumerate(FEATS)]
            k_all = (yc.sum() / s_con.sum()) / (ys.sum() / s_syn.sum())
            exp_con = s_con * k_all * np.exp(lograte)        # expected class counts from the stained background
            pred_syn = s_syn * np.exp(lograte)
            const_syn = s_syn * ys.sum() / s_syn.sum()
            qrows.append(dict(p=p, rep=r,
                              dev_expl_syn=1 - deviance_poisson(ys, pred_syn) / deviance_poisson(ys, const_syn),
                              corr_true_supply=np.corrcoef(lograte, log_supply)[0, 1],
                              oe_tied=yc[tied].sum() / exp_con[tied].sum(), oe_free=yc[free].sum() / exp_con[free].sum(),
                              oe_nondriver=yc[~(tied | free)].sum() / exp_con[~(tied | free)].sum()))
    return pd.DataFrame(rows), pd.DataFrame(qrows)


# ------------------------------------------------ observed dial ------------------------------------------------
log(f"=== observed dial: p {P_GRID}, {a.r_reps} thinning repeats per p")
TR, Q = dial(y_syn, y_con, a.r_reps, np.random.default_rng([a.seed, 1]))
TR.to_csv(f"{a.out_dir}/trajectories.tsv", sep="\t", index=False)
Q.to_csv(f"{a.out_dir}/quality.tsv", sep="\t", index=False)
for p in P_GRID:
    qq = Q[Q["p"] == p].mean(numeric_only=True)
    log(f"  p {p}: syn deviance {qq['dev_expl_syn']:.3f}, corr with true supply {qq['corr_true_supply']:.3f}, obs/exp "
        f"tied {qq['oe_tied']:.2f}, free {qq['oe_free']:.2f}, non-driver {qq['oe_nondriver']:.3f}")

# ------------------------------------------------ null dial ------------------------------------------------
log(f"=== null dial: {a.n_null} simulated datasets without selection and without class-specific supply")
syn_mean = np.log(y_syn.sum() / s_syn.sum())
gen = xgb.train(dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs, seed=1),
                xgb.DMatrix(X, label=y_syn, base_margin=np.log(s_syn) + syn_mean), num_boost_round=a.n_trees)
gen_rate = np.exp(gen.predict(xgb.DMatrix(X, base_margin=np.full(n, syn_mean)), output_margin=True))
mu_syn0 = s_syn * gen_rate
mu_con0 = s_con * gen_rate * y_con.sum() / (s_con * gen_rate).sum()
NT = []
rng_null = np.random.default_rng([a.seed, 2])
for r in range(a.n_null):
    ys0, yc0 = rng_null.poisson(mu_syn0).astype(float), rng_null.poisson(mu_con0).astype(float)
    T0, _ = dial(ys0, yc0, 1, rng_null)
    T0["null"] = r
    NT.append(T0)
    log(f"  null {r + 1}/{a.n_null} done")
NT = pd.concat(NT)
NT.to_csv(f"{a.out_dir}/null_trajectories.tsv", sep="\t", index=False)

# ------------------------------------------------ transfer statistic ------------------------------------------------
obs_lvl = TR.groupby(["feature", "p"])["imp"].mean().unstack()
obs = obs_lvl.sub(obs_lvl[0.0], axis=0)                      # change from p = 0 (see header)
nul_lvl = NT.groupby(["null", "feature", "p"])["imp"].mean()
nul = nul_lvl - nul_lvl.xs(0.0, level="p").reindex(nul_lvl.index.droplevel("p")).to_numpy()
null_mean = nul.groupby(["feature", "p"]).mean().unstack()
null_sd = nul.groupby(["feature", "p"]).std(ddof=1).unstack()
pp = [p for p in P_GRID if p > 0]
Z = (obs - null_mean) / null_sd
T_obs = Z[pp].mean(axis=1)
T_null = []
for r in range(a.n_null):   # each null scored against the other nulls (leave-one-out mean / sd)
    others = nul.drop(r, level="null")
    m_o = others.groupby(["feature", "p"]).mean().unstack(); s_o = others.groupby(["feature", "p"]).std(ddof=1).unstack()
    T_null.append(((nul.xs(r, level="null").unstack() - m_o) / s_o)[pp].mean(axis=1))
T_null = pd.concat(T_null, axis=1)
transfer = pd.DataFrame({"feature": FEATS, "truth": [TRUTH[f] for f in FEATS],
                         "T": [T_obs[f] for f in FEATS],
                         "p_emp": [(1 + (T_null.loc[f] >= T_obs[f]).sum()) / (1 + a.n_null) for f in FEATS],
                         "imp_p0": [obs_lvl.loc[f, 0.0] for f in FEATS], "imp_p1": [obs_lvl.loc[f, 1.0] for f in FEATS]})
transfer.to_csv(f"{a.out_dir}/transfer.tsv", sep="\t", index=False)
log("transfer T_j (mean z over p > 0; empirical p vs null datasets):\n" + transfer.round(3).to_string(index=False))

# ------------------------------------------------ figure ------------------------------------------------
ROLE_COL = {"O": "tab:blue", "O (collinear proxy)": "#7fb8e0", "S (tied drivers)": "tab:red",
            "nonsyn supply (not selection)": "tab:orange", "none": "0.6"}
fig = plt.figure(figsize=(18, 11))
gs = fig.add_gridspec(3, 6, hspace=0.6, wspace=0.6)
for j, f in enumerate(FEATS):
    ax = fig.add_subplot(gs[j // 6, j % 6]) if j < 12 else None
    tf = TR[TR["feature"] == f].copy()
    tf["imp"] = tf["imp"] - obs_lvl.loc[f, 0.0]               # change from p = 0
    sub = tf.groupby("p")["imp"]
    nb = nul.xs(f, level="feature").groupby("p")
    ax.fill_between(P_GRID, nb.quantile(0.05).reindex(P_GRID), nb.quantile(0.95).reindex(P_GRID), color="0.85",
                    label="null 5-95%")
    ax.plot(P_GRID, nb.mean().reindex(P_GRID), color="0.5", lw=1)
    ax.errorbar(P_GRID, sub.mean().reindex(P_GRID), yerr=sub.std(ddof=1).reindex(P_GRID).fillna(0),
                color=ROLE_COL[TRUTH[f]], marker="o", ms=3, lw=1.3, capsize=2, label="observed (+- sd thinning)")
    ax.set_title(f"{f}: {TRUTH[f]}\nT = {T_obs[f]:.1f}, p = {transfer.set_index('feature').loc[f, 'p_emp']:.2f}",
                 fontsize=8)
    ax.set_xlabel("p (share of non-syn events added)", fontsize=7.5)
    ax.set_ylabel("change in background importance\nfrom p = 0", fontsize=7.5)
    ax.axhline(0, color="black", lw=0.5)
    ax.tick_params(labelsize=7)
    if j == 0:
        ax.legend(fontsize=6.5, frameon=False)
ax = fig.add_subplot(gs[2, 0:2])
qm = Q.groupby("p").mean(numeric_only=True)
ax.plot(qm.index, qm["corr_true_supply"], marker="o", label="corr(learned log-rate, true log-supply)")
ax.plot(qm.index, qm["dev_expl_syn"], marker="s", label="held-out deviance explained, synonymous")
ax.set_xlabel("p"); ax.set_title("background quality along the dial", fontsize=9); ax.legend(fontsize=7, frameon=False)
ax = fig.add_subplot(gs[2, 2:4])
for col, lab, c in (("oe_tied", f"tied driver bins (true x{M_TIED:g}, via G)", "tab:red"),
                    ("oe_free", f"free driver bins (true x{M_FREE:g}, no feature)", "tab:purple"),
                    ("oe_nondriver", "non-driver bins", "0.5")):
    ax.plot(qm.index, qm[col], marker="o", color=c, label=lab)
ax.axhline(1, color="black", lw=0.8)
ax.set_xlabel("p"); ax.set_ylabel("observed / expected (stained background)")
ax.set_title("enrichment check: is free excess kept, tied excess absorbed?", fontsize=9)
ax.legend(fontsize=7, frameon=False)
ax = fig.add_subplot(gs[2, 4:6])
tt = transfer.sort_values("T")
ax.barh(tt["feature"], tt["T"], color=[ROLE_COL[r] for r in tt["truth"]])
ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("transfer T (mean z over p > 0)"); ax.set_title("transfer by true role", fontsize=9)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in ROLE_COL.values()], labels=list(ROLE_COL),
          fontsize=6.5, frameon=False, loc="lower right")
fig.suptitle(f"Stained background simulation: {n} bins, base rate {a.base}, {a.r_reps} thinnings per p, {a.n_null} "
             f"null datasets; tied drivers x{M_TIED:g} in high-G genes, free drivers x{M_FREE:g} in random genes, "
             f"C = non-syn-specific supply (x exp({GAMMA_C} C))", fontsize=10)
fig.savefig(f"{a.out_dir}/sim_stained_background.png", dpi=110, bbox_inches="tight")
log(f"written trajectories.tsv, null_trajectories.tsv, transfer.tsv, quality.tsv, sim_stained_background.png in "
    f"{a.out_dir}")
