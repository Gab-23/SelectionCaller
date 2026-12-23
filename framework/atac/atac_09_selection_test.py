#!/usr/bin/env python
"""
BURNER (15/12/2026, Gab: "call selection on ATAC with core + modules ... use only occurrence and go with the mutation
way"). Selection test on the two ATAC OCCURRENCE layers (atac_open, atac_close) with the core + modules background.
Layers, predictors and preprocessing as atac_forward_modules.py (final sets from forward/forward_final_sets.tsv).
Background per layer: ridge Poisson GLM on the layer's final set (ridge retuned on held-out deviance, same grid), LEAVE
  ONE CHROMOSOME OUT: the expectation of a bin comes from the model fitted on the other chromosomes. Training rows =
  bins with >= 1 tested 20 kb piece OUTSIDE driver windows; predicted rows = every bin with >= 1 tested piece (driver
  windows included: they are what we want to test). E = tested pieces x exp(eta).
Test ("mutation way", gene_level_drivers_classes.py): O ~ negative binomial with mean E and dispersion theta by the
  method of moments, Var(O) = E + E^2 / theta, on all bins with an expectation, excluding the 1% with the highest Poisson
  z (no gene list used); p_excess = P(X >= O), p_deficit = P(X <= O).
  NOTE: theta is estimated on ALL predicted bins (as the mutation score uses all genes), driver windows included.
Genes: protein-coding (step2_genes.tsv.gz of the CNA short-event run), each inherits the test of the bin of its midpoint
  (as the CNA focal test); BH per layer x direction over genes with an expectation.
Inputs  data/feature_matrix/<100 kb BRCA>, core_group_threshold/groups.tsv, layer_counts.tsv (driver windows),
        atac_layers_signal/{atac_counts.tsv, forward/forward_final_sets.tsv},
        core_group_freq_focal_short_test/seed_1/step2_genes.tsv.gz, resources/DepMap/essential/BRCA_Female_0.5_4
Outputs analyses/v4/BRCA/100000bp/atac_layers_signal/selection/{atac_test_bins.tsv.gz, atac_test_genes.tsv.gz,
        calibration.tsv, log.txt}
Usage (project root, pilot env)  python - [--workers 16] < _from_cluster/atac_selection_test.py
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one thread per pool worker
    os.environ[v] = "1"
import argparse, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy import stats

p = argparse.ArgumentParser()
p.add_argument("--root", default=".")
p.add_argument("--ridges", type=float, nargs="+", default=[1, 10, 100, 1000, 1e4, 1e5, 1e6, 1e7])
p.add_argument("--workers", type=int, default=16)
a = p.parse_args()
R0 = a.root
DATASET = ("data/feature_matrix/hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_"
           "carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
CORE = "analyses/v4/BRCA/100000bp/core_group_threshold"
ATAC = "analyses/v4/BRCA/100000bp/atac_layers_signal"
GENES = "analyses/v4/BRCA/100000bp/core_group_freq_focal_short_test/seed_1/step2_genes.tsv.gz"
ESS = "resources/DepMap/essential/BRCA_Female_0.5_4"
out = f"{R0}/{ATAC}/selection"
os.makedirs(out, exist_ok=True)
t0 = time.time()
log_file = open(f"{out}/log.txt", "w")


def log(msg):
    line = f"[{time.time() - t0:.0f}s] {msg}"
    print(line, flush=True)
    log_file.write(line + "\n"); log_file.flush()


log(f"settings: {vars(a)}")

# ======================================== features: same preprocessing as core_group_test.py ========================
D = pd.read_csv(f"{R0}/{DATASET}", sep="\t")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
chr_rank = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24}
D = D.assign(_r=D["chr"].map(chr_rank)).sort_values(["_r", "idx"]).drop(columns="_r").reset_index(drop=True)
GR = pd.read_csv(f"{R0}/{CORE}/groups.tsv", sep="\t")
FEATS = list(GR["feature"])
missing = sorted(set(FEATS) - set(D.columns))
if missing:
    sys.exit(f"ERROR: features of {CORE}/groups.tsv missing from the dataset: {missing}")
gene_level = [c for c in FEATS
              if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                       "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in gene_level:
    D[c] = D[c].fillna(0)
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = D[c].fillna(2e6)
eig = [c for c in FEATS if c.startswith("eigen_")]
for ch, rows in D.groupby("chr").groups.items():      # Hi-C eigenvectors oriented by GC per chromosome
    for c in eig:
        r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
        if pd.notna(r) and r < 0:
            D.loc[rows, c] = -D.loc[rows, c]
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = np.log10(1 + D[c])

LC = pd.read_csv(f"{R0}/{CORE}/layer_counts.tsv", sep="\t", dtype={"binID": str})
AC = pd.read_csv(f"{R0}/{ATAC}/atac_counts.tsv", sep="\t", dtype={"binID": str})
D = D.merge(LC[["binID", "driver_window"]], on="binID", how="left")
D = D.merge(AC[["binID", "n_tested", "atac_open", "atac_close"]], on="binID", how="left")
if D["driver_window"].isna().any():
    sys.exit(f"ERROR: {int(D['driver_window'].isna().sum())} bins without driver_window in {CORE}/layer_counts.tsv")
drv = D["driver_window"].astype(bool).to_numpy()
tested = (D["n_tested"].fillna(0) > 0).to_numpy()
TRAIN = tested & ~drv
log(f"bins: {len(D)}; with >= 1 tested 20 kb piece {int(tested.sum())} (predicted); of which outside driver windows "
    f"{int(TRAIN.sum())} (training)")
FS = pd.read_csv(f"{R0}/{ATAC}/forward/forward_final_sets.tsv", sep="\t")
LAYERS = ["atac_open", "atac_close"]
SETS = {l: FS.loc[FS["layer"] == l, "predictor"].tolist() for l in LAYERS}
for l in LAYERS:
    if not SETS[l]:
        sys.exit(f"ERROR: no final set for {l} in forward_final_sets.tsv")
    log(f"  {l}: {len(SETS[l])} predictors {SETS[l]}")
CHR = D["chr"].to_numpy()
CHROMS = list(dict.fromkeys(CHR))


# ======================================== ridge Poisson GLM (as core_group_test.py) ================================
def fit_poisson(Z, y, offset, ridge, max_iter=100, tol=1e-8):
    pen = np.full(Z.shape[1], ridge); pen[0] = 0
    b = np.zeros(Z.shape[1]); b[0] = np.log(max(y.sum(), 1e-12) / np.exp(offset).sum())
    eta = offset + Z @ b
    obj = np.sum(y * eta - np.exp(eta)) - 0.5 * np.sum(pen * b ** 2)
    for _ in range(max_iter):
        mu = np.exp(eta)
        step = np.linalg.solve((Z * mu[:, None]).T @ Z + np.diag(pen), Z.T @ (y - mu) - pen * b)
        t = 1.0
        while True:
            b_new = b + t * step
            eta_new = offset + Z @ b_new
            obj_new = np.sum(y * eta_new - np.exp(eta_new)) - 0.5 * np.sum(pen * b_new ** 2)
            if obj_new >= obj - 1e-10 or t < 1e-6:
                break
            t /= 2
        done = abs(obj_new - obj) < tol * (abs(obj) + 1)
        b, eta, obj = b_new, eta_new, obj_new
        if done:
            break
    return b


def deviance(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def loco_expected(job):
    """Leave one chromosome out: fit on training bins of the other chromosomes, predict every tested bin of the left-out
    one. Returns E for all bins (NaN where not predicted) and the held-out deviance on the left-out TRAINING bins."""
    layer, ridge = job
    X = D[SETS[layer]].to_numpy(float)
    y = D[layer].fillna(0).to_numpy(float)
    off = np.log(np.where(tested, D["n_tested"].fillna(0).to_numpy(float), 1.0))
    E = np.full(len(D), np.nan)
    dev = 0.0
    for ch in CHROMS:
        tr = TRAIN & (CHR != ch)
        pr = tested & (CHR == ch)
        if not pr.any():
            continue
        m, s = np.nanmean(X[tr], 0), np.nanstd(X[tr], 0); s[s == 0] = 1
        Ztr = np.hstack([np.ones((tr.sum(), 1)), np.nan_to_num((X[tr] - m) / s)])
        Zpr = np.hstack([np.ones((pr.sum(), 1)), np.nan_to_num((X[pr] - m) / s)])
        b = fit_poisson(Ztr, y[tr], off[tr], ridge)
        E[pr] = np.exp(off[pr] + Zpr @ b)
        te = TRAIN & (CHR == ch)
        dev += deviance(y[te], E[te])
    return layer, ridge, E, dev


with Pool(a.workers) as pool:
    RES = pool.map(loco_expected, [(l, r) for l in LAYERS for r in a.ridges])


def theta_mom(Ov, Ev):
    """As gene_level_drivers_classes.py: Var(O) = E + E^2/theta; the 1% with the highest Poisson z excluded."""
    z = (Ov - Ev) / np.sqrt(np.clip(Ev, 1e-12, None)); k = z <= np.nanquantile(z, 0.99)
    inv = (np.sum((Ov[k] - Ev[k]) ** 2) - np.sum(Ov[k])) / np.sum(Ev[k] ** 2)
    return np.inf if inv <= 0 else 1 / inv


def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; res = np.empty_like(q); res[o] = np.minimum(q, 1); return res


B = D[["binID", "chr", "idx", "n_tested", "driver_window"]].copy()
cal = []
for l in LAYERS:
    y = D[l].fillna(0).to_numpy(float)
    # deviance of the intercept-only model on the same left-out training bins (for the dev explained in the log)
    rate0 = y[TRAIN].sum() / D.loc[TRAIN, "n_tested"].sum()
    dev0 = deviance(y[TRAIN], rate0 * D.loc[TRAIN, "n_tested"].to_numpy(float))
    cand = [(r, E, dv) for ll, r, E, dv in RES if ll == l]
    ridge, E, dv = min(cand, key=lambda t: t[2])
    log(f"  {l}: held-out dev explained per ridge " + ", ".join(f"{r:g}: {1 - d / dev0:.4f}" for r, _, d in cand)
        + f" -> ridge {ridge:g}")
    ok = tested & np.isfinite(E)
    th = theta_mom(y[ok], E[ok])
    p_exc, p_def = np.full(len(D), np.nan), np.full(len(D), np.nan)
    if np.isinf(th):
        p_exc[ok] = stats.poisson.sf(y[ok] - 1, E[ok]); p_def[ok] = stats.poisson.cdf(y[ok], E[ok])
    else:
        pp = th / (th + E[ok])
        p_exc[ok] = stats.nbinom.sf(y[ok] - 1, th, pp); p_def[ok] = stats.nbinom.cdf(y[ok], th, pp)
    B[f"obs_{l}"] = np.where(tested, y, np.nan)
    B[f"exp_{l}"] = E
    B[f"p_excess_{l}"], B[f"p_deficit_{l}"] = p_exc, p_def
    # calibration check on training bins (no driver windows): p should be ~uniform if the NB fits
    pt = p_exc[TRAIN]
    cal.append({"layer": l, "ridge": ridge, "heldout_dev_explained": 1 - dv / dev0, "theta": th,
                "bins_predicted": int(ok.sum()), "obs_total": y[ok].sum(), "exp_total": E[ok].sum(),
                "obs_total_driver_windows": y[ok & drv].sum(), "exp_total_driver_windows": E[ok & drv].sum(),
                "train_share_p_excess_lt_0.05": float(np.mean(pt < 0.05)),
                "train_share_p_excess_lt_0.01": float(np.mean(pt < 0.01))})
    log(f"  {l}: theta {th:.3g}; observed {y[ok].sum():.0f} vs expected {E[ok].sum():.1f} on predicted bins; driver "
        f"windows {y[ok & drv].sum():.0f} vs {E[ok & drv].sum():.1f}; training bins with p_excess < 0.05: "
        f"{np.mean(pt < 0.05):.3f}, < 0.01: {np.mean(pt < 0.01):.4f}")
CAL = pd.DataFrame(cal)
CAL.to_csv(f"{out}/calibration.tsv", sep="\t", index=False)
B.to_csv(f"{out}/atac_test_bins.tsv.gz", sep="\t", index=False)

# ======================================== genes ======================================================================
G = pd.read_csv(f"{R0}/{GENES}", sep="\t", dtype={"chr": str})[["chr", "start", "end", "ensg", "gene", "cgc_A", "cgc_D",
                                                                "intogen"]]
ess = set(open(f"{R0}/{ESS}").read().split())
G["essential"] = G["gene"].isin(ess)
G["idx"] = (G["start"] + G["end"]) // 2 // 100_000 + 1
n_all = len(G)
G = G.merge(B, on=["chr", "idx"], how="inner")
G = G[G["n_tested"].fillna(0) > 0].reset_index(drop=True)
log(f"genes: {n_all} protein-coding; {len(G)} with a tested midpoint bin (the others: bin not in the dataset or no ATAC)")
for l in LAYERS:
    for d in ("excess", "deficit"):
        G[f"q_{d}_{l}"] = bh(G[f"p_{d}_{l}"].to_numpy())
        called = G[G[f"q_{d}_{l}"] < 0.1]
        log(f"  {l} {d}: genes with q < 0.1: {len(called)} of {len(G)}; in driver windows {int(called['driver_window'].sum())}; "
            f"IntOGen BRCA {int(called['intogen'].sum())}, CGC A {int(called['cgc_A'].sum())}, CGC D "
            f"{int(called['cgc_D'].sum())}, essential {int(called['essential'].sum())}")
keep = ["chr", "start", "end", "idx", "binID", "ensg", "gene", "cgc_A", "cgc_D", "intogen", "essential", "driver_window",
        "n_tested"] + [f"{c}_{l}" for l in LAYERS for c in ("obs", "exp", "p_excess", "q_excess", "p_deficit", "q_deficit")]
G[keep].to_csv(f"{out}/atac_test_genes.tsv.gz", sep="\t", index=False)
log(f"calibration:\n{CAL.to_string(index=False)}")
log(f"written {out}/")
