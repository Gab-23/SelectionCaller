#!/usr/bin/env python
"""
BURNER (15/12/2026, Gab: "add ATAC-seq ... I would like to see if there is some signal at all for now").
Quick check: do the genomic predictors of the core test explain where chromatin OPENS / CLOSES in tumours (occurrence)
and HOW MUCH (magnitude)? Same predictors, groups, representatives, preprocessing and driver windows as the 11/12
threshold run (core_group_test.py --one_per_group --redundancy_rho 0.7 --rep_seed 1, folder core_group_threshold).

ATAC layers (from the 20 kb tumour-vs-normal DARs, CNA-corrected = woCNAs, GC-corrected; event = FDR < --fdr):
  atac_open    per 100 kb bin: number of its 20 kb pieces significantly MORE open in tumours (0..5)
               exposure = number of its 20 kb pieces that were tested; ridge Poisson GLM (as syn / cna layers)
  atac_close   same with pieces significantly LESS open
  mag_open     bins with >= 1 open piece: mean log|logFC| of the open pieces; ridge Gaussian (linear) model
  mag_close    same for closing pieces
Bins within the driver windows of the threshold run are removed (as every layer of that run).
Per layer: ridge tuned on the held-out score (leave one chromosome out); held-out deviance explained (Poisson) or
  held-out R2 (Gaussian, vs the training mean). "Signal at all" null: the whole predictor matrix circularly shifted
  along the genome-ordered bins (--n_shifts shifts in [10%, 90%] of the bins), same ridge; p = (1 + #null >= obs)/(K+1).
Core with ATAC (Gab 15/12: "redefine core with ATAC"): full-data coefficients of the two occurrence layers next to the
  three of the threshold run; core5 = |coef| >= --thr in syn, cna_gain, cna_loss, atac_open AND atac_close (log rate
  per SD, same scale in all five). Magnitude coefficients (log|logFC| per SD) reported, not in the rule.
Inputs  data/feature_matrix/<100 kb BRCA>, resources/atacseq/files/DARs/woCNAs/<20 kb BRCA>,
        analyses/v4/BRCA/100000bp/core_group_threshold/{groups,layer_counts,core_threshold}.tsv
Outputs analyses/v4/BRCA/100000bp/atac_layers_signal/{atac_counts,signal,coefficients_atac,core_threshold_atac}.tsv,
        log.txt
Usage (project root, pilot env)  python - [--root .] [--n_shifts 100] [--workers 16] < _from_cluster/atac_layers_signal.py
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one thread per pool worker
    os.environ[v] = "1"
import argparse, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--root", default=".")
p.add_argument("--fdr", type=float, default=0.05)
p.add_argument("--thr", type=float, default=0.01)
p.add_argument("--ridges", type=float, nargs="+", default=[1, 10, 100, 1000, 1e4, 1e5, 1e6, 1e7])
p.add_argument("--n_shifts", type=int, default=100)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--workers", type=int, default=16)
p.add_argument("--window", type=int, default=100000, help="bin size in bp (NOTE 16/12/2026)")
p.add_argument("--atac_source", choices=["dars", "patients"], default="dars",
               help="dars = 20 kb DAR pieces per bin (original); patients = pairs with an event per bin (0..13)")
a = p.parse_args()
R0 = a.root
# NOTE (16/12/2026): the resolution is now an argument (--window, default 100000) and so is where the ATAC layer comes
# from (--atac_source, default "dars" = the original behaviour).
#   dars      the cohort-level 20 kb DARs, counted per bin: atac_open/atac_close = how many of the bin's 20 kb pieces
#             are significant, exposure = pieces tested. Only meaningful when --window is a multiple of 20 kb AND
#             larger than it; at --window 20000 a bin IS one piece and the count collapses to 0/1.
#   patients  the per-patient events of atac_pair_events.R at the SAME window: atac_open/atac_close = how many of the
#             13 tumour-NAT pairs have an event in the bin (0..13), exposure constant (every bin has the same 13
#             pairs, so it is absorbed by the intercept, as in atac_pair_selection.py). No magnitude layers: the core
#             rule uses the occurrence layers only, magnitudes were reported but never part of it.
DATASET = (f"data/feature_matrix/hg38_binned_{a.window}_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_"
           "f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
DARS20 = "resources/atacseq/files/DARs/woCNAs/hg38_binned_20000_0_20_15_200_1_6_BRCA_female_50_0.2"
PAIR_EVENTS = f"analyses/v4/BRCA/{a.window}bp/atac_pair_events/bin_events.tsv"
CORE = f"analyses/v4/BRCA/{a.window}bp/core_group_threshold"
out = f"{R0}/analyses/v4/BRCA/{a.window}bp/atac_layers_signal"
if a.atac_source == "dars" and a.window <= 20000:
    sys.exit(f"ERROR: --atac_source dars needs a window larger than the 20 kb DARs so a bin has several pieces, "
             f"but --window is {a.window}. Use --atac_source patients.")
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
REP = GR.drop_duplicates("group").set_index("group")["representative"]
MODEL_FEATS = [REP[g] for g in sorted(REP.index)]          # same column order as the threshold run
log(f"{len(D)} bins; {len(MODEL_FEATS)} group representatives from {CORE}/groups.tsv")

LC = pd.read_csv(f"{R0}/{CORE}/layer_counts.tsv", sep="\t", dtype={"binID": str})
D = D.merge(LC[["binID", "driver_window"]], on="binID", how="left")
if D["driver_window"].isna().any():
    sys.exit(f"ERROR: {int(D['driver_window'].isna().sum())} bins without driver_window in {CORE}/layer_counts.tsv")
D["driver_window"] = D["driver_window"].astype(bool)

# ======================================== ATAC counts per 100 kb bin from the 20 kb DARs ============================
if a.atac_source == "dars":
    A = pd.read_csv(f"{R0}/{DARS20}", sep="\t", usecols=["logFC", "FDR", "binID"], dtype={"binID": str})
    A["chr"] = A["binID"].str.split("_").str[0]
    # 20 kb bin k covers ((k-1)*20 kb, k*20 kb] -> bin of this window: (k-1)//(window/20 kb) + 1
    per_bin = a.window // 20000
    A["bin100"] = A["chr"] + "_" + ((A["binID"].str.split("_").str[1].astype(int) - 1) // per_bin + 1).astype(str)
    A["open"] = (A["FDR"] < a.fdr) & (A["logFC"] > 0)
    A["close"] = (A["FDR"] < a.fdr) & (A["logFC"] < 0)
    A["log_abs_fc"] = np.log(A["logFC"].abs())
    C = A.groupby("bin100").agg(n_tested=("FDR", "size"), atac_open=("open", "sum"), atac_close=("close", "sum"))
    C["mag_open"] = A[A["open"]].groupby("bin100")["log_abs_fc"].mean()
    C["mag_close"] = A[A["close"]].groupby("bin100")["log_abs_fc"].mean()
    log(f"20 kb pieces tested: {len(A)} ({per_bin} per {a.window} bp bin); open {int(A['open'].sum())}, "
        f"close {int(A['close'].sum())} (FDR < {a.fdr})")
else:
    # per-patient events of atac_pair_events.R at this window: atac_open/atac_close = pairs with an event (0..13).
    # n_tested = n_pairs, constant over the bins, so in the Poisson GLM it only shifts the intercept.
    E = pd.read_csv(f"{R0}/{PAIR_EVENTS}", sep="\t", dtype={"binID": str})
    for col in ("n_pairs", "atac_open", "atac_close"):
        if col not in E.columns:
            sys.exit(f"ERROR: column '{col}' missing from {PAIR_EVENTS}; run atac_pair_events.R --window {a.window}.")
    C = E.set_index("binID")[["n_pairs", "atac_open", "atac_close"]].rename(columns={"n_pairs": "n_tested"})
    C["mag_open"] = np.nan      # no per-event magnitude in bin_events.tsv; never part of the core rule
    C["mag_close"] = np.nan
    if C["n_tested"].nunique() != 1:
        log(f"WARNING: n_pairs is not constant over the bins (values {sorted(C['n_tested'].unique())[:5]}...); "
            f"the exposure is no longer absorbed by the intercept")
    log(f"per-patient events at {a.window} bp over {len(C)} bins ({int(C['n_tested'].iloc[0])} pairs each): "
        f"open {int(C['atac_open'].sum())}, close {int(C['atac_close'].sum())}")
D = D.merge(C, left_on="binID", right_index=True, how="left")
D["n_tested"] = D["n_tested"].fillna(0)
log(f"100 kb bins with >= 1 tested 20 kb piece: {int((D['n_tested'] > 0).sum())} of {len(D)} "
    f"(the others have no ATAC layer row)")
D[["binID", "n_tested", "atac_open", "atac_close", "mag_open", "mag_close", "driver_window"]].to_csv(
    f"{out}/atac_counts.tsv", sep="\t", index=False)

ok = (D["n_tested"] > 0) & ~D["driver_window"]
ROWS = {}                                  # layer -> (bins, y, offset or None)
for l in ("atac_open", "atac_close"):
    ROWS[l] = (np.where(ok)[0], D.loc[ok, l].to_numpy(float), np.log(D.loc[ok, "n_tested"].to_numpy(float)))
# NOTE (16/12/2026): with --atac_source patients there are no per-event magnitudes, so the two Gaussian layers have
# no rows at all. Keeping them in LAYERS made the ridge tuning divide by a zero null loss (ZeroDivisionError).
MAGS = [l for l in ("mag_open", "mag_close") if (ok & D[l].notna()).sum() > 0]
for l in MAGS:
    m = ok & D[l].notna()
    ROWS[l] = (np.where(m)[0], D.loc[m, l].to_numpy(float), None)
POIS = ["atac_open", "atac_close"]
LAYERS = POIS + MAGS
if not MAGS:
    log("no magnitude layers (atac_source=patients): the core rule uses the occurrence layers only")
for l in LAYERS:
    log(f"  {l}: {len(ROWS[l][0])} bins, " + (f"{ROWS[l][1].sum():.0f} events" if l in POIS else
                                             f"mean log|logFC| {ROWS[l][1].mean():.3f}"))
X_all = D[MODEL_FEATS].to_numpy(float)
CHR = D["chr"].to_numpy()
CHROMS = list(dict.fromkeys(CHR))


# ======================================== models (Poisson as core_group_test.py; Gaussian closed form) ==============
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


def fit_gauss(Z, y, ridge):
    """Ridge least squares, intercept (column 0) not penalised. Ridge is on the sum of squares, so its scale differs
    from the Poisson one; the grid is tuned per layer anyway."""
    pen = np.full(Z.shape[1], ridge); pen[0] = 0
    return np.linalg.solve(Z.T @ Z + np.diag(pen), Z.T @ y)


def poisson_dev(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def zscore(Xtr, Xte):
    m, s = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0); s[s == 0] = 1
    return np.nan_to_num((Xtr - m) / s), np.nan_to_num((Xte - m) / s)


def heldout(X, layer, ridge):
    """Held-out score summed over left-out chromosomes: (model loss, intercept-only loss). Poisson: deviance;
    Gaussian: sum of squared errors (intercept-only = training mean)."""
    bins, y, off = ROWS[layer]
    c = CHR[bins]
    loss, loss0 = 0.0, 0.0
    for ch in CHROMS:
        te = c == ch
        if not te.any():
            continue
        tr = ~te
        Xtr, Xte = zscore(X[bins[tr]], X[bins[te]])
        Ztr = np.hstack([np.ones((tr.sum(), 1)), Xtr]); Zte = np.hstack([np.ones((te.sum(), 1)), Xte])
        if off is not None:
            b = fit_poisson(Ztr, y[tr], off[tr], ridge)
            loss += poisson_dev(y[te], np.exp(off[te] + Zte @ b))
            rate0 = y[tr].sum() / np.exp(off[tr]).sum()
            loss0 += poisson_dev(y[te], rate0 * np.exp(off[te]))
        else:
            b = fit_gauss(Ztr, y[tr], ridge)
            loss += np.sum((y[te] - Zte @ b) ** 2)
            loss0 += np.sum((y[te] - y[tr].mean()) ** 2)
    if not np.isfinite(loss):
        sys.exit(f"ERROR: non-finite held-out loss in layer {layer}: check NA / exposures")
    return 1 - loss / loss0              # held-out deviance explained (Poisson) or R2 (Gaussian)


def tune_job(job):
    l, r = job
    return l, r, heldout(X_all, l, r)


def shift_job(job):
    l, k, shift, r = job
    return l, k, heldout(np.roll(X_all, shift, axis=0), l, r)


# ======================================== signal at all ==============================================================
with Pool(a.workers) as pool:
    TUNE = pool.map(tune_job, [(l, r) for l in LAYERS for r in a.ridges])
    RIDGE, OBS = {}, {}
    for l in LAYERS:
        sc = {r: s for ll, r, s in TUNE if ll == l}
        RIDGE[l] = max(sc, key=sc.get)
        OBS[l] = sc[RIDGE[l]]
        log(f"  {l}: held-out score per ridge " + ", ".join(f"{r:g}: {s:.4f}" for r, s in sc.items())
            + f" -> ridge {RIDGE[l]:g}")
    rng = np.random.default_rng(a.seed)
    n = len(D)
    jobs = [(l, k, int(rng.integers(int(0.1 * n), int(0.9 * n))), RIDGE[l]) for l in LAYERS for k in range(a.n_shifts)]
    NULL = pool.map(shift_job, jobs, chunksize=4)
NL = pd.DataFrame(NULL, columns=["layer", "shift", "score_null"])
rows = []
for l in LAYERS:
    nul = NL.loc[NL["layer"] == l, "score_null"].to_numpy()
    rows.append({"layer": l, "model": "poisson" if l in POIS else "gaussian", "n_bins": len(ROWS[l][0]),
                 "ridge": RIDGE[l], "heldout_score": OBS[l],
                 "score": "dev_explained" if l in POIS else "R2",
                 "null_mean": nul.mean() if len(nul) else np.nan,
                 "null_q95": np.quantile(nul, 0.95) if len(nul) else np.nan,
                 "p_shift": (1 + np.sum(nul >= OBS[l])) / (len(nul) + 1) if len(nul) else np.nan})
S = pd.DataFrame(rows)
S.to_csv(f"{out}/signal.tsv", sep="\t", index=False)
log("signal (held-out, leave one chromosome out; null = whole predictor matrix circularly shifted):\n"
    + S.to_string(index=False))

# ======================================== full-data coefficients and the core with ATAC =============================
coef_rows = []
for l in LAYERS:
    bins, y, off = ROWS[l]
    Xz, _ = zscore(X_all[bins], X_all[bins[:1]])
    Z = np.hstack([np.ones((len(bins), 1)), Xz])
    b = fit_poisson(Z, y, off, RIDGE[l]) if off is not None else fit_gauss(Z, y, RIDGE[l])
    coef_rows += [(l, f, b[1 + j]) for j, f in enumerate(MODEL_FEATS)]
CO = pd.DataFrame(coef_rows, columns=["layer", "feature", "coef"])
CO.to_csv(f"{out}/coefficients_atac.tsv", sep="\t", index=False)
coef = CO.pivot(index="feature", columns="layer", values="coef")

TT = pd.read_csv(f"{R0}/{CORE}/core_threshold.tsv", sep="\t")
for l in LAYERS:
    TT[f"coef_{l}"] = TT["representative"].map(coef[l])
if TT[[f"coef_{l}" for l in LAYERS]].isna().any().any():
    sys.exit("ERROR: some representatives of core_threshold.tsv have no ATAC coefficient (groups.tsv mismatch?)")
TT = TT.rename(columns={"core": "core3"})
core_layers = ["syn", "cna_gain", "cna_loss"] + POIS
TT["core5"] = np.all([TT[f"coef_{l}"].abs() >= a.thr for l in core_layers], axis=0)
TT["atac_only_pass"] = np.all([TT[f"coef_{l}"].abs() >= a.thr for l in POIS], axis=0)
TT = TT.sort_values(["core5", "core3", "group"], ascending=[False, False, True])
TT.to_csv(f"{out}/core_threshold_atac.tsv", sep="\t", index=False)
show = ["representative"] + [f"coef_{l}" for l in core_layers + MAGS] + ["core3", "core5"]
log(f"core with ATAC: |coef| >= {a.thr} in {core_layers}: {int(TT['core5'].sum())} groups "
    f"(core of the 3-layer run: {int(TT['core3'].sum())}); groups passing in both ATAC layers: "
    f"{int(TT['atac_only_pass'].sum())}\n" + TT[TT["core3"] | TT["core5"]][show].round(4).to_string(index=False))
log(f"written {out}/")
