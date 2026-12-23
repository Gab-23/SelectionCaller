#!/usr/bin/env python
"""
BURNER (15/12/2026, Gab: "let's find modules ... go with the five occurrence layers").
Forward module selection on FIVE occurrence layers, all starting from the core redefined with ATAC (core5 of
atac_layers_signal.py: |coef| >= 0.01 in syn, cna_gain, cna_loss, atac_open, atac_close).
Rule = core_group_test.py --forward_from (11/12): per layer, per round, ridge retuned on the current set, every remaining
group representative added in turn (held-out deviance explained gain, leave one chromosome out); the best is KEPT only
if its gain beats the 95th percentile of the max-of-shadows null (per shift, the best gain over ALL remaining candidates
shifted by the same circular shift; --forward_shifts shifts in [10%, 90%] of the bins); else stop.
Layers (rows and exposures as the 11/12 threshold run, from its layer_counts.tsv; driver windows removed everywhere):
  syn         copy-neutral synonymous (copy_neutral_syn/syn_counts.tsv), exposure wsites_syn x n_neutral / n_cases,
              cds_bp >= 500, n_neutral >= 20
  cna_gain    focal gain breakpoints (layer_counts.tsv), exposure n_patients x probe_density, probe_density > 0
  cna_loss    same for losses
  atac_open   significant (FDR < 0.05) more-open 20 kb pieces per 100 kb bin, exposure = tested pieces
  atac_close  same, less open
Regression check: the full model (all 46 representatives, tuned ridge) must reproduce the held-out deviance explained of
  the threshold run (syn 0.0329, cna_gain 0.0428, cna_loss 0.0477); logged.
Inputs  data/feature_matrix/<100 kb BRCA>, analyses/v4/BRCA/100000bp/core_group_threshold/{groups,layer_counts}.tsv,
        analyses/v4/BRCA/100000bp/copy_neutral_syn/syn_counts.tsv,
        analyses/v4/BRCA/100000bp/atac_layers_signal/{atac_counts,core_threshold_atac}.tsv
Outputs analyses/v4/BRCA/100000bp/atac_layers_signal/forward/{forward_<layer>.tsv, forward_final_sets.tsv, log.txt}
Usage (project root, pilot env)  python - [--forward_shifts 20] [--workers 16] < _from_cluster/atac_forward_modules.py
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one thread per pool worker
    os.environ[v] = "1"
import argparse, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--root", default=".")
p.add_argument("--ridges", type=float, nargs="+", default=[1, 10, 100, 1000, 1e4, 1e5, 1e6, 1e7])
p.add_argument("--forward_shifts", type=int, default=20)
p.add_argument("--forward_max_rounds", type=int, default=30)
p.add_argument("--n_patients", type=int, default=1075, help="patients with segments (11/12 log); scales the exposure only")
p.add_argument("--min_exonic_bp", type=float, default=500)
p.add_argument("--min_neutral_patients", type=int, default=20)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--workers", type=int, default=16)
a = p.parse_args()
R0 = a.root
DATASET = ("data/feature_matrix/hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_"
           "carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
CORE = "analyses/v4/BRCA/100000bp/core_group_threshold"
ATAC = "analyses/v4/BRCA/100000bp/atac_layers_signal"
SYN = "analyses/v4/BRCA/100000bp/copy_neutral_syn/syn_counts.tsv"
out = f"{R0}/{ATAC}/forward"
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
MODEL_FEATS = [REP[g] for g in sorted(REP.index)]
MEMBERS = GR.groupby("representative")["feature"].apply(lambda s: ",".join(s)).to_dict()

# ======================================== layers ======================================================================
LC = pd.read_csv(f"{R0}/{CORE}/layer_counts.tsv", sep="\t", dtype={"binID": str})
AC = pd.read_csv(f"{R0}/{ATAC}/atac_counts.tsv", sep="\t", dtype={"binID": str})
SC = pd.read_csv(f"{R0}/{SYN}", sep="\t", dtype={"binID": str})
D = D.merge(LC[["binID", "wsites_syn", "cna_gain", "cna_loss", "probe_density", "driver_window"]], on="binID", how="left")
D = D.merge(AC[["binID", "n_tested", "atac_open", "atac_close"]], on="binID", how="left")
D = D.merge(SC[["binID", "syn_neutral", "n_cases", "n_neutral"]], on="binID", how="left")
if D["driver_window"].isna().any():
    sys.exit(f"ERROR: {int(D['driver_window'].isna().sum())} bins without driver_window in {CORE}/layer_counts.tsv")
drv = D["driver_window"].astype(bool).to_numpy()
syn_ok = ((D["cds_bp"] >= a.min_exonic_bp) & (D["wsites_syn"] > 0) & D["mut_n_syn"].notna() & ~drv
          & D["n_neutral"].notna() & (D["n_neutral"] >= a.min_neutral_patients)).to_numpy()
cna_ok = ((D["probe_density"] > 0) & ~drv).to_numpy()
atac_ok = ((D["n_tested"].fillna(0) > 0) & ~drv).to_numpy()
ROWS = {"syn": (np.where(syn_ok)[0], D.loc[syn_ok, "syn_neutral"].to_numpy(float),
                np.log((D["wsites_syn"] * D["n_neutral"] / D["n_cases"]).to_numpy(float)[syn_ok]))}
for l in ("cna_gain", "cna_loss"):
    ROWS[l] = (np.where(cna_ok)[0], D.loc[cna_ok, l].to_numpy(float),
               np.log(a.n_patients * D.loc[cna_ok, "probe_density"].to_numpy(float)))
for l in ("atac_open", "atac_close"):
    ROWS[l] = (np.where(atac_ok)[0], D.loc[atac_ok, l].to_numpy(float), np.log(D.loc[atac_ok, "n_tested"].to_numpy(float)))
LAYERS = ["syn", "cna_gain", "cna_loss", "atac_open", "atac_close"]
for l in LAYERS:
    log(f"  {l}: {len(ROWS[l][0])} bins, {ROWS[l][1].sum():.0f} events")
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


def heldout_dev(X, layer, ridge):
    bins, y, off = ROWS[layer]
    c = CHR[bins]
    total = 0.0
    for ch in CHROMS:
        te = c == ch
        if not te.any():
            continue
        tr = ~te
        Xtr, Xte = X[bins[tr]], X[bins[te]]
        if X.shape[1]:
            m, s = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0); s[s == 0] = 1
            Xtr, Xte = np.nan_to_num((Xtr - m) / s), np.nan_to_num((Xte - m) / s)
        Ztr = np.hstack([np.ones((tr.sum(), 1)), Xtr]); Zte = np.hstack([np.ones((te.sum(), 1)), Xte])
        b = fit_poisson(Ztr, y[tr], off[tr], ridge)
        total += deviance(y[te], np.exp(off[te] + Zte @ b))
    if not np.isfinite(total):
        sys.exit(f"ERROR: non-finite held-out deviance in layer {layer} ({X.shape[1]} columns): check NA / exposures")
    return total


def eval_job(job):
    """Held-out deviance of the current set plus one candidate (optionally circularly shifted)."""
    feats, cand, layer, ridge, shift = job
    X = D[feats + ([cand] if cand else [])].to_numpy(float)
    if shift:
        X[:, -1] = np.roll(X[:, -1], shift)
    return cand, shift, heldout_dev(X, layer, ridge)


# ======================================== core ========================================================================
TT = pd.read_csv(f"{R0}/{ATAC}/core_threshold_atac.tsv", sep="\t")
CORE5 = TT.loc[TT["core5"].astype(str) == "True", "representative"].tolist()
if sorted(TT["representative"]) != sorted(MODEL_FEATS):
    sys.exit("ERROR: representatives of core_threshold_atac.tsv differ from groups.tsv")
log(f"core (|coef| >= 0.01 in the 5 layers): {len(CORE5)} {CORE5}; candidates {len(MODEL_FEATS) - len(CORE5)}")

rng = np.random.default_rng(a.seed)
n = len(D)
final_rows = []
with Pool(a.workers) as pool:
    # regression check: full model, ridge tuned
    dev0 = {l: heldout_dev(D[[]].to_numpy(float), l, 1.0) for l in LAYERS}
    full = pool.map(eval_job, [(MODEL_FEATS[:-1], MODEL_FEATS[-1], l, r, 0) for l in LAYERS for r in a.ridges])
    for i, l in enumerate(LAYERS):
        de = [1 - d / dev0[l] for _, _, d in full[i * len(a.ridges):(i + 1) * len(a.ridges)]]
        log(f"  regression check {l}: full-model held-out dev explained (best ridge) {max(de):.4f}")
    for l in LAYERS:
        cur = list(CORE5)
        final_rows += [{"layer": l, "predictor": f, "role": "core", "round": 0} for f in CORE5]
        rows_f = []
        for rnd in range(1, a.forward_max_rounds + 1):
            tune = pool.map(eval_job, [(cur[:-1], cur[-1], l, r, 0) for r in a.ridges])
            devs = {r: t[2] for r, t in zip(a.ridges, tune)}
            ridge = min(devs, key=devs.get)
            dev_cur = devs[ridge]
            cands = [f for f in MODEL_FEATS if f not in cur]
            if not cands:
                break
            res = pool.map(eval_job, [(cur, c, l, ridge, 0) for c in cands])
            gains = sorted(((dev_cur - d) / dev0[l], c) for c, _, d in res)[::-1]
            best_gain, best = gains[0]
            shifts = [int(rng.integers(int(0.1 * n), int(0.9 * n))) for _ in range(a.forward_shifts)]
            null = pool.map(eval_job, [(cur, c, l, ridge, sh) for sh in shifts for c in cands], chunksize=4)
            best_per_shift = {}
            for c, sh, d in null:     # per shift: the largest gain over ALL shifted candidates
                best_per_shift[sh] = max(best_per_shift.get(sh, -np.inf), (dev_cur - d) / dev0[l])
            null_gain = np.array(list(best_per_shift.values()))
            q95 = float(np.quantile(null_gain, 0.95))
            kept = best_gain > q95
            rows_f.append({"layer": l, "round": rnd, "candidate": best, "gain": best_gain, "shift_q95": q95,
                           "shift_max": null_gain.max(), "kept": kept, "dev_expl_before": 1 - dev_cur / dev0[l],
                           "ridge": ridge, "runner_up": gains[1][1] if len(gains) > 1 else "",
                           "runner_up_gain": gains[1][0] if len(gains) > 1 else np.nan})
            log(f"  {l} round {rnd}: set {len(cur)}, dev expl {1 - dev_cur / dev0[l]:.4f} (ridge {ridge:g}); best "
                f"{best} gain {best_gain:+.5f} vs shifted q95 {q95:+.5f} -> {'KEPT' if kept else 'STOP'}")
            if not kept:
                break
            cur.append(best)
            final_rows.append({"layer": l, "predictor": best, "role": "module", "round": rnd})
        pd.DataFrame(rows_f).to_csv(f"{out}/forward_{l}.tsv", sep="\t", index=False)
        log(f"  {l}: final {len(cur)} predictors ({len(cur) - len(CORE5)} modules): {cur[len(CORE5):]}")
FS = pd.DataFrame(final_rows)
FS["members"] = FS["predictor"].map(MEMBERS)
FS.to_csv(f"{out}/forward_final_sets.tsv", sep="\t", index=False)
log(f"written {out}/")
