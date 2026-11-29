#!/usr/bin/env python
"""
BURNER - per-feature burden interaction (Gab, 29/11/2026): split predictors into supply-like and selection-like using
only per-patient mutation calls (no neutral class). Follow-up of burden_scaling_test.py (bin groups).

Model, per feature and mutation class (syn / mis / trunc), Poisson on aggregated cells:
    log E[y] = log(sites) + a + beta * z + gamma * lb + delta * z * lb
  cell = patient p x chromosome c x feature decile d (coding bins only)
  y    = events of the class of patient p in the bins of (c, d); sites = possible substitutions of the class in (c, d)
  z    = sites-weighted mean, over the bins of (c, d), of the feature's rank-normal score (computed on coding bins)
  lb   = log burden of patient p from the chromosomes OTHER than c (syn+mis+trunc events; leave-one-chromosome-out, as in
         burden_scaling_test.py, so that burden noise does not attenuate slopes), centred on its mean over cells
  beta  = effect of the feature at average burden (per SD of z)
  delta = change of that effect per unit log burden. Supply-like: delta ~ 0 (the feature moves the rate the same way at
          every burden). Selection-like: delta opposite in sign to beta (the feature's effect weakens as burden grows:
          a burden-insensitive component). Synonymous = diagnostic: delta should be ~ 0 for every feature; delta != 0
          there means burden-dependent supply (e.g. signatures), which would masquerade as selection in mis / trunc.
Inference for delta: permutation of patients' burden profiles (rows of the LOCO burden matrix), N_PERM times; under
"no interaction" patients are exchangeable and each patient keeps his own hit pattern (hotspots, drivers), which is the
noise relevant for delta. p = two-sided, centred on the permutation mean; BH q per class over features (controls out).
beta has NO p-value here (genomic dependence would need a block bootstrap): it is plotted as an effect only.

Features: same preprocessing as pilot_class_interaction_test.py (gene-level NA -> 0, distance NA -> 2 Mb, drop >= 50% NA
and constant features, Hi-C eigenvectors oriented by GC per chromosome); no AOE masking. Positive controls:
dist.to.closest.OG / TSG (expected selection-like: beta < 0, delta > 0).
Usage (cluster, pilot env): python burden_feature_interaction.py BRCA [n_workers]   (default: $SLURM_CPUS_PER_TASK or 1)
Outputs: analyses/v4/<C>/20000bp/burden_feature_interaction/{effects.tsv, beta_vs_delta.png, log.txt}
"""
import sys, os, time
# features run in parallel worker processes (N_WORKERS); one BLAS thread each to avoid oversubscribing the cores
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import multiprocessing as mp
import numpy as np, pandas as pd
from scipy.stats import norm

COHORT = sys.argv[1]
N_PERM, N_DEC, SEED, BIN = 200, 10, 1, 20000
# workers: optional 2nd argument, else the SLURM allocation, else 1
N_WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
DATASET = f"analyses/v4/{COHORT}/20000bp/weighted_gene_features/dataset_weighted.tsv"
LABELS = "config/predictor_identity_labels.tsv"
EVENTS = f"analyses/v4/{COHORT}/20000bp/pilot_classes/drivers_gene_level/events_classified.tsv"
OUT = f"analyses/v4/{COHORT}/20000bp/burden_feature_interaction"
os.makedirs(OUT, exist_ok=True)
t0 = time.time(); LOG = []
def log(m):
    m = f"[{time.time() - t0:.0f}s] {m}"; print(m, flush=True); LOG.append(m)

# ============================ dataset and features (as pilot_class_interaction_test.py) ============================
D = pd.read_csv(DATASET, sep="\t")
D["chr"] = D.binID.str.split("_").str[0]; D["idx"] = D.binID.str.split("_").str[1].astype(int)
chrom_key = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
D = D.sort_values(["chr", "idx"], key=lambda s: s.map(chrom_key) if s.name == "chr" else s).reset_index(drop=True)
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
CONTROLS = [c for c in ("dist.to.closest.OG", "dist.to.closest.TSG") if c in D.columns]
EXPOSURE = [c for c in D.columns if c.startswith(("sites_", "wsites_", "expo_"))]
EXONIC = ["cds_bp"] if "cds_bp" in D.columns else []
FEATS = [c for c in D.columns if c not in ALT + CONTROLS + EXPOSURE + EXONIC + ["binID", "chr", "idx"]]
GENE_LEVEL = [c for c in FEATS if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                                        "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in GENE_LEVEL: D[c] = D[c].fillna(0)
for c in [c for c in FEATS + CONTROLS if c.startswith("dist")]: D[c] = D[c].fillna(2e6)
too_many_na = [c for c in FEATS if D[c].isna().mean() >= 0.5]
constant = [c for c in FEATS if c not in too_many_na and D[c].nunique() <= 1]
FEATS = [c for c in FEATS if c not in too_many_na + constant]
eig = [c for c in FEATS if c.startswith("eigen_")]
if eig and "GC_content" in FEATS:
    for ch, rows in D.groupby("chr").groups.items():
        for c in eig:
            r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0: D.loc[rows, c] = -D.loc[rows, c]
L = pd.read_csv(LABELS, sep="\t").set_index("feature")
log(f"{len(D)} bins, {len(FEATS)} features + {len(CONTROLS)} controls; dropped {len(too_many_na)} >= 50% NA "
    f"{too_many_na}, {len(constant)} constant {constant}")

# coding bins only (mutations exist only there)
C = D[D.sites_syn.fillna(0) > 0].reset_index(drop=True)
CHROMS = sorted(C.chr.unique(), key=chrom_key)
# NOTE (29/11/2026): category codes are int8: CHR_CODE * N_DEC overflowed for chromosome codes > 12 (negative cell
# indices; second BRCA run crashed). Cast to int64.
CHR_CODE = pd.Categorical(C.chr, categories=CHROMS).codes.astype(np.int64)
N_CHR = len(CHROMS)
POS = pd.Series(np.arange(len(C)), index=C.binID)
log(f"coding bins: {len(C)} on {N_CHR} chromosomes")

# ============================ events and LOCO burden ============================
E = pd.read_csv(EVENTS, sep="\t", dtype={"chr": str})
E = E[E.cls.isin(["syn", "mis", "trunc"])].copy()
E["binID"] = E.chr + "_" + ((E.pos.astype(np.int64) - 1) // BIN + 1).astype(str)
n0 = len(E); E = E[E.binID.isin(POS.index)]
log(f"events syn/mis/trunc: {n0}, {n0 - len(E)} outside coding dataset bins dropped; {E.COSMIC_SAMPLE_ID.nunique()} patients")
PATIENTS = np.sort(E.COSMIC_SAMPLE_ID.unique())
E["p"] = pd.Index(PATIENTS).get_indexer(E.COSMIC_SAMPLE_ID)
E["b"] = POS[E.binID].to_numpy()
M = np.zeros((len(PATIENTS), N_CHR)); np.add.at(M, (E.p.to_numpy(), CHR_CODE[E.b.to_numpy()]), 1.0)
other = M.sum(axis=1, keepdims=True) - M
with np.errstate(divide="ignore"):
    LB = np.where(other > 0, np.log(other), np.nan)                          # patients x chromosomes
log(f"burden (events per patient): median {np.median(M.sum(1)):.0f}, 5-95% {np.percentile(M.sum(1), 5):.0f}-"
    f"{np.percentile(M.sum(1), 95):.0f}; patient x chromosome rows with 0 burden elsewhere: {int(np.isnan(LB).sum())}")
# NOTE (29/11/2026): patients with an undefined LOCO burden on any chromosome (all their events on one chromosome) are
# dropped entirely: the permutation moves whole burden profiles between patients, and their NaN would land on other
# patients' rows and break every permuted fit (BRCA run: all permutations failed). Logged.
keep_pat = np.isfinite(LB).all(axis=1)
if not keep_pat.all():
    log(f"patients dropped (undefined burden on some chromosome): {int((~keep_pat).sum())} of {len(PATIENTS)}: "
        f"{PATIENTS[~keep_pat].tolist()}")
    new_index = np.full(len(PATIENTS), -1); new_index[keep_pat] = np.arange(int(keep_pat.sum()))
    E["p"] = new_index[E.p.to_numpy()]
    n_ev = len(E); E = E[E.p >= 0]
    log(f"events of the dropped patients removed: {n_ev - len(E)}")
    PATIENTS, LB = PATIENTS[keep_pat], LB[keep_pat]
EV = {cls: E[E.cls == cls][["p", "b"]].to_numpy() for cls in ("syn", "mis", "trunc")}

# ============================ Poisson IRLS with offset (4 parameters) ============================
def fit_poisson(X, y, off, b0=None, max_iter=50, tol=1e-9):
    b = np.zeros(X.shape[1]) if b0 is None else b0.copy()
    if b0 is None: b[0] = np.log(y.sum() / np.exp(off).sum())
    for _ in range(max_iter):
        eta = off + X @ b; mu = np.exp(eta)
        try:
            step = np.linalg.solve(X.T @ (X * mu[:, None]), X.T @ (y - mu))
        except np.linalg.LinAlgError:
            return None
        b = b + step
        if np.max(np.abs(step)) < tol: return b
    return None

def rank_normal(x):
    r = pd.Series(x).rank(method="average").to_numpy()
    return norm.ppf((r - 0.5) / len(r))

# ============================ per feature x class ============================
def run_feature(task):
    """All classes of one feature. Own random stream per feature (SEED, feature index): results do not depend on the
    number of workers or on the order in which features finish. Returns (rows, log messages)."""
    i_feat, feat = task
    rng = np.random.default_rng([SEED, i_feat])
    rows, msgs = [], []
    role = "positive_control" if feat in CONTROLS else "feature"
    v = C[feat].to_numpy(float); ok = np.isfinite(v)
    if ok.sum() < len(C):
        msgs.append(f"{feat}: {int((~ok).sum())} coding bins with NA dropped")
    z = np.full(len(C), np.nan); z[ok] = rank_normal(v[ok])
    # NOTE (29/11/2026): deciles on ranks with RANDOM tie-breaking (fixed per-feature stream). With average ranks,
    # zero-inflated features (weighted ess_score: ~90% of coding bins at 0) collapsed to < 2 groups and qcut produced
    # invalid labels (first BRCA run crashed). Tied bins share the same z, so the cell means zbar stay exact; only which
    # tied bins share a cell is random.
    dec = np.full(len(C), -1)
    tie_break = rng.permutation(int(ok.sum()))
    order = np.lexsort((tie_break, z[ok]))                               # sort by z, ties in random order
    rank_first = np.empty(int(ok.sum()), dtype=np.int64); rank_first[order] = np.arange(int(ok.sum()))
    dec[ok] = (rank_first * N_DEC) // int(ok.sum())                     # 0 .. N_DEC-1, equal-size groups
    if (dec[ok] < 0).any() or (dec[ok] >= N_DEC).any():
        raise SystemExit(f"ERROR: {feat}: invalid decile labels (bug in the grouping)")
    n_groups = len(np.unique(z[ok]))                                     # distinct feature values (for the log)
    if n_groups < 2:
        msgs.append(f"WARNING: {feat} has < 2 distinct groups on coding bins: not testable"); return rows, msgs
    cell = np.where(ok, CHR_CODE * N_DEC + dec, -1)                       # chromosome x decile
    n_cell = N_CHR * N_DEC
    cell_chr = np.arange(n_cell) // N_DEC
    for cls in ("syn", "mis", "trunc"):
        sites = C[f"sites_{cls}"].fillna(0).to_numpy(float)
        expo = np.bincount(cell[ok], weights=sites[ok], minlength=n_cell)
        zbar = np.bincount(cell[ok], weights=(sites * np.nan_to_num(z))[ok], minlength=n_cell) / np.maximum(expo, 1e-12)
        ev = EV[cls]; ce = cell[ev[:, 1]]; keep_ev = ce >= 0
        Y = np.zeros((len(PATIENTS), n_cell)); np.add.at(Y, (ev[keep_ev, 0], ce[keep_ev]), 1.0)
        lbm = LB[:, cell_chr]                                             # patients x cells
        valid = (expo[None, :] > 0) & np.isfinite(lbm)
        pi, ci = np.nonzero(valid)
        y = Y[pi, ci]; off = np.log(expo[ci]); zz = zbar[ci]
        lb_mean = lbm[pi, ci].mean()
        def design(lb_rows):
            lbc = lb_rows - lb_mean
            return np.column_stack([np.ones_like(zz), zz, lbc, zz * lbc])
        b = fit_poisson(design(lbm[pi, ci]), y, off)
        if b is None:
            msgs.append(f"WARNING: {feat} {cls}: fit did not converge"); continue
        perm = np.empty(N_PERM)
        for k in range(N_PERM):
            sh = rng.permutation(len(PATIENTS))                           # shuffle whole burden profiles of patients
            bp = fit_poisson(design(LB[sh][:, cell_chr][pi, ci]), y, off, b0=np.r_[b[:2], 0.0, 0.0])
            perm[k] = np.nan if bp is None else bp[3]
        perm = perm[np.isfinite(perm)]
        pc = perm - perm.mean()
        p = (1 + np.sum(np.abs(pc) >= abs(b[3] - perm.mean()))) / (1 + len(perm))
        rows.append(dict(feature=feat, role=role, cls=cls, group=L["group"].get(feat, np.nan) if "group" in L.columns else np.nan,
                         prior=L[f"mut_{cls}"].get(feat, np.nan) if f"mut_{cls}" in L.columns else np.nan,
                         beta=b[1], gamma=b[2], delta=b[3], delta_perm_mean=perm.mean(), delta_perm_sd=perm.std(ddof=1),
                         z_delta=(b[3] - perm.mean()) / perm.std(ddof=1), p_delta=p, n_perm=len(perm),
                         n_groups=n_groups, n_cells=len(y), events=int(y.sum())))
    msgs.append(f"done {feat}: " + ", ".join(f"{r['cls']} beta {r['beta']:+.3f} delta {r['delta']:+.3f} (p {r['p_delta']:.3f})"
                                         for r in rows))
    return rows, msgs

# NOTE: workers are forked (Linux): they inherit C, LB, EV, ... without copying them through pickling.
TASKS = list(enumerate(FEATS + CONTROLS))
log(f"running {len(TASKS)} features x 3 classes x (1 + {N_PERM}) fits on {N_WORKERS} worker(s)")
rows = []
if N_WORKERS > 1:
    with mp.get_context("fork").Pool(N_WORKERS) as pool:
        results = pool.imap(run_feature, TASKS)                          # imap keeps the feature order
        for feat_rows, msgs in results:
            rows.extend(feat_rows)
            for m in msgs: log(m)
else:
    for task in TASKS:
        feat_rows, msgs = run_feature(task)
        rows.extend(feat_rows)
        for m in msgs: log(m)


R = pd.DataFrame(rows)
R["q_delta"] = np.nan
for cls, g in R[R.role == "feature"].groupby("cls"):
    p_arr = g.p_delta.to_numpy(); m = len(p_arr); o = np.argsort(p_arr)
    q = p_arr[o] * m / np.arange(1, m + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty(m); qq[o] = np.minimum(q, 1); R.loc[g.index, "q_delta"] = qq
R["selection_like"] = (np.sign(R.delta) == -np.sign(R.beta))
R.to_csv(f"{OUT}/effects.tsv", sep="\t", index=False)
for cls in ("syn", "mis", "trunc"):
    g = R[(R.cls == cls) & (R.role == "feature")]
    log(f"{cls}: {int((g.q_delta < 0.05).sum())} of {len(g)} features with q_delta < 0.05 "
        f"({int(((g.q_delta < 0.05) & g.selection_like).sum())} selection-like); permutation p < 0.05: {(g.p_delta < 0.05).mean():.2f}")

# ============================ figure: beta vs delta ============================
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 3, figsize=(19, 6.5))
for ax, cls in zip(axes, ("syn", "mis", "trunc")):
    g = R[R.cls == cls]
    lim_x = 1.1 * np.nanmax(np.abs(R.beta)); lim_y = 1.1 * np.nanmax(np.abs(R.delta))
    ax.fill_between([-lim_x, 0], 0, lim_y, color="#f2e6d9", zorder=0)       # beta < 0, delta > 0
    ax.fill_between([0, lim_x], -lim_y, 0, color="#f2e6d9", zorder=0)      # beta > 0, delta < 0
    ax.axhline(0, color="grey", lw=0.8); ax.axvline(0, color="grey", lw=0.8)
    feat = g[g.role == "feature"]; sig = feat.q_delta < 0.05
    ax.scatter(feat.beta[~sig], feat.delta[~sig], s=18, color="#9e9e9e", label="q(delta) >= 0.05")
    ax.scatter(feat.beta[sig], feat.delta[sig], s=28, color="#c0392b", label="q(delta) < 0.05")
    ctl = g[g.role == "positive_control"]
    ax.scatter(ctl.beta, ctl.delta, s=60, marker="D", facecolor="none", edgecolor="#1f4e79", lw=1.5,
               label="positive controls (OG / TSG distance)")
    for _, r in pd.concat([feat[sig], ctl]).iterrows():
        ax.annotate(r.feature, (r.beta, r.delta), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
    ax.set_xlim(-lim_x, lim_x); ax.set_ylim(-lim_y, lim_y)
    ax.set_xlabel("beta: feature effect at average burden (log rate per SD)")
    ax.set_ylabel("delta: change of the effect per unit log burden")
    ax.set_title(f"{COHORT} 20 kb - {cls}" + ("  (diagnostic: expected delta ~ 0)" if cls == "syn" else ""))
    ax.legend(fontsize=7, loc="lower left")
fig.text(0.5, 0.01, "shaded quadrants = selection-like (the effect weakens as patient burden grows); "
         "delta ~ 0 = supply-like (same effect at every burden). Burden from the other chromosomes; p(delta) by patient permutation.",
         ha="center", fontsize=8.5)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(f"{OUT}/beta_vs_delta.png", dpi=150)
open(f"{OUT}/log.txt", "w").write("\n".join(LOG) + "\n")
log(f"written {OUT}/effects.tsv, beta_vs_delta.png")
