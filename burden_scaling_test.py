#!/usr/bin/env python
"""
BURNER - burden scaling test (Gab, 29/11/2026): does a burden-proportional (supply) component separate from a
burden-insensitive (selection) component, using only per-patient alteration calls?

Principle: supply is a per-event rate, so the hits a patient gets in a set of bins grow ~ in proportion to the patient's
burden (total events of that alteration type). Selection is a fitness effect: a driver bin is hit about as often in
low-burden as in high-burden tumours (one hit is enough), so its rate grows LESS than burden.

Per alteration (cls) and bin group G, over rows = patient p x chromosome c:
  mutations (counts)   : y_Gpc ~ Poisson, log E[y_Gpc] = log(sites_Gc) + a + b_G * log B_p,-c
  CNAs (bins hit of n) : k_Gpc ~ Binomial(n_Gc, q), cloglog(q) = a + b_G * log B_p,-c   (cloglog: hit prob saturates)
  B_p,-c = burden of patient p of that alteration type measured on the chromosomes OTHER than c (mutations: syn/mis/
  trunc events; CNAs: fraction of bins hit by that type). Leave-one-chromosome-out removes regression dilution: with
  burden from all bins, the reference (which IS most of the burden) had slope ~1 mechanically and every other group was
  attenuated (toy: -0.07 on a pure supply group). Reported: delta_G = b_G - b_ref, ref = SAME class in the "other" bins (not TSG / OG
  / fragile), so the class's mutational spectrum and the burden definition cancel. Supply-like: delta ~ 0.
  Selection-like: delta < 0 (rate flatter than burden).
Uncertainty: patient bootstrap (same resample for G and ref). Null: random non-driver gene sets with the same number of
genes (delta of each set; empirical two-sided p of the real delta). Negative controls: synonymous in TSG / OG bins
(mutations); positive "supply" control for CNAs: deletions in fragile-site bins (no driver null for them).

Bins: dataset (20 kb, backbone mask-filtered) bins. Driver bins = bins whose annotation (annotated backbone) contains a
gene of the cohort IntOGen TSG / OG list. Coding bins = sites_syn > 0. Fragile bins = num.overlapping.FGS > 0.
Event -> bin: 1-based position p in bin index (p - 1) // 20000 + 1 (backbone bin i = [(i-1)*20000, i*20000) in BED).
CNA segment (BED) -> every dataset bin it overlaps; one count per patient and bin (adjacent segments of the same patient
touching the same bin are counted once).

LIMITS: driver lists come partly from TCGA (optimistic); arm-level CNAs hit driver bins as passengers (dilutes CNA
deltas); burden correlates with signatures (smoking / APOBEC): the same-class reference removes the spectrum shift only
if it is the same in driver and other bins; multiplicative (negative) selection does NOT change burden scaling and is
not detected by this test. Hypermutators (> 3000 coding events) were already excluded in events_classified.tsv.

Usage (cluster, pilot env): python burden_scaling_test.py LUAD     (or BRCA)
Outputs: analyses/v4/<C>/20000bp/burden_scaling/{patients.tsv, slopes.tsv, quintiles.tsv, burden_scaling.png, log.txt}
"""
import sys, os, time
import numpy as np, pandas as pd

COHORT = sys.argv[1]
N_BOOT, N_NULL, SEED, BIN = 1000, 100, 1, 20000
P = {"LUAD": dict(ds="data/feature_matrix/hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11",
                  gdc="LUAD_ALL"),
     "BRCA": dict(ds="data/feature_matrix/hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
                  gdc="BRCA_female")}[COHORT]
EVENTS = f"analyses/v4/{COHORT}/20000bp/pilot_classes/drivers_gene_level/events_classified.tsv"
CNA = {t: f"resources/GDC/CNAs/{t}/{P['gdc']}_50_0.2.bed" for t in ("ampl", "del")}
CNA_ALL = f"resources/GDC/CNAs/aggregated/{P['gdc']}.bed"           # all segments: patient universe
DRIVERS = {k: f"resources/IntOGen/{k}/hg38_v45_{COHORT}.sorted.bed" for k in ("TSG", "OG")}
BACKBONE = "resources/backbone/hg38_binned_20000_0_v45.mask.filtered.sorted.annotated.bed"
OUT = f"analyses/v4/{COHORT}/20000bp/burden_scaling"
os.makedirs(OUT, exist_ok=True)
t0 = time.time(); LOG = []
def log(m):
    m = f"[{time.time() - t0:.0f}s] {m}"; print(m, flush=True); LOG.append(m)
rng = np.random.default_rng(SEED)
strip = lambda s: s.str.replace("^chr", "", regex=True)

# ============================ bins and bin groups ============================
D = pd.read_csv(P["ds"], sep="\t", usecols=["binID", "sites_syn", "num.overlapping.FGS"])
D["chr"] = D.binID.str.split("_").str[0]; D["idx"] = D.binID.str.split("_").str[1].astype(int)
D = D.sort_values(["chr", "idx"]).reset_index(drop=True)
POS = pd.Series(np.arange(len(D)), index=D.binID)                  # binID -> row position
coding = D.sites_syn.fillna(0).to_numpy() > 0
fragile = D["num.overlapping.FGS"].fillna(0).to_numpy() > 0

BB = pd.read_csv(BACKBONE, sep="\t", header=None, usecols=[3, 4], names=["binID", "genes"]).dropna()
BB = BB[BB.binID.isin(POS.index)]
GB = BB.assign(gene=BB.genes.str.split(",")).explode("gene")[["gene", "binID"]]
GENE_BINS = GB.groupby("gene")["binID"].apply(lambda s: POS[s].to_numpy())
def driver_genes(path):
    g = pd.read_csv(path, sep="\t", header=None)[4].unique()
    missing = [x for x in g if x not in GENE_BINS.index]
    if missing:
        log(f"WARNING: {len(missing)} genes of {path} not in the annotated dataset bins (left out): {missing}")
    return [x for x in g if x in GENE_BINS.index]
DRV = {k: driver_genes(v) for k, v in DRIVERS.items()}
def bins_of(genes):
    m = np.zeros(len(D), bool)
    for g in genes: m[GENE_BINS[g]] = True
    return m
GROUP_BINS = {"TSG": bins_of(DRV["TSG"]), "OG": bins_of(DRV["OG"]), "fragile": fragile}
other = ~(GROUP_BINS["TSG"] | GROUP_BINS["OG"] | fragile)
log(f"{len(D)} dataset bins, {int(coding.sum())} coding; TSG {len(DRV['TSG'])} genes / {int(GROUP_BINS['TSG'].sum())} bins "
    f"({int((GROUP_BINS['TSG'] & coding).sum())} coding); OG {len(DRV['OG'])} genes / {int(GROUP_BINS['OG'].sum())} bins "
    f"({int((GROUP_BINS['OG'] & coding).sum())} coding); fragile bins {int(fragile.sum())}; other bins {int(other.sum())}")
# candidate genes for the null: genes with >= 1 coding bin, none of their bins in a driver gene
drv_mask = GROUP_BINS["TSG"] | GROUP_BINS["OG"]
NULL_GENES = np.array([g for g, b in GENE_BINS.items() if coding[b].any() and not drv_mask[b].any()])
log(f"null candidate genes: {len(NULL_GENES)}")

# ============================ per-patient hits per bin (sparse: patient x bin position) ============================
# mutations: one row per event in a dataset bin, class syn / mis / trunc
E = pd.read_csv(EVENTS, sep="\t", dtype={"chr": str})
E = E[E.cls.isin(["syn", "mis", "trunc"])].copy()
E["binID"] = E.chr + "_" + ((E.pos.astype(np.int64) - 1) // BIN + 1).astype(str)
n_before = len(E); E = E[E.binID.isin(POS.index)]
log(f"mutations: {n_before} syn/mis/trunc events, {n_before - len(E)} outside dataset bins dropped; "
    f"{E.COSMIC_SAMPLE_ID.nunique()} patients")
E["pos_bin"] = POS[E.binID].to_numpy()

# CNAs: bins hit per patient (distinct)
def cna_hits(path):
    S = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 5], names=["chr", "start", "end", "sample"])
    S["chr"] = strip(S.chr.astype(str))
    rows_p, rows_b = [], []
    for ch, s in S.groupby("chr"):
        dch = D[D.chr == ch]
        if dch.empty: continue
        idx = dch.idx.to_numpy(); pos = dch.index.to_numpy()
        lo = np.searchsorted(idx, s.start.to_numpy() // BIN + 1, side="left")
        hi = np.searchsorted(idx, (s.end.to_numpy() - 1) // BIN + 1, side="right")
        for smp, a_, b_ in zip(s["sample"].to_numpy(), lo, hi):
            if b_ > a_:
                rows_p.append(np.repeat(smp, b_ - a_)); rows_b.append(pos[a_:b_])
    H = pd.DataFrame({"sample": np.concatenate(rows_p), "pos_bin": np.concatenate(rows_b)}).drop_duplicates()
    return H
PATIENTS_CNA = pd.read_csv(CNA_ALL, sep="\t", header=None, usecols=[5])[5].unique()
CH = {t: cna_hits(p) for t, p in CNA.items()}
for t, H in CH.items():
    log(f"CNA {t}: {H['sample'].nunique()} of {len(PATIENTS_CNA)} patients with >= 1 bin hit; {len(H)} patient-bin hits")

# ============================ patient x chromosome tables ============================
# Burden is measured with noise. If the outcome bins are the same bins that define burden, the reference slope is
# mechanically ~1 while every other group is attenuated (regression dilution: toy, deletions in fragile bins came out
# -0.07 with no effect planted). Fix: rows = patient x chromosome, regressor = burden from the OTHER chromosomes
# (CNA segments and mutation events never span chromosomes), so its noise is independent of the outcome and the
# attenuation is the same for group and reference (it cancels in delta).
CHROMS = sorted(D.chr.unique(), key=lambda v: int(v) if v.isdigit() else 100 + ord(v[0]))
CHR_OF_BIN = pd.Categorical(D.chr, categories=CHROMS).codes
N_CHR = len(CHROMS)
BINS_PER_CHR = np.bincount(CHR_OF_BIN, minlength=N_CHR).astype(float)

def per_patient_chr(hits, sample_col, patients, weights=None):
    """patients x chromosomes matrix of hit counts (rows in the order of patients)."""
    pi = pd.Index(patients).get_indexer(hits[sample_col])
    ok = pi >= 0
    M = np.zeros((len(patients), N_CHR))
    np.add.at(M, (pi[ok], CHR_OF_BIN[hits.pos_bin.to_numpy()[ok]]), 1.0)
    return M

def loco_log_burden(hits, sample_col, patients, per_bin):
    """log burden of each patient from the chromosomes other than c (NaN where it is 0)."""
    M = per_patient_chr(hits, sample_col, patients)
    other_chr = M.sum(axis=1, keepdims=True) - M
    if per_bin:                                                    # CNAs: fraction of the bins outside c
        other_chr = other_chr / (BINS_PER_CHR.sum() - BINS_PER_CHR)[None, :]
    with np.errstate(divide="ignore"):
        return np.where(other_chr > 0, np.log(other_chr), np.nan)

# ============================ GLM fits (2 parameters + offset, IRLS) ============================
def fit_slope(x, y, n=None, family="poisson", offset=None, max_iter=100, tol=1e-10):
    """Slope b of log E[y] = offset + a + b x (Poisson) or cloglog P(hit) = a + b x (y hits of n, binomial)."""
    X = np.column_stack([np.ones_like(x), x])
    off = np.zeros_like(x) if offset is None else offset
    if family == "poisson":
        b = np.array([np.log(max(y.sum(), 1e-12) / np.exp(off).sum()), 0.0])
    else:
        q0 = np.clip(y.sum() / n.sum(), 1e-9, 1 - 1e-9); b = np.array([np.log(-np.log(1 - q0)), 0.0])
    for _ in range(max_iter):
        eta = off + X @ b
        if family == "poisson":
            mu = np.exp(eta); w = mu; z = eta - off + (y - mu) / mu
        else:
            ee = np.exp(np.clip(eta, -30, 3)); q = np.clip(1 - np.exp(-ee), 1e-12, 1 - 1e-12)
            dq = ee * np.exp(-ee); w = n * dq ** 2 / (q * (1 - q)); z = eta + (y / n - q) / np.maximum(dq, 1e-300)
        try:
            b_new = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * z))
        except np.linalg.LinAlgError:
            return np.nan
        if np.max(np.abs(b_new - b)) < tol:
            return b_new[1]
        b = b_new
    return np.nan

# ============================ tests ============================
TESTS = [  # (omic, class, group, role)
    ("mut", "trunc", "TSG", "driver"), ("mut", "mis", "TSG", "driver"), ("mut", "mis", "OG", "driver"),
    ("mut", "trunc", "OG", "driver"), ("mut", "syn", "TSG", "neg_control"), ("mut", "syn", "OG", "neg_control"),
    ("cna", "del", "TSG", "driver"), ("cna", "ampl", "OG", "driver"), ("cna", "ampl", "TSG", "driver"),
    ("cna", "del", "OG", "driver"), ("cna", "del", "fragile", "supply_control"), ("cna", "ampl", "fragile", "supply_control")]

mut_burden = E.groupby("COSMIC_SAMPLE_ID").size()
mut_patients = mut_burden.index.to_numpy()
cna_burden = {t: CH[t].groupby("sample").size().reindex(PATIENTS_CNA).fillna(0) / len(D) for t in CH}
pat_rows = [pd.DataFrame({"patient": mut_patients, "omic": "mut", "burden": mut_burden.to_numpy()})]
for t in CH:
    pat_rows.append(pd.DataFrame({"patient": PATIENTS_CNA, "omic": f"cna_{t}", "burden": cna_burden[t].to_numpy()}))
pd.concat(pat_rows).to_csv(f"{OUT}/patients.tsv", sep="\t", index=False)
SITES = D.sites_syn.fillna(0).to_numpy(float)

def setup(omic, cls):
    """patients, LOCO log burden (patients x chr), function mask -> (Y, N_or_exposure) matrices, family.
    Mutations: burden = all syn/mis/trunc events; exposure of a group on chromosome c = synonymous sites of its coding
    bins on c (offset; it only rescales chromosomes, the slope is the quantity of interest).
    CNAs: burden = fraction of bins hit by that type; N = number of group bins on c."""
    if omic == "mut":
        pats = mut_patients
        LB = loco_log_burden(E, "COSMIC_SAMPLE_ID", pats, per_bin=False)
        ev = E[E.cls == cls]
        def cnt(m):
            m = m & coding
            Y = per_patient_chr(ev[m[ev.pos_bin.to_numpy()]], "COSMIC_SAMPLE_ID", pats)
            expo = np.bincount(CHR_OF_BIN[m], weights=SITES[m], minlength=N_CHR)
            return Y, np.broadcast_to(expo, Y.shape)
        return pats, LB, cnt, "poisson"
    pats = PATIENTS_CNA
    LB = loco_log_burden(CH[cls], "sample", pats, per_bin=True)
    def cnt(m):
        Y = per_patient_chr(CH[cls][m[CH[cls].pos_bin.to_numpy()]], "sample", pats)
        nb = np.bincount(CHR_OF_BIN[m], minlength=N_CHR).astype(float)
        return Y, np.broadcast_to(nb, Y.shape)
    return pats, LB, cnt, "cloglog"

def fit_rows(r, LB, Y, N, fam):
    """slope on the patient x chromosome rows of patients r (with repeats), rows with N > 0 and finite burden."""
    lb, y, n = LB[r].ravel(), Y[r].ravel(), N[r].ravel()
    ok = np.isfinite(lb) & (n > 0)
    if fam == "poisson":
        return fit_slope(lb[ok], y[ok], family="poisson", offset=np.log(n[ok]))
    return fit_slope(lb[ok], y[ok], n[ok], family="cloglog")

rows, quint_rows = [], []
for omic, cls, grp, role in TESTS:
    pats, LB, cnt, fam = setup(omic, cls)
    n_rows_na = int((~np.isfinite(LB)).sum())
    Yg, Ng = cnt(GROUP_BINS[grp]); Yr, Nr = cnt(other)
    allp = np.arange(len(pats))
    bg, br = fit_rows(allp, LB, Yg, Ng, fam), fit_rows(allp, LB, Yr, Nr, fam)
    boot = np.empty(N_BOOT)
    for i in range(N_BOOT):
        r = rng.integers(0, len(pats), len(pats))
        boot[i] = fit_rows(r, LB, Yg, Ng, fam) - fit_rows(r, LB, Yr, Nr, fam)
    good = boot[np.isfinite(boot)]
    # null: random non-driver gene sets with the same number of genes (driver groups only)
    null = np.array([])
    if role == "driver":
        k = len(DRV[grp]); null = np.empty(N_NULL)
        for j in range(N_NULL):
            Yn, Nn = cnt(bins_of(rng.choice(NULL_GENES, k, replace=False)))
            null[j] = fit_rows(allp, LB, Yn, Nn, fam) - br
        null = null[np.isfinite(null)]
    delta = bg - br
    p_null = np.nan if len(null) == 0 else (1 + np.sum(np.abs(null - null.mean()) >= abs(delta - null.mean()))) / (1 + len(null))
    rows.append(dict(omic=omic, cls=cls, group=grp, role=role, n_patients=len(pats), n_rows_burden_zero=n_rows_na,
                     events_group=int(Yg.sum()), events_ref=int(Yr.sum()), slope_group=bg, slope_ref=br, delta=delta,
                     ci_low=np.quantile(good, 0.025), ci_high=np.quantile(good, 0.975), se_boot=good.std(ddof=1),
                     n_boot_failed=N_BOOT - len(good), null_mean=null.mean() if len(null) else np.nan,
                     null_sd=null.std(ddof=1) if len(null) > 1 else np.nan, p_null=p_null))
    log(f"{omic} {cls} {grp}: slope group {bg:.3f}, ref {br:.3f}, delta {delta:+.3f} "
        f"[{np.quantile(good, 0.025):+.3f}, {np.quantile(good, 0.975):+.3f}]"
        + (f", null {null.mean():+.3f} +- {null.std(ddof=1):.3f}, p_null {p_null:.3f}" if len(null) else "")
        + (f" ({n_rows_na} patient x chromosome rows with burden 0 left out)" if n_rows_na else ""))
    # quintiles of the LOCO burden over patient x chromosome rows: rate in group / rate in ref (descriptive, plot)
    lb = LB.ravel(); ok = np.isfinite(lb)
    qcut = np.full(len(lb), -1); qcut[ok] = pd.qcut(lb[ok], 5, labels=False, duplicates="drop")
    yg, ng, yr, nr = Yg.ravel(), Ng.ravel(), Yr.ravel(), Nr.ravel()
    for q in range(5):
        s = qcut == q
        if not s.any(): continue
        rg = yg[s].sum() / ng[s].sum() if ng[s].sum() > 0 else np.nan
        rr = yr[s].sum() / nr[s].sum() if nr[s].sum() > 0 else np.nan
        quint_rows.append(dict(omic=omic, cls=cls, group=grp, quintile=q + 1, median_burden=float(np.exp(np.median(lb[s]))),
                               n_rows=int(s.sum()), events_group=int(yg[s].sum()), rate_group=rg, rate_ref=rr,
                               ratio=rg / rr if rr > 0 else np.nan))

S = pd.DataFrame(rows); S.to_csv(f"{OUT}/slopes.tsv", sep="\t", index=False)
Q = pd.DataFrame(quint_rows); Q.to_csv(f"{OUT}/quintiles.tsv", sep="\t", index=False)

# ============================ figure ============================
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for ax, omic, xlab in [(axes[0], "mut", "patient burden on other chromosomes (SNV events)"), (axes[1], "cna", "patient burden on other chromosomes (fraction of bins)")]:
    for (cls, grp), g in Q[Q.omic == omic].groupby(["cls", "group"]):
        g = g.sort_values("quintile")
        r = S[(S.omic == omic) & (S.cls == cls) & (S.group == grp)].iloc[0]
        ls = "--" if r.role != "driver" else "-"
        y = np.log2(g.ratio / g.ratio.iloc[0])
        ax.plot(g.median_burden, y, ls, marker="o", label=f"{cls} {grp} (delta {r.delta:+.2f})")
    ax.axhline(0, color="grey", lw=0.8); ax.set_xscale("log")
    ax.set_xlabel(f"{xlab}, median per quintile of patient x chromosome rows"); ax.set_ylabel("log2 (rate in group / rate in other bins), vs lowest quintile")
    ax.set_title(f"{COHORT} 20 kb - {'mutations' if omic == 'mut' else 'CNAs'}"); ax.legend(fontsize=7)
fig.text(0.5, 0.005, "flat = scales with burden like other bins (supply-like); falling = burden-insensitive component "
         "(selection-like); dashed = controls", ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f"{OUT}/burden_scaling.png", dpi=150)
open(f"{OUT}/log.txt", "w").write("\n".join(LOG) + "\n")
log(f"written {OUT}/slopes.tsv, quintiles.tsv, patients.tsv, burden_scaling.png")
