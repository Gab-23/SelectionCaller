# BURNER (23/12/2026, Gab: "the atac layer is inflated by cell type composition. check this").
# DIAGNOSTIC ONLY - it does not write any pipeline input and changes no definition.
#
# Question: are the atac_close / atac_open calls produced by the benign reference arm containing
# basal progenitor cells that the tumour arm (annotated "Tumor") does not contain?
#
# Method: the per-pair log2 fold change d[s,b] is computed from the same 20 kb count matrices the
# pipeline uses, and kept PER SAMPLE instead of summed. That quantity is what the result below rests
# on, and it does not depend on how events are called.
#
# CORRECTION (23/12/2026): the event-calling code here was copied from burners/sc_bin_events.py, which
# turned out to be a SUPERSEDED draft - a raw binomial with no TMM, no GC offset and no dispersion
# model, so it calls ~27% of bin-pair tests significant against the pipeline's 2.6%. The real generator
# is atac_06_pair_events.R (edgeR). sc_bin_events.py has been deleted. Consequence: the n_close /
# n_open columns written here are NOT the pipeline's and must not be compared with bin_events.tsv
# (bin 10_890: 13 here, 8 in the pipeline). The rho results are unaffected.
#
# Then, per bin, across the 14 pairs:   Spearman( d[s,b] , basal_fraction[s] )
# basal_fraction[s] = Basal progenitor / all epithelial cells, from barcodes/<s>.groups.tsv.
# Closing is d < 0, so a composition artefact predicts a NEGATIVE correlation: the more basal cells
# in the reference, the more the bin appears to close.
#
# Outputs (to /hpcnfs/scratch/MS/ieo7429/pseudobulk/basal_check/):
#   per_bin_called.tsv   - the called bins, their per-pair d, event flags and the correlation
#   genomewide_rho.tsv   - the same correlation for every bin, as the null distribution
#   log.txt
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np, pandas as pd
from scipy import stats

FDR = 0.05
PB  = "/hpcnfs/scratch/MS/ieo7429/pseudobulk"
MAT = f"{PB}/matrices"
FM  = ("/hpcnfs/scratch/MS/ieo7429/SelectionCaller/data/feature_matrix/"
       "hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_bulk_BRCA_female_50_0.2"
       "_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
NORMALS = ["HT110B1-M1", "HT384B1-M1"]
OUT = f"{PB}/basal_check"
os.makedirs(OUT, exist_ok=True)
log = open(f"{OUT}/log.txt", "w")
def say(m):
    print(m); log.write(m + "\n"); log.flush()

# ---------------------------------------------------------------- counts, exactly as sc_bin_events
E20 = pd.read_csv(f"{MAT}/epithelial_counts_20kb_min50.tsv.gz", sep="\t", index_col=0)
T20 = pd.read_csv(f"{MAT}/tumor_counts_20kb_min50.tsv.gz",      sep="\t", index_col=0)
paired = [s for s in E20.columns if s in T20.columns and s not in NORMALS]
say(f"paired samples: {len(paired)}")

chrom = [b.rsplit("_", 1)[0] for b in E20.index]
fine  = [int(b.rsplit("_", 1)[1]) for b in E20.index]
key   = pd.Index([f"{c}_{(i-1)//5+1}" for c, i in zip(chrom, fine)])
T = T20[paired].groupby(key).sum()
E = E20[paired].groupby(key).sum()
say(f"100 kb bins: {len(T):,}")

cna = pd.read_csv(FM, sep="\t", usecols=["binID", "ampl.frequency", "del.frequency"])
cna = cna.set_index("binID").reindex(T.index)
have_cna = cna.notna().all(axis=1).values
say(f"bins with CNA frequencies: {have_cna.sum():,}")

# ---------------------------------------------------------------- basal fraction per pair
rows = []
for s in paired:
    g = pd.read_csv(f"{PB}/barcodes/{s}.groups.tsv", sep="\t")
    ep = g[g["group"] == "epithelial"]
    tot = ep["Freq"].sum()
    basal = ep.loc[ep["cell_type"].str.contains("Basal", case=False, na=False), "Freq"].sum()
    rows.append({"sample": s, "epi_n": int(tot), "basal_n": int(basal),
                 "basal_frac": basal / tot if tot else np.nan})
comp = pd.DataFrame(rows).set_index("sample").loc[paired]
say("\nbasal fraction of the benign arm per pair:")
say(comp.to_string())

# ---------------------------------------------------------------- per-pair d and events (verbatim)
def bh(p):
    p = np.asarray(p, float); m = np.isfinite(p); q = np.full(len(p), np.nan)
    pv = p[m]; n = len(pv); o = np.argsort(pv); qq = np.empty(n)
    qq[o] = np.clip(np.minimum.accumulate((pv[o] * n / np.arange(1, n + 1))[::-1])[::-1], 0, 1)
    q[m] = qq; return q

def two_sided_binom(k, n, p0):
    k = k.astype(np.int64); n = n.astype(np.int64)
    return np.clip(2 * np.minimum(stats.binom.cdf(k, n, p0), stats.binom.sf(k - 1, n, p0)), 0, 1)

nb = len(T)
D      = pd.DataFrame(np.nan, index=T.index, columns=paired)   # per-pair log2FC
OPEN   = pd.DataFrame(0, index=T.index, columns=paired)
CLOSE  = pd.DataFrame(0, index=T.index, columns=paired)

for s in paired:
    t = T[s].values.astype(float); e = E[s].values.astype(float)
    NT, NE = t.sum(), e.sum()
    n = t + e
    p0 = np.full(nb, NT / (NT + NE))
    ok = (n > 0) & have_cna
    d = np.full(nb, np.nan)
    d[ok] = np.log2(((t[ok] / NT) + 1e-12) / ((e[ok] / NE) + 1e-12))
    fit_ok = ok & np.isfinite(d)
    X = np.column_stack([np.ones(fit_ok.sum()),
                         cna["ampl.frequency"].values[fit_ok],
                         cna["del.frequency"].values[fit_ok]])
    beta, *_ = np.linalg.lstsq(X, d[fit_ok], rcond=None)
    Xa = np.column_stack([np.ones(nb),
                          np.nan_to_num(cna["ampl.frequency"].values),
                          np.nan_to_num(cna["del.frequency"].values)])
    f = Xa @ beta
    odds = (p0 / (1 - p0)) * np.power(2.0, f)
    p0 = np.clip(odds / (1 + odds), 1e-6, 1 - 1e-6)
    valid = n > 0
    p = np.full(nb, np.nan)
    p[valid] = two_sided_binom(t[valid], n[valid], p0[valid])
    q = bh(p)
    sig = np.nan_to_num(q, nan=1.0) < FDR
    frac = np.divide(t, n, out=np.full(nb, np.nan), where=n > 0)
    D[s] = d
    OPEN[s]  = (sig & (frac > p0)).astype(int)
    CLOSE[s] = (sig & (frac < p0)).astype(int)
say(f"\nreproduced events: open {int(OPEN.values.sum()):,}  close {int(CLOSE.values.sum()):,}")

# ---------------------------------------------------------------- correlation with basal fraction
bf = comp["basal_frac"].values
def rho_row(v):
    m = np.isfinite(v)
    if m.sum() < 6 or np.std(v[m]) == 0:
        return np.nan, np.nan
    r, p = stats.spearmanr(v[m], bf[m])
    return r, p

Dv = D.values
rho = np.full(nb, np.nan); pv = np.full(nb, np.nan)
for i in range(nb):
    rho[i], pv[i] = rho_row(Dv[i])

gw = pd.DataFrame({"binID": T.index, "rho_basal": rho, "p_basal": pv,
                   "n_close": CLOSE.sum(axis=1).values, "n_open": OPEN.sum(axis=1).values})
gw.to_csv(f"{OUT}/genomewide_rho.tsv", sep="\t", index=False)

called = gw[(gw["n_close"] > 0) | (gw["n_open"] > 0)].copy()
say(f"\nbins with >=1 event: {len(called):,}")

# the bins the selection test actually called (q<0.1), from the layer output
sel = pd.read_csv(f"{PB}/root_corrected/analyses/v4/BRCA/100000bp/atac_layers_signal/"
                  "selection/atac_test_genes.tsv.gz", sep="\t")
sel["binID"] = sel["chr"].astype(str) + "_" + sel["idx"].astype(str)
hit = sel[(sel["q_excess_atac_close"] < 0.1) | (sel["q_excess_atac_open"] < 0.1)]
hit_bins = sorted(set(hit["binID"]))
say(f"bins called by the selection test (q<0.1): {len(hit_bins)}")

g2 = hit.groupby("binID")["gene"].apply(lambda x: ",".join(sorted(x))).to_dict()
res = gw[gw["binID"].isin(hit_bins)].copy()
res["genes"] = res["binID"].map(g2)
res["layer"] = np.where(res["n_close"] >= res["n_open"], "close", "open")
for s in paired:
    res[f"d_{s}"] = D.loc[res["binID"], s].values
res = res.sort_values("rho_basal")
res.to_csv(f"{OUT}/per_bin_called.tsv", sep="\t", index=False)

say("\n=== called bins, correlation of per-pair log2FC with the basal fraction ===")
say("(negative rho = closes more in basal-rich references = composition artefact)")
say(res[["binID", "genes", "layer", "n_close", "n_open", "rho_basal", "p_basal"]].to_string(index=False))

bg = gw["rho_basal"].dropna()
say(f"\ngenome-wide rho: median {bg.median():.3f}  "
    f"[5th {bg.quantile(.05):.3f}, 95th {bg.quantile(.95):.3f}]  n={len(bg):,}")
r_called = res["rho_basal"].dropna()
say(f"called bins rho: median {r_called.median():.3f}  n={len(r_called)}")
if len(r_called) > 2:
    u, pu = stats.mannwhitneyu(r_called, bg, alternative="two-sided")
    say(f"Mann-Whitney called vs genome-wide: p = {pu:.4g}")
say(f"\nwritten {OUT}/per_bin_called.tsv and {OUT}/genomewide_rho.tsv")
log.close()
