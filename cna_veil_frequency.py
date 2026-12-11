#!/usr/bin/env python
"""
BURNER (11/12/2026, Gab) - CNA "VEIL": weighted frequency per 20 kb bin, where every CNA segment is redistributed over
its bins with spikes on the genes it covers instead of being a flat line (design of 10/12/2026).

For a segment s (one patient, one type) covering bins i0..i1 (>= 1 bp overlap, as the pipeline):
  genes of s   ampl: genes FULLY inside the segment; del: genes with ANY overlap (protein-coding GENCODE v45 genes that
               have a prior)
  weight of bin b in s   w_s(b) = sum over the genes g of s of  prior_g x exp(-d(b, g) / lambda)
               d(b, g) = bp distance between bin b and gene g (0 when they overlap); the kernel is cut at 5 lambda
               (exp(-5) < 1%)
  normalised   w_s(b) / sum over the bins of s of w_s(b): every segment still counts 1 in total, only its shape changes
  segments covering no gene: kept as a flat line (1 / number of bins on each bin; counted in the log)
Weighted frequency of bin b = sum over all segments of their normalised weight on b / patients in the GDC manifest.
Raw frequency of bin b      = distinct patients with a segment touching b / patients (pipeline definition).
prior_g: --prior_source
  joint_D       (default) prior_D of joint_cells_S.py: P(selected) from the gene's S features (logistic, ridge), fitted
                by EM on the latest mutation model (null vs selected, no nuisance group; syn + mis + trunc with a shared
                gene rate), leave-one-chromosome-out. ONE prior per gene: the same for ampl and del.
  joint_B       prior_B of joint_cells_S.py: as joint_D but WITHOUT synonymous counts in the likelihood (missense +
                truncating only). NOTE (11/12/2026): added; no neutral reference in the equation (Gab), as for CNAs.
  three_groups  prior_sel_S of three_groups_S.py (null / nuisance / selected; superseded), ampl <- "mis", del <- "trunc".
  NOTE (11/12/2026): joint_D added and made the default; the first runs used three_groups by mistake (superseded model).
Prior per bin (for plotting): the largest prior among the genes overlapping the bin (0 = no gene).

Computation: the double sum is reorganised per gene. For a gene g, c_g(b) = sum of 1 / Z_s over the segments s that
cover g and contain bin b (Z_s = normaliser of s); the weighted frequency is sum_g kernel_g(b) x c_g(b). c_g is built
with range additions over each gene's kernel window, Z_s with prefix sums of the kernel: no loop over segments.

Inputs  (repository root on the cluster; --base changes it, e.g. a toy folder)
  resources/GDC/CNAs/{ampl,del}/<GDC>_50_0.2.bed, resources/GDC/CNAs/<GDC>_manifest,
  resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed,
  resources/reference_data/gencode/PC/v45_gene.sorted.bed,
  analyses/v4/<C>/20000bp/s_score_drivers_Obg/joint_cells_genes.tsv (joint_D) or three_groups_sd1_genes.tsv
Outputs analyses/v4/<C>/20000bp/cna_veil_frequency_<prior_source>/
  <type>_veil_frequency.tsv.gz  binID, chr, start, end, raw_freq, prior_bin, wfreq_lam<L> for every lambda
  veil_frequency.png            per type: raw frequency and weighted frequency (one row per lambda), prior on top
Usage   python cna_veil_frequency.py --cohort BRCA [--lambdas 50000,200000,1000000] [--prior_source joint_D]   (repository root, pilot env)
"""
import argparse, os, sys
for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[_v] = "1"
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

GDC = {"BRCA": "BRCA_female", "LUAD": "LUAD_ALL"}
FILTERS = "50_0.2"
TARGET_OF_TYPE = {"ampl": "mis", "del": "trunc"}
KERNEL_CUT = 5            # kernel cut at KERNEL_CUT x lambda
BIN = 20000
GREY, BLUE, TEXT, TEXT2 = "#b3b3b3", "#257de0", "#191919", "#666666"


def chrom_key(c):
    c = c.replace("chr", "")
    return int(c) if c.isdigit() else 100


# ---------------------------------------------------------------- inputs
def load_universe(base, cohort, typ, chroms, prior_source):
    """Genes with a prior and a unique protein-coding GENCODE coordinate on the same chromosome. The prior is kept in
    the column prior_sel_S whatever its source (NOTE 11/12/2026: joint_D source added)."""
    d = f"{base}/analyses/v4/{cohort}/20000bp/s_score_drivers_Obg"
    if prior_source in ("joint_D", "joint_B"):
        col = "prior_" + prior_source[-1]
        T = pd.read_csv(f"{d}/joint_cells_genes.tsv", sep="\t", usecols=["gene", "chr", col], dtype={"chr": str})
        T = T.rename(columns={col: "prior_sel_S"})
    else:
        T = pd.read_csv(f"{d}/three_groups_sd1_genes.tsv", sep="\t", usecols=["gene", "target", "chr", "prior_sel_S"],
                        dtype={"chr": str})
        T = T[T["target"] == TARGET_OF_TYPE[typ]]
    n0 = len(T)
    T = T[T["prior_sel_S"].notna()]
    if T["gene"].duplicated().any():
        sys.exit(f"ERROR: duplicated genes in the {prior_source} prior table of {cohort}")
    if len(T) < n0:
        print(f"   {typ}: {n0 - len(T)} genes without a prior removed", flush=True)
    f_genes = f"{base}/resources/reference_data/gencode/PC/v45_gene.sorted.bed"
    G = pd.read_csv(f_genes, sep="\t", header=None, usecols=[0, 1, 2, 4, 5], names=["chr", "start", "end", "gene", "type"])
    G = G[(G["type"] == "protein_coding") & G["chr"].isin(chroms)].copy()
    G["chr_short"] = G["chr"].str.replace("chr", "", regex=False)
    M = T.merge(G, left_on=["gene", "chr"], right_on=["gene", "chr_short"], suffixes=("_t", ""))
    dup = M["gene"][M["gene"].duplicated(keep=False)].unique()
    M = M[~M["gene"].isin(dup)]
    print(f"   {typ}: prior genes {len(T)}; with a unique GENCODE PC coordinate {len(M)} "
          f"({len(T) - len(M)} removed, of which {len(dup)} with several records on the chromosome)", flush=True)
    return M[["gene", "chr", "start", "end", "prior_sel_S"]].sort_values(["chr", "start"]).reset_index(drop=True)


def bins_layout(bins):
    first, last = {}, {}
    for c, idx in bins.groupby("chr").indices.items():
        if not np.all(np.diff(idx) == 1):
            sys.exit(f"ERROR: bins of {c} are not contiguous in the backbone: it must be sorted")
        first[c], last[c] = idx[0], idx[-1]
    return first, last


def bin_range(bins, first, c, start, end):
    """Global indices [i0, i1] of the bins of chromosome c overlapping [start, end) by >= 1 bp (i0 > i1: none)."""
    s = bins["start"].to_numpy()[first[c]: first[c] + (bins["chr"] == c).sum()]
    e = bins["end"].to_numpy()[first[c]: first[c] + len(s)]
    i0 = np.searchsorted(e, start, side="right")
    i1 = np.searchsorted(s, end, side="left") - 1
    return first[c] + i0, first[c] + i1


def covered_pairs(seg, U, rule):
    """(segment index, gene index) pairs: rule 'full' = gene inside the segment, 'any' = >= 1 bp overlap."""
    ps, pg = [], []
    for c, rows in seg.groupby("chr").indices.items():
        sub = U[U["chr"] == c]
        if sub.empty:
            continue
        g_start, g_end, g_idx = sub["start"].to_numpy(), sub["end"].to_numpy(), sub.index.to_numpy()
        max_len = int((g_end - g_start).max())
        s, e = seg["start"].to_numpy()[rows], seg["end"].to_numpy()[rows]
        lo = np.searchsorted(g_start, s if rule == "full" else s - max_len, side="left")
        hi = np.searchsorted(g_start, e, side="left")
        n = np.clip(hi - lo, 0, None)
        if n.sum() == 0:
            continue
        seg_rep = np.repeat(rows, n)
        cand = np.repeat(lo, n) + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
        keep = g_end[cand] <= np.repeat(e, n) if rule == "full" else g_end[cand] > np.repeat(s, n)
        ps.append(seg_rep[keep]); pg.append(g_idx[cand[keep]])
    if not ps:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    return np.concatenate(ps), np.concatenate(pg)


# ---------------------------------------------------------------- veil
def gene_kernels(U, bins, first, last, lam):
    """Per gene: global index of its first window bin, window length, kernel values (genes x max window, 0-padded)."""
    W = int(np.ceil(KERNEL_CUT * lam / BIN)) + 1     # +1: a gene starting on a bin edge reaches one more bin
    b_start, b_end = bins["start"].to_numpy(), bins["end"].to_numpy()
    lo = np.empty(len(U), np.int64); hi = np.empty(len(U), np.int64)
    for c, idx in U.groupby("chr").indices.items():
        a, b = bin_range(bins, first, c, U["start"].to_numpy()[idx], U["end"].to_numpy()[idx])
        # a gene in a backbone gap touches no bin: its window starts at the nearest bins
        a = np.minimum(a, last[c]); b = np.maximum(b, first[c])
        lo[idx] = np.maximum(np.minimum(a, b) - W, first[c])
        hi[idx] = np.minimum(np.maximum(a, b) + W, last[c])
    length = hi - lo + 1
    K = np.zeros((len(U), int(length.max())))
    offs = np.arange(K.shape[1])
    gb = lo[:, None] + offs[None, :]                                  # global bin of every window cell
    valid = offs[None, :] < length[:, None]
    gb = np.where(valid, gb, 0)
    d = np.maximum.reduce([np.zeros_like(gb, dtype=np.int64),
                           U["start"].to_numpy()[:, None] - b_end[gb],
                           b_start[gb] - U["end"].to_numpy()[:, None]])
    K = np.where(valid, U["prior_sel_S"].to_numpy()[:, None] * np.exp(-d / lam), 0.0)
    K[valid & (d > KERNEL_CUT * lam)] = 0.0
    return lo, length, K


def veil_frequency(seg, ps, pg, U, K_lo, K_len, K, n_bins, n_patients):
    """Weighted frequency per bin (see header)."""
    i0, i1 = seg["i0"].to_numpy(), seg["i1"].to_numpy()
    cumK = np.concatenate([np.zeros((K.shape[0], 1)), np.cumsum(K, axis=1)], axis=1)
    # local range of each (segment, gene) pair inside the gene's kernel window
    a = np.clip(i0[ps] - K_lo[pg], 0, K_len[pg])
    b = np.clip(i1[ps] - K_lo[pg] + 1, 0, K_len[pg])
    part = cumK[pg, b] - cumK[pg, a]
    Z = np.bincount(ps, weights=part, minlength=len(seg))
    covered = np.bincount(ps, minlength=len(seg)) > 0
    if np.any(covered & (Z <= 0)):
        sys.exit("ERROR: a segment covering genes has zero total weight: check the kernel windows")
    # c_g: 1 / Z_s added on the local range of every pair (difference array, genes x window)
    C = np.zeros((K.shape[0], K.shape[1] + 1))
    inv = 1.0 / Z[ps]
    np.add.at(C, (pg, a), inv)
    np.add.at(C, (pg, b), -inv)
    C = np.cumsum(C, axis=1)[:, :-1]
    contrib = K * C
    freq = np.zeros(n_bins)
    rows, cols = np.nonzero(contrib)
    np.add.at(freq, K_lo[rows] + cols, contrib[rows, cols])
    # segments covering no gene: flat line, 1 / bins on each of their bins
    flat = np.where(~covered & (i1 >= i0))[0]
    diff = np.zeros(n_bins + 1)
    np.add.at(diff, i0[flat], 1.0 / (i1[flat] - i0[flat] + 1))
    np.add.at(diff, i1[flat] + 1, -1.0 / (i1[flat] - i0[flat] + 1))
    freq += np.cumsum(diff)[:n_bins]
    n_used = int((i1 >= i0).sum())
    if not np.isclose(freq.sum(), n_used):
        sys.exit(f"ERROR: total weight {freq.sum():.4f} differs from the number of segments with bins {n_used}")
    return freq / n_patients, int(covered.sum()), len(flat)


def raw_frequency(seg, n_bins, n_patients):
    """Distinct patients per bin / patients: intervals merged within patient (as cna_decoy_frequency.py)."""
    keep = seg["i0"] <= seg["i1"]
    pid = pd.factorize(seg["sample"])[0][keep.to_numpy()]
    s = seg["i0"].to_numpy()[keep] + pid * (n_bins + 2)
    e = seg["i1"].to_numpy()[keep] + pid * (n_bins + 2)
    o = np.lexsort((e, s)); s, e = s[o], e[o]
    run_end = np.maximum.accumulate(e)
    new = np.ones(len(s), bool); new[1:] = s[1:] > run_end[:-1]
    grp = np.cumsum(new) - 1
    ms = s[new]; me = np.zeros(grp[-1] + 1, np.int64); np.maximum.at(me, grp, e)
    p = ms // (n_bins + 2); ms, me = ms - p * (n_bins + 2), me - p * (n_bins + 2)
    diff = np.zeros(n_bins + 1); np.add.at(diff, ms, 1); np.add.at(diff, me + 1, -1)
    return np.cumsum(diff)[:n_bins] / n_patients


def prior_per_bin(U, bins, first, n_bins):
    pb = np.zeros(n_bins)
    for c, idx in U.groupby("chr").indices.items():
        a, b = bin_range(bins, first, c, U["start"].to_numpy()[idx], U["end"].to_numpy()[idx])
        for lo_, hi_, p in zip(a, b, U["prior_sel_S"].to_numpy()[idx]):
            if hi_ >= lo_:
                pb[lo_:hi_ + 1] = np.maximum(pb[lo_:hi_ + 1], p)
    return pb


# ---------------------------------------------------------------- plot
def plot(results, bins, cohort, lams, out_png, prior_source):
    order = np.argsort(bins["chr"].map(chrom_key).to_numpy(), kind="stable")
    chr_sorted = bins["chr"].to_numpy()[order]
    x = np.arange(len(order))
    bounds = [(np.where(chr_sorted == c)[0].min(), np.where(chr_sorted == c)[0].max(), c)
              for c in dict.fromkeys(chr_sorted)]
    rows = []
    for typ in results:
        rows.append((typ, "raw_freq", "raw frequency"))
        rows += [(typ, f"wfreq_lam{int(l)}", f"weighted, lambda {int(l) // 1000} kb") for l in lams]
    fig, axes = plt.subplots(len(rows), 1, figsize=(16, 2.3 * len(rows)), sharex=True)
    for ax, (typ, col, name) in zip(axes, rows):
        R = results[typ]
        y = R[col].to_numpy()[order]; pr = R["prior_bin"].to_numpy()[order]
        for k, (i0, i1, c) in enumerate(bounds):
            if k % 2:
                ax.axvspan(i0, i1, color="#f2f2f2", lw=0, zorder=0)
        ax.fill_between(x, y, step="mid", color=GREY, lw=0, zorder=1)
        ax.set_ylim(0, y.max() * 1.1)
        ax.set_ylabel(f"{typ}\n{name}", fontsize=8, color=TEXT)
        ax2 = ax.twinx()
        ax2.plot(x, pr, color=BLUE, lw=0.5, zorder=2)
        ax2.set_ylim(0, pr.max() * 1.1)
        ax2.set_ylabel(f"prior ({prior_source[-1]})" if prior_source.startswith("joint") else f"prior ({TARGET_OF_TYPE[typ]})", fontsize=8,
                       color=BLUE)
        for a in (ax, ax2):
            a.tick_params(labelsize=7, colors=TEXT2); a.spines["top"].set_visible(False)
    axes[-1].set_xticks([(i0 + i1) / 2 for i0, i1, _ in bounds])
    axes[-1].set_xticklabels([c.replace("chr", "") for *_, c in bounds], fontsize=7)
    axes[-1].set_xlabel("20 kb bins in genome order (chromosome)", fontsize=9, color=TEXT)
    fig.suptitle(f"{cohort}: CNA frequency per bin (grey, left axis) with the gene prior on top (blue, right axis); "
                 f"raw = flat segments, weighted = segments redistributed on gene spikes (height = prior)",
                 fontsize=10, color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=sorted(GDC))
    ap.add_argument("--lambdas", default="50000,200000,1000000")
    ap.add_argument("--base", default=".")
    ap.add_argument("--prior_source", default="joint_D", choices=["joint_D", "joint_B", "three_groups"])
    args = ap.parse_args()
    lams = [float(x) for x in args.lambdas.split(",")]
    base, cohort, g = args.base, args.cohort, GDC[args.cohort]
    out = f"{base}/analyses/v4/{cohort}/20000bp/cna_veil_frequency_{args.prior_source}"
    os.makedirs(out, exist_ok=True)

    bins = pd.read_csv(f"{base}/resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed", sep="\t",
                       header=None, usecols=[0, 1, 2, 3], names=["chr", "start", "end", "binID"])
    first, last = bins_layout(bins)
    n_bins = len(bins)
    n_patients = sum(1 for _ in open(f"{base}/resources/GDC/CNAs/{g}_manifest")) - 1
    print(f"{cohort}: {n_bins} bins, {n_patients} patients (manifest); lambdas {[int(l) for l in lams]}; prior "
          f"{args.prior_source}", flush=True)

    results = {}
    for typ in ["ampl", "del"]:
        U = load_universe(base, cohort, typ, set(first), args.prior_source)
        seg = pd.read_csv(f"{base}/resources/GDC/CNAs/{typ}/{g}_{FILTERS}.bed", sep="\t", header=None,
                          names=["chr", "start", "end", "num_probes", "segment_mean", "sample"])
        n0 = len(seg)
        seg = seg[seg["chr"].isin(first)].reset_index(drop=True)
        i0 = np.empty(len(seg), np.int64); i1 = np.empty(len(seg), np.int64)
        for c, rows in seg.groupby("chr").indices.items():
            i0[rows], i1[rows] = bin_range(bins, first, c, seg["start"].to_numpy()[rows], seg["end"].to_numpy()[rows])
        seg = seg.assign(i0=i0, i1=i1)
        no_bin = int((i1 < i0).sum())
        print(f"   {typ}: {len(seg)} segments ({n0 - len(seg)} on chromosomes outside the backbone removed; "
              f"{no_bin} touch no backbone bin and are not used)", flush=True)
        ps, pg = covered_pairs(seg, U, "full" if typ == "ampl" else "any")
        R = bins[["binID", "chr", "start", "end"]].copy()
        R["raw_freq"] = raw_frequency(seg, n_bins, n_patients)
        R["prior_bin"] = prior_per_bin(U, bins, first, n_bins)
        for lam in lams:
            K_lo, K_len, K = gene_kernels(U, bins, first, last, lam)
            wf, n_cov, n_flat = veil_frequency(seg, ps, pg, U, K_lo, K_len, K, n_bins, n_patients)
            R[f"wfreq_lam{int(lam)}"] = wf
            print(f"   {typ}: lambda {int(lam)}: segments with genes {n_cov}, without genes (flat line) {n_flat}; "
                  f"weighted frequency max {wf.max():.4f}, raw max {R['raw_freq'].max():.4f}", flush=True)
        R.to_csv(f"{out}/{typ}_veil_frequency.tsv.gz", sep="\t", index=False, float_format="%.6g")
        results[typ] = R
    plot(results, bins, cohort, lams, f"{out}/veil_frequency.png", args.prior_source)
    print(f"written {out}/", flush=True)


if __name__ == "__main__":
    main()
