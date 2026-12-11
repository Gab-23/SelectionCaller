#!/usr/bin/env python
"""
BURNER (11/12/2026, Gab) - CHEAP CHECK OF THE CNA "VEIL": is it worth sharing each CNA event among the genes it covers,
weighted by the mutation-derived gene prior, before implementing the full veil (cna-veil design of 10/12/2026)?

Gene level only: no distance decay (lambda), no O-only model, decoys alone as the expectation.

Per CNA type (ampl, del) and patient segment s, the genes the segment covers:
  ampl  genes FULLY inside the segment (segment start <= gene start and gene end <= segment end)
  del   genes with ANY overlap (>= 1 bp)
Each covered gene g receives a share of the segment, by arm:
  unweighted   1 for every covered gene (no sharing: plain "how often is the gene hit")
  flat         1 / (number of covered genes)                       -> effect of the sharing alone
  prior        prior_g / sum of prior over the covered genes          -> effect of the mutation prior
  floor_qXX    p_g = (1 - eps) * prior_g + eps, then normalised; eps = the XX% quantile of the prior over the gene
               universe (0.5, 0.9, 0.99 by default): softens the winner-takes-all of the raw prior
  prior_g      proxy of the S-box prior: prior_sel_S of three_groups_S.py (leave-one-chromosome-out, so a gene's prior
               is not fitted on its own chromosome's mutations); ampl <- target "mis", del <- target "trunc".
Observed credit of gene g  = sum of its shares over the real segments.
Expected credit of gene g  = the same sum over decoy segments, averaged over the decoy rounds. Decoys: the generator of
  cna_decoy_frequency.py, "genome" version, copied below (same segment scales, same placement). Every segment is moved
  once per round; chromosome- and arm-level decoys cover the backbone extent of the drawn chromosome / arm.
Scores (two rankings, both reported)
  z            (observed - expected) / sd of the credit over the decoy rounds; genes whose decoy credit never varies
               get the smallest positive sd of the arm (floor). The sd matters: with the prior arms a high-prior gene
               takes whole events, so its credit varies much more by chance; a plain observed - expected difference
               ranked those genes first even on decoys (toy null check, 11/12/2026: AP 0.38 vs baseline 0.02).
  log2ratio    log2((observed + 1) / (expected + 1)); pseudocount = one event
Readout: average precision (AP) of each ranking against COSMIC Cancer Gene Census (CGC v103) genes with mutation type
  A (for ampl) or D (for del), for two reference sets (tier 1; tiers 1 + 2) and three subsets of the positives:
  all            every CGC A/D gene of the universe
  IntOGen        CGC A/D genes that are also IntOGen drivers of the cohort (Compendium_Cancer_Genes.tsv, CANCER_TYPE)
  not_IntOGen    CGC A/D genes that are not
  In a subset, the CGC A/D genes outside the subset are removed from the ranking (neither positive nor negative); the
  negatives are always every non-CGC-A/D gene of the universe (IntOGen drivers included). baseline_AP = share of
  positives in the evaluated ranking (the AP of a random ranking).
NULL CHECK: decoy round 0 is treated as if it were the real data (pseudo-real) and scored against rounds 1..N-1: its
  AP should be close to baseline_AP in every arm (no signal from the procedure).
Gene universe: genes of the prior table for the target (mis / trunc) with a protein-coding GENCODE v45 coordinate on a
  backbone chromosome; the same universe for every arm. Every gene lost on the way is counted in the log.

Inputs (cluster, repository root; --base changes the root, e.g. a toy folder)
  resources/GDC/CNAs/{ampl,del}/<GDC>_50_0.2.bed  chr, start, end, num_probes, segment_mean, sample
  resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed, resources/reference_data/centromeres/hg38.bed
  resources/reference_data/gencode/PC/v45_gene.sorted.bed  chr, start, end, gene_id, symbol, type, feature
  resources/COSMIC/cancer_gene_census/Cosmic_CancerGeneCensus_v103_GRCh38.tsv
  resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv
  analyses/v4/<C>/20000bp/s_score_drivers_Obg/three_groups_sd1_genes.tsv  (prior_sel_S; produced locally by
        _from_cluster/three_groups_S.py and copied to the cluster on 11/12/2026)
Outputs analyses/v4/<C>/20000bp/cna_veil_check/
  ap.tsv                 cohort, type, tier, subset, arm, score, data (real / pseudo_real), n_pos, n_ranked, AP,
                         baseline_AP
  <type>_genes.tsv.gz    per gene: coordinates, prior, CGC / IntOGen flags, observed and expected credit and decoy sd
                         per arm
Usage   python cna_veil_check.py --cohort BRCA [--n_rounds 100] [--seed 1] [--base .]
        (repository root, pilot env; single process; sbatch on the cluster)
"""
import argparse, os, sys
for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[_v] = "1"
import numpy as np, pandas as pd
from sklearn.metrics import average_precision_score

GDC = {"BRCA": "BRCA_female", "LUAD": "LUAD_ALL"}
FILTERS = "50_0.2"
TARGET_OF_TYPE = {"ampl": "mis", "del": "trunc"}      # which mutation prior each CNA direction uses
CGC_CODE_OF_TYPE = {"ampl": "A", "del": "D"}
MIN_ARM_COVER = 0.5


# ---------------------------------------------------------------- genome layout (copied from cna_decoy_frequency.py)
class Layout:
    """Backbone bins in one global index (bins of a chromosome are contiguous), chromosome extents and arms."""

    def __init__(self, bins, centromeres, f_backbone):
        self.bins = bins.reset_index(drop=True)
        self.n = len(bins)
        self.chroms = list(dict.fromkeys(bins["chr"]))
        self.first, self.last, self.lo, self.hi = {}, {}, {}, {}
        self.starts, self.ends = {}, {}
        for c in self.chroms:
            idx = np.where(bins["chr"].to_numpy() == c)[0]
            if not np.all(np.diff(idx) == 1):
                sys.exit(f"ERROR: bins of {c} are not contiguous in {f_backbone}: the backbone must be sorted")
            self.first[c], self.last[c] = idx[0], idx[-1]
            self.starts[c] = bins["start"].to_numpy()[idx]
            self.ends[c] = bins["end"].to_numpy()[idx]
            if np.any(np.diff(self.starts[c]) <= 0):
                sys.exit(f"ERROR: bins of {c} are not sorted by start in {f_backbone}")
            self.lo[c], self.hi[c] = int(self.starts[c][0]), int(self.ends[c][-1])
        cen = centromeres.set_index("chr")
        self.arms = []
        for c in self.chroms:
            if c not in cen.index:
                sys.exit(f"ERROR: {c} has no centromere in the centromere file")
            cs, ce = int(cen.loc[c, "start"]), int(cen.loc[c, "end"])
            for arm, mask, length in [("p", self.ends[c] <= cs, cs), ("q", self.starts[c] >= ce, self.hi[c] - ce)]:
                k = np.where(mask)[0]
                cover = len(k) * 20000 / max(length, 1)
                usable = len(k) > 0 and cover >= MIN_ARM_COVER
                if len(k):
                    self.arms.append((f"{c}{arm}", self.first[c] + k[0], self.first[c] + k[-1], usable))
        # NOTE (11/12/2026): global bp coordinates and chromosome of every bin, to turn decoy bin ranges into bp
        self.g_start = self.bins["start"].to_numpy()
        self.g_end = self.bins["end"].to_numpy()
        self.g_chr = self.bins["chr"].to_numpy()

    def bin_range(self, c, start, end):
        i0 = np.searchsorted(self.ends[c], start, side="right")
        i1 = np.searchsorted(self.starts[c], end, side="left") - 1
        return self.first[c] + i0, self.first[c] + i1


def classify(seg, L, whole_frac):
    """Copied from cna_decoy_frequency.py (unchanged): global bin range and scale of each segment."""
    i0 = np.empty(len(seg), np.int64); i1 = np.empty(len(seg), np.int64)
    for c, rows in seg.groupby("chr").groups.items():
        r = np.asarray(rows)
        a, b = L.bin_range(c, seg.loc[r, "start"].to_numpy(), seg.loc[r, "end"].to_numpy())
        i0[r], i1[r] = a, b
    seg = seg.assign(i0=i0, i1=i1)
    n_touch = np.clip(i1 - i0 + 1, 0, None)
    chrom_bins = seg["chr"].map({c: L.last[c] - L.first[c] + 1 for c in L.chroms}).to_numpy()
    scale = np.where(n_touch >= whole_frac * chrom_bins, "chromosome", "focal").astype(object)
    for name, a0, a1, _ in L.arms:
        c = name[:-1]
        on = (seg["chr"].to_numpy() == c) & (scale == "focal")
        cover = np.clip(np.minimum(i1, a1) - np.maximum(i0, a0) + 1, 0, None)
        scale[on & (cover >= whole_frac * (a1 - a0 + 1))] = "arm"
    return seg.assign(scale=scale, length=(seg["end"] - seg["start"]).to_numpy())


def place_decoys_bp(seg, L, rng):
    """One round of "genome" decoys, as place_decoys of cna_decoy_frequency.py (same draws, same order).
    NOTE (11/12/2026): returns bp coordinates (chromosome, start, end) instead of bin ranges, because genes are covered
    in bp: chromosome / arm decoys span the backbone extent of the drawn chromosome / arm, focal decoys keep the length."""
    n = len(seg)
    d_chr = np.empty(n, object); d_start = np.empty(n, np.int64); d_end = np.empty(n, np.int64)
    sc = seg["scale"].to_numpy()
    # chromosome-level: a whole chromosome, uniform
    k = np.where(sc == "chromosome")[0]
    pick = rng.integers(0, len(L.chroms), len(k))
    for j, row in zip(pick, k):
        c = L.chroms[j]
        d_chr[row], d_start[row], d_end[row] = c, L.lo[c], L.hi[c]
    # arm-level: a whole usable arm, uniform
    usable = [(a0, a1) for _, a0, a1, u in L.arms if u]
    k = np.where(sc == "arm")[0]
    pick = rng.integers(0, len(usable), len(k))
    a0s = np.array([usable[j][0] for j in pick], np.int64)
    a1s = np.array([usable[j][1] for j in pick], np.int64)
    if len(k):
        d_chr[k], d_start[k], d_end[k] = L.g_chr[a0s], L.g_start[a0s], L.g_end[a1s]
    # focal: same length, start uniform over every position where the segment fits inside a chromosome's extent
    k = np.where(sc == "focal")[0]
    lengths = seg["length"].to_numpy()[k]
    ext = np.array([L.hi[c] - L.lo[c] for c in L.chroms], np.int64)
    lo = np.array([L.lo[c] for c in L.chroms], np.int64)
    room = np.clip(ext[None, :] - lengths[:, None], 0, None).astype(float)
    if np.any(room.sum(1) == 0):
        sys.exit("ERROR: a focal segment is longer than every chromosome extent: check the scale classification")
    cum = np.cumsum(room, axis=1)
    u = rng.random(len(k)) * cum[:, -1]
    ci = np.minimum((cum <= u[:, None]).sum(1), len(L.chroms) - 1)
    before = np.where(ci > 0, cum[np.arange(len(k)), np.maximum(ci - 1, 0)], 0.0)
    starts = lo[ci] + (u - before).astype(np.int64)
    d_chr[k], d_start[k], d_end[k] = np.array(L.chroms, object)[ci], starts, starts + lengths
    return d_chr, d_start, d_end


# ---------------------------------------------------------------- segment -> covered genes
def covered_pairs(seg_chr, seg_start, seg_end, genes_by_chr, rule):
    """All (segment index, gene index) pairs where the segment covers the gene. BED half-open intervals.
    rule 'full': seg_start <= gene_start and gene_end <= seg_end; rule 'any': gene_start < seg_end and gene_end > seg_start.
    genes_by_chr[c] = (gene starts sorted, gene ends, universe indices, longest gene on c)."""
    seg_list, gene_list = [], []
    seg_chr = np.asarray(seg_chr)
    for c in np.unique(seg_chr):
        if c not in genes_by_chr:
            continue
        g_start, g_end, g_idx, max_len = genes_by_chr[c]
        rows = np.where(seg_chr == c)[0]
        s, e = seg_start[rows], seg_end[rows]
        # candidates: genes starting inside the window [lower bound, segment end)
        lower = s if rule == "full" else s - max_len
        lo = np.searchsorted(g_start, lower, side="left")
        hi = np.searchsorted(g_start, e, side="left")
        n = np.clip(hi - lo, 0, None)
        if n.sum() == 0:
            continue
        seg_rep = np.repeat(rows, n)
        within = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        cand = np.repeat(lo, n) + within
        e_rep = np.repeat(e, n)
        s_rep = np.repeat(s, n)
        if rule == "full":
            keep = g_end[cand] <= e_rep
        else:
            keep = g_end[cand] > s_rep
        seg_list.append(seg_rep[keep])
        gene_list.append(g_idx[cand[keep]])
    if not seg_list:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    return np.concatenate(seg_list), np.concatenate(gene_list)


def credits(pair_seg, pair_gene, n_seg, n_genes, weights):
    """Credit per gene for every arm. weights: arm -> weight per universe gene (None = unweighted, no sharing)."""
    out = {}
    for arm, w in weights.items():
        if w is None:
            out[arm] = np.bincount(pair_gene, minlength=n_genes).astype(float)
            continue
        w_pair = w[pair_gene]
        denom = np.bincount(pair_seg, weights=w_pair, minlength=n_seg)
        share = w_pair / denom[pair_seg]
        out[arm] = np.bincount(pair_gene, weights=share, minlength=n_genes)
    return out


def max_share_summary(pair_seg, pair_gene, n_seg, weights):
    """Median over segments covering >= 2 genes of the largest share in the segment (1/n for flat; near 1 = one
    gene takes the whole event)."""
    n_cov = np.bincount(pair_seg, minlength=n_seg)
    multi = n_cov >= 2
    out = {}
    for arm, w in weights.items():
        if w is None:
            continue
        w_pair = w[pair_gene]
        denom = np.bincount(pair_seg, weights=w_pair, minlength=n_seg)
        share = w_pair / denom[pair_seg]
        mx = np.zeros(n_seg)
        np.maximum.at(mx, pair_seg, share)
        out[arm] = float(np.median(mx[multi])) if multi.any() else np.nan
    return out


# ---------------------------------------------------------------- inputs
def load_genes(base, L):
    f = f"{base}/resources/reference_data/gencode/PC/v45_gene.sorted.bed"
    G = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2, 3, 4, 5],
                    names=["chr", "start", "end", "gene_id", "gene", "gene_type"])
    n0 = len(G)
    G = G[G["gene_type"] == "protein_coding"]
    G = G[G["chr"].isin(L.chroms)].copy()
    G["chr_short"] = G["chr"].str.replace("chr", "", regex=False)
    G["ensg"] = G["gene_id"].str.split(".").str[0]
    print(f"   GENCODE PC genes: {n0} rows, {len(G)} protein-coding on backbone chromosomes", flush=True)
    return G


def load_cgc(base):
    f = f"{base}/resources/COSMIC/cancer_gene_census/Cosmic_CancerGeneCensus_v103_GRCh38.tsv"
    C = pd.read_csv(f, sep="\t", dtype=str)
    for col in ["GENE_SYMBOL", "MUTATION_TYPES", "TIER", "SYNONYMS"]:
        if col not in C.columns:
            sys.exit(f"ERROR: column {col} missing in {f}")
    codes = C["MUTATION_TYPES"].fillna("").str.split(",").apply(lambda xs: {x.strip() for x in xs})
    C["is_A"] = codes.apply(lambda s: "A" in s)
    C["is_D"] = codes.apply(lambda s: "D" in s)
    # ENSG id from SYNONYMS (used when the symbol does not match)
    C["ensg"] = C["SYNONYMS"].fillna("").str.extract(r"(ENSG\d+)", expand=False)
    return C


def load_intogen(base, cohort):
    f = f"{base}/resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv"
    I = pd.read_csv(f, sep="\t", usecols=["SYMBOL", "CANCER_TYPE"])
    s = set(I.loc[I["CANCER_TYPE"] == cohort, "SYMBOL"])
    if not s:
        sys.exit(f"ERROR: no IntOGen driver with CANCER_TYPE == {cohort} in {f}")
    return s


def build_universe(base, cohort, typ, G):
    """Universe genes for a CNA type: prior table genes of the target with a GENCODE PC coordinate."""
    f = f"{base}/analyses/v4/{cohort}/20000bp/s_score_drivers_Obg/three_groups_sd1_genes.tsv"
    T = pd.read_csv(f, sep="\t", usecols=["gene", "target", "chr", "prior_sel_S", "is_driver"], dtype={"chr": str})
    T = T[T["target"] == TARGET_OF_TYPE[typ]].copy()
    n0 = len(T)
    T = T[T["prior_sel_S"].notna()]
    if len(T) < n0:
        print(f"   {typ}: {n0 - len(T)} prior genes without prior_sel_S removed", flush=True)
    if T["gene"].duplicated().any():
        sys.exit(f"ERROR: duplicated genes in {f} for target {TARGET_OF_TYPE[typ]}")
    # coordinates: symbol and chromosome must agree (the chromosome disambiguates symbols present twice in GENCODE)
    M = T.merge(G, left_on=["gene", "chr"], right_on=["gene", "chr_short"], how="inner", suffixes=("", "_g"))
    dup = M["gene"][M["gene"].duplicated(keep=False)].unique()
    if len(dup):
        print(f"   {typ}: {len(dup)} genes with several GENCODE records on the same chromosome removed: "
              f"{', '.join(sorted(dup)[:15])}{' ...' if len(dup) > 15 else ''}", flush=True)
        M = M[~M["gene"].isin(dup)]
    lost = sorted(set(T["gene"]) - set(M["gene"]))
    print(f"   {typ}: universe {len(M)} genes (prior table {len(T)}; {len(lost)} without a unique GENCODE PC "
          f"coordinate on the same chromosome, e.g. {', '.join(lost[:10])})", flush=True)
    U = M[["gene", "chr_g", "start", "end", "ensg", "prior_sel_S", "is_driver"]].rename(columns={"chr_g": "chr"})
    return U.sort_values(["chr", "start"]).reset_index(drop=True)


def genes_index(U):
    out = {}
    for c, sub in U.groupby("chr"):
        sub = sub.sort_values("start")
        out[c] = (sub["start"].to_numpy(np.int64), sub["end"].to_numpy(np.int64), sub.index.to_numpy(),
                  int((sub["end"] - sub["start"]).max()))
    return out


def flag_cgc(U, C, code, typ):
    """Tier of each universe gene as CGC <code> gene (0 = not), symbol first, ENSG id from SYNONYMS second."""
    col = f"is_{code}"
    sub = C[C[col]]
    by_sym = dict(zip(sub["GENE_SYMBOL"], sub["TIER"].astype(int)))
    by_ensg = dict(zip(sub["ensg"].dropna(), sub.loc[sub["ensg"].notna(), "TIER"].astype(int)))
    tier = U["gene"].map(by_sym)
    via_ensg = tier.isna() & U["ensg"].isin(by_ensg)
    tier[via_ensg] = U.loc[via_ensg, "ensg"].map(by_ensg)
    matched_sym = set(U["gene"]) & set(by_sym)
    matched_ensg = set(U.loc[tier.notna(), "ensg"])
    unmatched = sorted(g for g, e in zip(sub["GENE_SYMBOL"], sub["ensg"]) if g not in matched_sym and e not in matched_ensg)
    print(f"   {typ}: CGC {code} genes {len(sub)}: {len(matched_sym)} matched by symbol, {int(via_ensg.sum())} by ENSG "
          f"id, {len(unmatched)} not in the universe ({', '.join(unmatched)})", flush=True)
    return tier.fillna(0).astype(int).to_numpy()


# ---------------------------------------------------------------- readout
def ap_rows(scores, cgc_tier, in_intogen, meta):
    rows = []
    for tier_name, tiers in [("tier1", {1}), ("tier1+2", {1, 2})]:
        is_ref = np.isin(cgc_tier, list(tiers))
        for subset, pos in [("all", is_ref), ("IntOGen", is_ref & in_intogen), ("not_IntOGen", is_ref & ~in_intogen)]:
            keep = ~(is_ref & ~pos)                     # reference genes outside the subset leave the ranking
            y = pos[keep]
            for (arm, score), v in scores.items():
                ap = average_precision_score(y, v[keep]) if y.sum() else np.nan
                rows.append(dict(meta, tier=tier_name, subset=subset, arm=arm, score=score, n_pos=int(y.sum()),
                                 n_ranked=int(keep.sum()), AP=ap, baseline_AP=y.mean()))
    return rows


def score_table(obs, exp, sd):
    out = {}
    for arm in obs:
        positive = sd[arm][sd[arm] > 0]
        floor = positive.min() if len(positive) else 1.0
        out[(arm, "z")] = (obs[arm] - exp[arm]) / np.maximum(sd[arm], floor)
        out[(arm, "log2ratio")] = np.log2((obs[arm] + 1) / (exp[arm] + 1))
    return out


def mean_sd(total, total_sq, n):
    """Mean and sd (n - 1 denominator) per gene from the sum and the sum of squares over n decoy rounds."""
    mean = total / n
    var = np.clip((total_sq - n * mean ** 2) / (n - 1), 0, None)
    return mean, np.sqrt(var)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=sorted(GDC))
    ap.add_argument("--n_rounds", type=int, default=100)
    ap.add_argument("--whole_frac", type=float, default=0.9)
    ap.add_argument("--eps_quantiles", default="0.5,0.9,0.99")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--base", default=".")      # repository root on the cluster
    args = ap.parse_args()
    if args.n_rounds < 2:
        sys.exit("ERROR: --n_rounds must be >= 2 (round 0 is the pseudo-real data of the null check)")
    eps_q = [float(x) for x in args.eps_quantiles.split(",")]
    base, cohort, g = args.base, args.cohort, GDC[args.cohort]
    out = f"{base}/analyses/v4/{cohort}/20000bp/cna_veil_check"
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    f_backbone = f"{base}/resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed"
    bins = pd.read_csv(f_backbone, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chr", "start", "end", "binID"])
    cen = pd.read_csv(f"{base}/resources/reference_data/centromeres/hg38.bed", sep="\t", header=None,
                      usecols=[0, 1, 2], names=["chr", "start", "end"])
    L = Layout(bins, cen, f_backbone)
    G = load_genes(base, L)
    C = load_cgc(base)
    intogen = load_intogen(base, cohort)
    print(f"{cohort}: {L.n} bins, {len(L.chroms)} chromosomes; IntOGen {cohort} drivers {len(intogen)}", flush=True)

    all_rows = []
    for typ in ["ampl", "del"]:
        rule = "full" if typ == "ampl" else "any"
        U = build_universe(base, cohort, typ, G)
        nG = len(U)
        gidx = genes_index(U)
        prior = U["prior_sel_S"].to_numpy(float)
        in_intogen = U["gene"].isin(intogen).to_numpy()
        print(f"   {typ}: IntOGen {cohort} drivers in the universe {int(in_intogen.sum())} of {len(intogen)}; agreement "
              f"with is_driver of the prior table: both {int((in_intogen & U['is_driver']).sum())}, only IntOGen "
              f"{int((in_intogen & ~U['is_driver']).sum())}, only is_driver {int((~in_intogen & U['is_driver']).sum())}",
              flush=True)
        cgc_tier = flag_cgc(U, C, CGC_CODE_OF_TYPE[typ], typ)
        weights = {"unweighted": None, "flat": np.ones(nG), "prior": prior}
        for q in eps_q:
            eps = float(np.quantile(prior, q))
            weights[f"floor_q{int(round(q * 100)):02d}"] = (1 - eps) * prior + eps
            print(f"   {typ}: floor_q{int(round(q * 100)):02d}: eps = {eps:.3g}", flush=True)
        print(f"   {typ}: prior over the universe: median {np.median(prior):.3g}, 99% {np.quantile(prior, 0.99):.3g}, "
              f"max {prior.max():.3g}", flush=True)

        # real segments
        f_seg = f"{base}/resources/GDC/CNAs/{typ}/{g}_{FILTERS}.bed"
        seg = pd.read_csv(f_seg, sep="\t", header=None, names=["chr", "start", "end", "num_probes", "segment_mean", "sample"])
        n0 = len(seg)
        seg = seg[seg["chr"].isin(L.chroms)].reset_index(drop=True)
        if len(seg) < n0:
            print(f"   {typ}: {n0 - len(seg)} segments on chromosomes outside the backbone removed", flush=True)
        seg = classify(seg, L, args.whole_frac)
        nS = len(seg)
        ps, pg = covered_pairs(seg["chr"].to_numpy(), seg["start"].to_numpy(np.int64), seg["end"].to_numpy(np.int64),
                               gidx, rule)
        n_cov = np.bincount(ps, minlength=nS)
        # the same patient covering a gene with two segments counts twice (adjacent segments, deletions)
        pid = pd.factorize(seg["sample"])[0]
        pair_key = pd.Series(pid[ps].astype(np.int64) * nG + pg)
        n_dup = int(pair_key.duplicated().sum())
        print(f"   {typ}: {nS} segments ({seg['scale'].value_counts().to_dict()}); covering no universe gene "
              f"{int((n_cov == 0).sum())} (contribute nothing); median genes per covering segment "
              f"{np.median(n_cov[n_cov > 0]):.0f}; patient-gene pairs hit by more than one segment {n_dup}", flush=True)
        obs = credits(ps, pg, nS, nG, weights)
        ms = max_share_summary(ps, pg, nS, weights)
        print(f"   {typ}: median largest share in segments with >= 2 genes: "
              + ", ".join(f"{a} {v:.2f}" for a, v in ms.items()), flush=True)

        # decoys: round 0 = pseudo-real, rounds 1..N-1 = its expectation; all N rounds = expectation of the real data
        acc_rest = {a: np.zeros(nG) for a in weights}
        acc_rest_sq = {a: np.zeros(nG) for a in weights}
        pseudo = None
        for r in range(args.n_rounds):
            d_chr, d_start, d_end = place_decoys_bp(seg, L, rng)
            ds, dg = covered_pairs(d_chr, d_start, d_end, gidx, rule)
            cr = credits(ds, dg, nS, nG, weights)
            if r == 0:
                pseudo = cr
            else:
                for a in weights:
                    acc_rest[a] += cr[a]
                    acc_rest_sq[a] += cr[a] ** 2
            if (r + 1) % 20 == 0:
                print(f"   {typ}: {r + 1} decoy rounds", flush=True)
        exp_rest, sd_rest, exp_all, sd_all = {}, {}, {}, {}
        for a in weights:
            exp_rest[a], sd_rest[a] = mean_sd(acc_rest[a], acc_rest_sq[a], args.n_rounds - 1)
            exp_all[a], sd_all[a] = mean_sd(acc_rest[a] + pseudo[a], acc_rest_sq[a] + pseudo[a] ** 2, args.n_rounds)

        meta = dict(cohort=cohort, type=typ)
        all_rows += ap_rows(score_table(obs, exp_all, sd_all), cgc_tier, in_intogen, dict(meta, data="real"))
        all_rows += ap_rows(score_table(pseudo, exp_rest, sd_rest), cgc_tier, in_intogen, dict(meta, data="pseudo_real"))

        O = U.assign(cgc_tier=cgc_tier, is_IntOGen=in_intogen)
        for a in weights:
            O[f"obs_{a}"] = obs[a]
            O[f"exp_{a}"] = exp_all[a]
            O[f"sd_{a}"] = sd_all[a]
        O.to_csv(f"{out}/{typ}_genes.tsv.gz", sep="\t", index=False, float_format="%.6g")

    A = pd.DataFrame(all_rows)
    A.to_csv(f"{out}/ap.tsv", sep="\t", index=False, float_format="%.4g")
    # compact print: AP per arm (columns) for every type / tier / subset / score, real data, then the null check
    for data in ["real", "pseudo_real"]:
        P = A[A["data"] == data].pivot_table(index=["type", "tier", "subset", "score", "n_pos", "baseline_AP"],
                                             columns="arm", values="AP", sort=False)
        print(f"\n== {cohort} AP, {data}" + (" (NULL CHECK: should be close to baseline_AP)" if data != "real" else ""))
        print(P.round(3).to_string())
    print(f"\nwritten {out}/", flush=True)


if __name__ == "__main__":
    main()
