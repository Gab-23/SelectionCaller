#!/usr/bin/env python
"""
BURNER (09/12/2026, Gab) - CNA DECOY FREQUENCY: real vs decoy alteration frequency per 20 kb bin.

Idea (Gab): the real frequency of a bin (patients with a segment touching it / patients) is compared with the frequency
the SAME segments would give if their placement carried no preference for location (decoys). A mild real frequency where
many decoys also land is unremarkable; a small real frequency where decoys rarely land (few or short events) is large in
relative terms. Below-chance frequencies (ratio < 1) are visible too (negative selection). The ratio, or the real counts
with the decoy frequency as offset, is the candidate target.

Segments: resources/GDC/CNAs/{ampl,del}/<GDC>_50_0.2.bed (pipeline filters: > 50 probes, |segment mean| > 0.2), columns
chr, start, end, num_probes, segment_mean, sample.
Real frequency = distinct patients with a segment overlapping the bin (>= 1 bp) / patients in the manifest: the pipeline
definition (compute_ampl_overlap + process_GDC_CNA_overlap); checked against data/num_overlaps/CNAs/<type>/... .

Segment scale (from the backbone bins it touches; threshold --whole_frac, default 0.9)
  chromosome-level  touches >= whole_frac of the bins of its chromosome
  arm-level         else, touches >= whole_frac of the bins of one arm (p = before the centromere, q = after)
  focal             everything else
Decoys (N rounds; in each round every segment is moved once; a decoy NEVER depends on where its original was, only on
the patient, the type, the length / scale and, for the same-chromosome version, the chromosome)
  chromosome-level  -> a whole chromosome drawn uniformly among the chromosomes (all its bins)
  arm-level         -> a whole arm drawn uniformly among the usable arms (all its bins); arms with backbone bins over
                       less than MIN_ARM_COVER of their length (acrocentric p arms) are not usable
  focal, genome     -> same length, start uniform over every position where the segment fits inside a chromosome's
                       backbone extent (chromosome drawn with probability proportional to the number of such positions)
  focal, same chr   -> same length, start uniform within its own chromosome's extent (keeps the chromosome's offset;
                       the more stringent version)
  chromosome- and arm-level decoys are the same in both versions (they cannot move within a chromosome).
Decoy frequency (per version) = mean over rounds of (distinct patients with a decoy touching the bin) / patients.
NULL CHECK: decoy round 0 of the genome version is treated as if it were the real data ("pseudo-real") and compared
with the mean of rounds 1..N-1: its ratio should be flat around 1 along the genome (no structure from the procedure).

NOTE (09/12/2026, Gab: "add it, with a floor and patients per bin") - PER-PATIENT WEIGHTED SCORE, per version:
  wscore(bin) = (1 / P) x sum over patients p of  real_p(bin) / max(decoy_p(bin), floor)
    real_p(bin)   1 if patient p has a real segment touching the bin (segments merged within patient), else 0
    decoy_p(bin)  fraction of decoy rounds in which p's decoys touch the bin (p's own chance of hitting it by chance)
    floor         1 / (number of decoy rounds): the smallest non-zero value the rounds can resolve (a real hit where
                  no decoy of p ever landed weighs n_rounds, not infinity)
    P             patients with at least one segment of the type (the score is ~1 under the null, like the ratio)
  The division happens per patient BEFORE pooling, so an event of a patient with few / short events weighs more than
  one of a patient with many (the pooled ratio real_freq / decoy_freq loses this: its denominator is almost flat).
  n_patients_hit  patients with a real segment touching the bin (= real_freq x patients in the manifest)
  n_eff_<version> effective number of contributing patients, (sum w)^2 / sum w^2 over the patients that hit the bin
                  (= n_patients_hit when all weigh the same; ~1 when one patient dominates the score)
  NULL CHECK as above: pseudo_wscore = the score of round 0 (pseudo-real) against rounds 1..N-1, floor 1 / (N - 1).
  Memory: per-patient decoy counts are kept as patients x bins int16 arrays (about 0.3 GB each at 20 kb, BRCA; four of
  them at once), the scores are computed in chunks of bins.

Inputs  (cluster, repository root)
  resources/GDC/CNAs/{ampl,del}/<GDC>_50_0.2.bed, resources/GDC/CNAs/<GDC>_manifest,
  resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed, resources/reference_data/centromeres/hg38.bed,
  data/num_overlaps/CNAs/{ampl,del}/hg38_binned_20000_0_<GDC>_50_0.2 (check only)
Outputs analyses/v4/<C>/20000bp/cna_decoy/
  <type>_decoy_frequency.tsv.gz  binID, chr, start, end, real_freq, decoy_freq_genome, decoy_freq_samechr,
                                 pseudo_real_freq, decoy_freq_genome_rest (rounds 1..N-1, for the null check),
                                 NOTE (09/12/2026): n_patients_hit, wscore_genome, wscore_samechr, n_eff_genome,
                                 n_eff_samechr, pseudo_wscore (see the per-patient weighted score above)
  segment_scales.tsv             segments per type and scale
Usage   python cna_decoy_frequency.py --cohort BRCA [--n_rounds 100] [--whole_frac 0.9] [--seed 1]
        (repository root, pilot env; single process, a few minutes)
"""
import argparse, os, sys
for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[_v] = "1"
import numpy as np, pandas as pd

GDC = {"BRCA": "BRCA_female", "LUAD": "LUAD_ALL"}
FILTERS = "50_0.2"
BACKBONE = "resources/backbone/hg38_binned_20000_0.mask.filtered.sorted.bed"
CENTROMERES = "resources/reference_data/centromeres/hg38.bed"
MIN_ARM_COVER = 0.5     # an arm is usable as a decoy target if backbone bins cover >= 50% of its length


# ---------------------------------------------------------------- genome layout
class Layout:
    """Backbone bins in one global index (bins of a chromosome are contiguous), chromosome extents and arms."""

    def __init__(self, bins, centromeres):
        self.bins = bins.reset_index(drop=True)
        self.n = len(bins)
        self.chroms = list(dict.fromkeys(bins["chr"]))          # order of the backbone
        self.first, self.last, self.lo, self.hi = {}, {}, {}, {}
        self.starts, self.ends = {}, {}
        for c in self.chroms:
            idx = np.where(bins["chr"].to_numpy() == c)[0]
            if not np.all(np.diff(idx) == 1):
                sys.exit(f"ERROR: bins of {c} are not contiguous in {BACKBONE}: the backbone must be sorted")
            self.first[c], self.last[c] = idx[0], idx[-1]
            self.starts[c] = bins["start"].to_numpy()[idx]
            self.ends[c] = bins["end"].to_numpy()[idx]
            if np.any(np.diff(self.starts[c]) <= 0):
                sys.exit(f"ERROR: bins of {c} are not sorted by start in {BACKBONE}")
            self.lo[c], self.hi[c] = int(self.starts[c][0]), int(self.ends[c][-1])   # backbone extent
        # arms: p = bins ending at or before the centromere start, q = bins starting at or after the centromere end
        cen = centromeres.set_index("chr")
        self.arms = []                                          # (name, first index, last index)
        for c in self.chroms:
            if c not in cen.index:
                sys.exit(f"ERROR: {c} has no centromere in {CENTROMERES}")
            cs, ce = int(cen.loc[c, "start"]), int(cen.loc[c, "end"])
            for arm, mask, length in [("p", self.ends[c] <= cs, cs), ("q", self.starts[c] >= ce, self.hi[c] - ce)]:
                k = np.where(mask)[0]
                cover = len(k) * 20000 / max(length, 1)
                usable = len(k) > 0 and cover >= MIN_ARM_COVER
                print(f"   arm {c}{arm}: {len(k)} bins, backbone cover {cover:.2f} -> "
                      f"{'usable' if usable else 'NOT usable as decoy target'}", flush=True)
                if len(k):
                    self.arms.append((f"{c}{arm}", self.first[c] + k[0], self.first[c] + k[-1], usable))

    def bin_range(self, c, start, end):
        """Global index range [i0, i1] of the bins of chromosome c overlapping [start, end) by >= 1 bp (i0 > i1: none)."""
        i0 = np.searchsorted(self.ends[c], start, side="right")    # first bin with end > start
        i1 = np.searchsorted(self.starts[c], end, side="left") - 1  # last bin with start < end
        return self.first[c] + i0, self.first[c] + i1


# ---------------------------------------------------------------- frequency from intervals
def merge_within_patient(pid, i0, i1, n_bins):
    """Intervals (global bin indices, inclusive) merged within patient: patient, start, end of each merged interval.
    NOTE (09/12/2026): split out of patient_frequency (unchanged logic) to reuse it for the per-patient score."""
    keep = i0 <= i1
    pid, i0, i1 = pid[keep], i0[keep].astype(np.int64), i1[keep].astype(np.int64)
    off = pid.astype(np.int64) * (n_bins + 2)                   # separate patients on one axis
    s, e = i0 + off, i1 + off
    o = np.lexsort((e, s))
    s, e = s[o], e[o]
    run_end = np.maximum.accumulate(e)
    new = np.ones(len(s), bool)
    new[1:] = s[1:] > run_end[:-1]                              # overlapping intervals of a patient are merged
    grp = np.cumsum(new) - 1
    ms = s[new]
    me = np.zeros(grp[-1] + 1, np.int64)
    np.maximum.at(me, grp, e)
    p = (ms // (n_bins + 2))
    ms, me = ms - p * (n_bins + 2), me - p * (n_bins + 2)
    return p, ms, me


def patient_frequency(pid, i0, i1, n_bins, n_patients):
    """Distinct patients per bin: intervals (global bin indices, inclusive) are merged within patient, then counted."""
    p, ms, me = merge_within_patient(pid, i0, i1, n_bins)
    diff = np.zeros(n_bins + 1, np.int64)
    np.add.at(diff, ms, 1)
    np.add.at(diff, me + 1, -1)
    return np.cumsum(diff)[:n_bins] / n_patients


def add_patient_coverage(diff, pid, i0, i1, n_bins):
    """NOTE (09/12/2026): adds one round of per-patient coverage (0/1 per patient x bin, merged intervals) to the
    patients x (bins + 1) difference array; cumsum along the bins at the end gives rounds touched per patient x bin."""
    p, ms, me = merge_within_patient(pid, i0, i1, n_bins)
    np.add.at(diff, (p, ms), 1)
    np.add.at(diff, (p, me + 1), -1)


def weighted_score(hit_diff, count_diff, n_rounds, n_bins, chunk=20000):
    """NOTE (09/12/2026): per-patient weighted score, patients per bin and effective patients (see header).
    hit_diff: patients x (bins + 1) difference array of the 'real' coverage (0/1); count_diff: same for the decoy
    rounds (counts out of n_rounds)."""
    hit = np.cumsum(hit_diff, axis=1, dtype=np.int16)[:, :n_bins]
    cnt = np.cumsum(count_diff, axis=1, dtype=np.int16)[:, :n_bins]
    if hit.min() < 0 or hit.max() > 1 or cnt.min() < 0 or cnt.max() > n_rounds:
        sys.exit("ERROR: per-patient coverage out of range (hit must be 0/1, decoy counts 0..n_rounds): bug in the "
                 "interval merging")
    n_pat = hit.shape[0]
    floor = 1.0 / n_rounds
    score, n_hit, n_eff = np.zeros(n_bins), np.zeros(n_bins, np.int64), np.full(n_bins, np.nan)
    for a in range(0, n_bins, chunk):
        sl = slice(a, min(a + chunk, n_bins))
        w = hit[:, sl] / np.maximum(cnt[:, sl] / n_rounds, floor)            # 0 where the patient does not hit
        sw, sw2 = w.sum(axis=0), (w ** 2).sum(axis=0)
        score[sl] = sw / n_pat
        n_hit[sl] = hit[:, sl].sum(axis=0)
        n_eff[sl] = np.where(sw2 > 0, sw ** 2 / np.where(sw2 > 0, sw2, 1), np.nan)
    return score, n_hit, n_eff


# ---------------------------------------------------------------- segments
def classify(seg, L, whole_frac):
    """Global bin range of each segment and its scale (chromosome / arm / focal)."""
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


def place_decoys(seg, L, rng, version):
    """One round: a global bin range per segment for its decoy."""
    i0 = np.empty(len(seg), np.int64); i1 = np.empty(len(seg), np.int64)
    sc = seg["scale"].to_numpy()
    # chromosome-level: a whole chromosome, uniform
    k = np.where(sc == "chromosome")[0]
    pick = rng.integers(0, len(L.chroms), len(k))
    i0[k] = [L.first[L.chroms[j]] for j in pick]; i1[k] = [L.last[L.chroms[j]] for j in pick]
    # arm-level: a whole usable arm, uniform
    usable = [(a0, a1) for _, a0, a1, u in L.arms if u]
    k = np.where(sc == "arm")[0]
    pick = rng.integers(0, len(usable), len(k))
    i0[k] = [usable[j][0] for j in pick]; i1[k] = [usable[j][1] for j in pick]
    # focal: same length, uniform start
    k = np.where(sc == "focal")[0]
    lengths = seg["length"].to_numpy()[k]
    ext = np.array([L.hi[c] - L.lo[c] for c in L.chroms], np.int64)       # backbone extent per chromosome
    lo = np.array([L.lo[c] for c in L.chroms], np.int64)
    if version == "genome":
        # every position where the segment fits inside a chromosome is equally likely
        room = np.clip(ext[None, :] - lengths[:, None], 0, None).astype(float)    # n x chromosomes
        if np.any(room.sum(1) == 0):
            sys.exit("ERROR: a focal segment is longer than every chromosome extent: check the scale classification")
        cum = np.cumsum(room, axis=1)
        u = rng.random(len(k)) * cum[:, -1]
        ci = np.minimum((cum <= u[:, None]).sum(1), len(L.chroms) - 1)          # chromosome holding position u
        before = np.where(ci > 0, cum[np.arange(len(k)), np.maximum(ci - 1, 0)], 0.0)
        starts = lo[ci] + (u - before).astype(np.int64)
    else:
        ci = pd.Index(L.chroms).get_indexer(seg["chr"].to_numpy()[k])         # own chromosome
        room = np.clip(ext[ci] - lengths, 0, None)
        starts = lo[ci] + (rng.random(len(k)) * room).astype(np.int64)
    chroms = np.array(L.chroms)[ci]
    for c in np.unique(chroms):
        m = chroms == c
        a, b = L.bin_range(c, starts[m], starts[m] + lengths[m])
        i0[k[m]], i1[k[m]] = a, b
    return i0, i1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=sorted(GDC))
    ap.add_argument("--n_rounds", type=int, default=100)
    ap.add_argument("--whole_frac", type=float, default=0.9)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out_dir", default=None)
    args = ap.parse_args()
    if not 0.5 < args.whole_frac <= 1:
        sys.exit(f"ERROR: --whole_frac must be in (0.5, 1] (got {args.whole_frac})")
    if args.n_rounds < 2:
        sys.exit("ERROR: --n_rounds must be >= 2 (round 0 is the pseudo-real data of the null check)")
    g = GDC[args.cohort]
    out = args.out_dir or f"analyses/v4/{args.cohort}/20000bp/cna_decoy"
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    bins = pd.read_csv(BACKBONE, sep="\t", header=None, names=["chr", "start", "end", "binID"])
    cen = pd.read_csv(CENTROMERES, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"])
    L = Layout(bins, cen)
    manifest = f"resources/GDC/CNAs/{g}_manifest"
    n_patients = sum(1 for _ in open(manifest)) - 1
    print(f"{args.cohort}: {L.n} bins, {len(L.chroms)} chromosomes, {sum(u for *_, u in L.arms)} usable arms; "
          f"{n_patients} patients (manifest, as the pipeline)", flush=True)

    scale_rows = []
    for typ in ["ampl", "del"]:
        f_seg = f"resources/GDC/CNAs/{typ}/{g}_{FILTERS}.bed"
        seg = pd.read_csv(f_seg, sep="\t", header=None, names=["chr", "start", "end", "num_probes", "segment_mean", "sample"])
        n0 = len(seg)
        seg = seg[seg["chr"].isin(L.chroms)].reset_index(drop=True)
        if len(seg) < n0:
            print(f"   {typ}: {n0 - len(seg)} segments on chromosomes outside the backbone removed", flush=True)
        pid = pd.factorize(seg["sample"])[0]
        seg = classify(seg, L, args.whole_frac)
        no_bin = int((seg["i0"] > seg["i1"]).sum())
        counts = seg["scale"].value_counts()
        print(f"   {typ}: {len(seg)} segments from {pid.max() + 1} patients; scales {counts.to_dict()}; "
              f"{no_bin} touch no backbone bin", flush=True)
        for s_, n_ in counts.items():
            scale_rows.append(dict(type=typ, scale=s_, n_segments=int(n_),
                                   median_length_mb=float(seg.loc[seg["scale"] == s_, "length"].median() / 1e6)))

        real = patient_frequency(pid, seg["i0"].to_numpy(), seg["i1"].to_numpy(), L.n, n_patients)
        # check against the pipeline frequency
        f_pipe = f"data/num_overlaps/CNAs/{typ}/hg38_binned_20000_0_{g}_{FILTERS}"
        if os.path.exists(f_pipe):
            P = pd.read_csv(f_pipe, sep="\t").set_index("binID")[f"{typ}.frequency"].reindex(L.bins["binID"])
            d = np.abs(P.to_numpy() - real)
            print(f"   {typ}: check vs {f_pipe}: max |difference| {np.nanmax(d):.3g}, bins differing "
                  f"{int((d > 1e-9).sum())}, bins missing {int(P.isna().sum())}", flush=True)
        else:
            print(f"   WARNING: {f_pipe} not found: real frequency NOT checked against the pipeline", flush=True)

        acc = {"genome": np.zeros(L.n), "samechr": np.zeros(L.n)}
        pseudo = None
        # NOTE (09/12/2026): per-patient coverage for the weighted score (patients with >= 1 segment of the type)
        n_act = int(pid.max()) + 1
        real_diff = np.zeros((n_act, L.n + 1), np.int16)
        add_patient_coverage(real_diff, pid, seg["i0"].to_numpy(), seg["i1"].to_numpy(), L.n)
        pp_diff = {"genome": np.zeros((n_act, L.n + 1), np.int16), "samechr": np.zeros((n_act, L.n + 1), np.int16)}
        pseudo_diff = np.zeros((n_act, L.n + 1), np.int16)
        for r in range(args.n_rounds):
            for version in ["genome", "samechr"]:
                a, b = place_decoys(seg, L, rng, version)
                fr = patient_frequency(pid, a, b, L.n, n_patients)
                if version == "genome" and r == 0:
                    pseudo = fr                                     # null check: round 0 = pseudo-real
                    add_patient_coverage(pseudo_diff, pid, a, b, L.n)
                else:
                    acc[version] += fr
                    add_patient_coverage(pp_diff[version], pid, a, b, L.n)
            if (r + 1) % 10 == 0:
                print(f"   {typ}: {r + 1} rounds", flush=True)
        dec_genome_rest = acc["genome"] / (args.n_rounds - 1)
        dec_genome = (acc["genome"] + pseudo) / args.n_rounds
        dec_same = acc["samechr"] / args.n_rounds
        # NOTE (09/12/2026): per-patient weighted score; null check = round 0 against rounds 1..N-1 (genome version)
        ws_rest, _, _ = weighted_score(pseudo_diff, pp_diff["genome"], args.n_rounds - 1, L.n)
        pp_diff["genome"] += pseudo_diff                            # all N rounds for the real-data score
        ws_genome, n_hit, neff_genome = weighted_score(real_diff, pp_diff["genome"], args.n_rounds, L.n)
        ws_same, _, neff_same = weighted_score(real_diff, pp_diff["samechr"], args.n_rounds, L.n)
        del pp_diff, pseudo_diff, real_diff
        if not np.allclose(n_hit / n_patients, real):
            sys.exit(f"ERROR: {typ}: patients per bin from the per-patient coverage disagree with the real frequency")
        print(f"   {typ}: weighted score ({n_act} patients with segments; floor 1/{args.n_rounds}): median genome "
              f"{np.median(ws_genome):.3f}, same chr {np.median(ws_same):.3f}; NULL CHECK pseudo-real median "
              f"{np.median(ws_rest):.3f}, sd {ws_rest.std():.3f}; bins with n_eff < 2 among bins hit: "
              f"{int(np.sum(neff_genome < 2))} of {int(np.sum(n_hit > 0))}", flush=True)
        O = L.bins.assign(real_freq=real, decoy_freq_genome=dec_genome, decoy_freq_samechr=dec_same,
                          pseudo_real_freq=pseudo, decoy_freq_genome_rest=dec_genome_rest,
                          n_patients_hit=n_hit, wscore_genome=ws_genome, wscore_samechr=ws_same,
                          n_eff_genome=neff_genome, n_eff_samechr=neff_same, pseudo_wscore=ws_rest)
        O.to_csv(f"{out}/{typ}_decoy_frequency.tsv.gz", sep="\t", index=False, float_format="%.6g")
        # summaries: total coverage is preserved in expectation only for focal segments placed inside the extent
        for name, col in [("real", "real_freq"), ("decoy genome", "decoy_freq_genome"),
                          ("decoy same chr", "decoy_freq_samechr"), ("pseudo-real", "pseudo_real_freq")]:
            print(f"   {typ}: mean frequency {name} {O[col].mean():.4f}", flush=True)
        lr = np.log2((pseudo + 1 / n_patients) / (dec_genome_rest + 1 / n_patients))
        print(f"   {typ}: NULL CHECK log2 pseudo-real / decoy: mean {lr.mean():.3f}, sd {lr.std():.3f}; per chromosome "
              f"mean range {pd.Series(lr).groupby(L.bins['chr'].to_numpy()).mean().agg(['min', 'max']).round(3).tolist()}",
              flush=True)
    pd.DataFrame(scale_rows).to_csv(f"{out}/segment_scales.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"written {out}/", flush=True)


if __name__ == "__main__":
    main()
