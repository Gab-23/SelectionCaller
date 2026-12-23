#!/usr/bin/env python
"""
Re-placement null for the ATAC occurrence layers (23/12/2026, Gab: "now write the null").

WHY. atac_09 tests O against E from the GLM, so the GLM has to be right in ABSOLUTE terms; when it is
not, bins come out significant for the wrong reason. Here the GLM only says WHERE events prefer to
land, and the null is built by throwing the real events back onto the genome under that preference.
Any constant error in the model cancels, because observed and null are produced the same way. This is
the CNA null (core_group_test.py --patient_null) transposed to ATAC.

THE UNIT RE-PLACED is one pair's event. Pair s called N_s bins open (or closed); in every replicate it
calls N_s bins again, drawn without replacement with probability proportional to the propensity. So a
pair keeps exactly how loud it is - only WHERE its events sit is randomised. That matters: closings per
pair range from 25 to 1674 in BRCA, so without this a loud pair manufactures significance by itself.

WHAT IT DOES NOT FIX, stated so nobody assumes otherwise: a signal shared across pairs. If basal-
specific bins close in many pairs because the benign arm contains basal progenitors, those bins really
are hit by most pairs, and the propensity has no predictor that knows a bin is basal-specific, so they
still come out significant. That needs a basal-specificity predictor or a luminal-only reference.

TWO P-VALUES, and the reason there are two.
  p_empirical  = (1 + #replicates >= O) / (R + 1). Honest but floored at 1/(R+1): with R = 2000 every
                 strong bin ties at 5e-4 and the ranking among them is lost.
  p_poisbinom  = the tail of the null distribution computed analytically, which has no floor.
                 Under re-placement, bin b is hit by pair s independently across pairs, so the null
                 count is a sum of 14 Bernoulli variables - a Poisson-binomial - and its tail follows
                 from the inclusion probabilities pi[s,b] by exact convolution over the pairs.
                 pi[s,b] = 1 - exp(-lambda_s * u_b), u_b = w_b / sum(w), with lambda_s solved so that
                 sum_b pi[s,b] = N_s. That is the maximum-entropy form for unequal-probability sampling
                 without replacement, and it reproduces the pair's event count exactly by construction.
  The simulation is not decoration: it is what VALIDATES the analytic form. The log reports pi vs the
  simulated inclusion rate, and p_poisbinom vs p_empirical where the latter is still resolvable. If
  they disagree, the analytic tail is wrong and should not be used.

PROPENSITY w_b comes from atac_09's fitted expectation (exp_<layer> in atac_test_bins.tsv.gz), which is
tested_pieces x exp(eta) of the leave-one-chromosome-out ridge Poisson fit on core + modules, trained
on bins outside driver windows. No model is refitted here. Only the RELATIVE values of w matter.

Inputs  <root>/analyses/v4/<cohort>/<W>bp/atac_pair_events/pair_events_{open,close}.tsv.gz  (atac_06)
        <root>/analyses/v4/<cohort>/<W>bp/atac_layers_signal/selection/atac_test_bins.tsv.gz (atac_09)
        <root>/analyses/v4/<cohort>/<W>bp/core_group_freq_focal_short_test/seed_1/step2_genes.tsv.gz
Outputs <...>/atac_layers_signal/null/{atac_null_bins.tsv.gz, atac_null_genes.tsv.gz,
                                       atac_null_reps.npz, calibration.tsv, log.txt}
Usage (project root, pilot env)
        python atac_11_pair_null.py --root . --replicates 2000 --workers 8
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"            # one thread per worker: the pool does the parallelism
import argparse, sys, time
from multiprocessing import Pool
import numpy as np
import pandas as pd

LAYERS = ("atac_open", "atac_close")

p = argparse.ArgumentParser()
p.add_argument("--root", default=".")
p.add_argument("--cohort", default="BRCA")
p.add_argument("--window", type=int, default=100000)
p.add_argument("--replicates", type=int, default=2000)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--workers", type=int, default=8)
p.add_argument("--fdr", type=float, default=0.1, help="BH level reported in the log (calls are q < this)")
a = p.parse_args()

A = f"{a.root}/analyses/v4/{a.cohort}/{a.window}bp"
OUT = f"{A}/atac_layers_signal/null"
os.makedirs(OUT, exist_ok=True)
_log = open(f"{OUT}/log.txt", "w")
_t0 = time.time()
def log(m):
    line = f"[{time.time()-_t0:5.0f}s] {m}"
    print(line, flush=True); _log.write(line + "\n"); _log.flush()

log(f"settings: {vars(a)}")


# --------------------------------------------------------------------------- inclusion probabilities
def inclusion_probs(u, n_events):
    """pi_b = 1 - exp(-lambda * u_b), with lambda set so sum_b pi_b = n_events.

    Maximum-entropy inclusion probabilities for drawing n_events distinct bins with weights u
    (u sums to 1). Solved by bisection on lambda; sum(pi) increases monotonically in lambda, from 0
    (lambda = 0) to the number of bins with u > 0 (lambda -> inf), so a bracket always exists when
    n_events is below that count.
    """
    n_pos = int((u > 0).sum())
    if not (0 < n_events < n_pos):
        raise ValueError(f"n_events must be in (0, {n_pos}), got {n_events}")
    lo, hi = 0.0, 1.0
    while np.sum(1.0 - np.exp(-hi * u)) < n_events:      # grow until the target is bracketed
        hi *= 2.0
        if hi > 1e12:
            raise RuntimeError("inclusion_probs: no bracket for lambda; check the propensity")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if np.sum(1.0 - np.exp(-mid * u)) < n_events:
            lo = mid
        else:
            hi = mid
    pi = 1.0 - np.exp(-0.5 * (lo + hi) * u)
    return np.clip(pi, 0.0, 1.0)


def poisson_binomial_sf(pis, obs):
    """P(X >= obs) and P(X <= obs) for X = sum of independent Bernoulli(pis[s]) over the pairs.

    pis is (n_pairs, n_bins). Exact convolution: the distribution over 0..n_pairs is built bin-wise by
    folding in one pair at a time, which is cheap because n_pairs is 14.
    """
    n_pairs, n_bins = pis.shape
    dist = np.zeros((n_pairs + 1, n_bins))
    dist[0] = 1.0
    for s in range(n_pairs):
        q = pis[s]
        # fold pair s in, descending so each row is updated before it is read
        for k in range(s + 1, 0, -1):
            dist[k] = dist[k] * (1.0 - q) + dist[k - 1] * q
        dist[0] = dist[0] * (1.0 - q)
    cum_ge = np.cumsum(dist[::-1], axis=0)[::-1]          # cum_ge[k] = P(X >= k)
    cum_le = np.cumsum(dist, axis=0)                      # cum_le[k] = P(X <= k)
    idx = np.clip(obs, 0, n_pairs)
    cols = np.arange(n_bins)
    return cum_ge[idx, cols], cum_le[idx, cols]


# --------------------------------------------------------------------------- simulation
def _simulate(job):
    """One chunk of replicates. Returns (counts over bins per replicate, per-pair hit counts)."""
    layer, seed, n_rep = job
    rng = np.random.default_rng(seed)
    log_u = LOG_U[layer]
    sizes = SIZES[layer]
    n_bins = log_u.size
    counts = np.zeros((n_rep, n_bins), np.int8)
    hits = np.zeros((len(sizes), n_bins), np.int32)
    for r in range(n_rep):
        for s, n_s in enumerate(sizes):
            # Gumbel top-k = weighted sampling WITHOUT replacement (Efraimidis-Spirakis)
            keys = log_u + rng.gumbel(size=n_bins)
            pick = np.argpartition(keys, -n_s)[-n_s:]
            counts[r, pick] += 1
            hits[s, pick] += 1
    return counts, hits


def main():
    global LOG_U, SIZES
    bins = pd.read_csv(f"{A}/atac_layers_signal/selection/atac_test_bins.tsv.gz", sep="\t")
    if "binID" not in bins.columns:
        bins["binID"] = bins["chr"].astype(str) + "_" + bins["idx"].astype(str)
    log(f"bins from atac_09: {len(bins):,}")

    LOG_U, SIZES, PAIRS, OBS, PROP, ORDER = {}, {}, {}, {}, {}, {}
    for layer in LAYERS:
        short = layer.split("_")[1]                                   # open / close
        ev = pd.read_csv(f"{A}/atac_pair_events/pair_events_{short}.tsv.gz", sep="\t")
        ev = ev.set_index("binID")
        # keep only the bins atac_09 tested, in its order, so everything downstream lines up
        common = bins["binID"][bins["binID"].isin(ev.index)]
        if len(common) < len(bins):
            log(f"WARNING {layer}: {len(bins)-len(common):,} tested bins have no per-pair row and are dropped")
        ev = ev.loc[common]
        w = bins.set_index("binID").loc[common, f"exp_{layer}"].to_numpy(float)
        if not np.all(np.isfinite(w)) or (w <= 0).any():
            bad = int((~np.isfinite(w)).sum() + (w <= 0).sum())
            raise ValueError(f"{layer}: {bad} bins have a non-positive or non-finite propensity "
                             f"exp_{layer}; atac_09 must predict every tested bin")
        u = w / w.sum()
        sizes = ev.to_numpy(np.int32).sum(axis=0)                     # events per pair
        if (sizes == 0).any():
            z = [c for c, n in zip(ev.columns, sizes) if n == 0]
            log(f"WARNING {layer}: pairs with zero events, dropped from the null: {z}")
        keep = sizes > 0
        LOG_U[layer] = np.log(u)
        SIZES[layer] = sizes[keep]
        PAIRS[layer] = list(np.asarray(ev.columns)[keep])
        OBS[layer] = ev.to_numpy(np.int32)[:, keep].sum(axis=1)
        PROP[layer] = u
        ORDER[layer] = common.to_numpy()
        log(f"{layer}: {len(common):,} bins, {keep.sum()} pairs, events per pair "
            f"min {SIZES[layer].min()} median {int(np.median(SIZES[layer]))} max {SIZES[layer].max()}, "
            f"total {SIZES[layer].sum():,}")

    results, cal = {}, []
    for layer in LAYERS:
        n_bins = LOG_U[layer].size
        n_pairs = len(SIZES[layer])

        # ---- analytic inclusion probabilities, one lambda per pair
        pis = np.vstack([inclusion_probs(PROP[layer], int(n)) for n in SIZES[layer]])
        err = np.abs(pis.sum(axis=1) - SIZES[layer]).max()
        log(f"{layer}: analytic inclusion probabilities, max |sum(pi) - N_s| = {err:.2e}")

        # ---- simulate
        # deterministic per-layer offset: hash() of a str is randomised per process, so never use it
        chunks, base = [], a.seed * 1_000_003 + LAYERS.index(layer) * 7919
        per = max(1, a.replicates // a.workers)
        left = a.replicates
        k = 0
        while left > 0:
            n = min(per, left)
            chunks.append((layer, base + k, n)); left -= n; k += 1
        with Pool(a.workers) as pool:
            parts = pool.map(_simulate, chunks)
        counts = np.concatenate([c for c, _ in parts], axis=0)
        hits = np.sum([h for _, h in parts], axis=0)
        log(f"{layer}: {counts.shape[0]:,} replicates simulated")

        # ---- validate the analytic form against the simulation
        pi_sim = hits / counts.shape[0]
        ok = pis > 5.0 / counts.shape[0]                     # where the simulation can resolve pi
        rho = float(np.corrcoef(pis[ok], pi_sim[ok])[0, 1]) if ok.sum() > 10 else float("nan")
        mad = float(np.abs(pis[ok] - pi_sim[ok]).max()) if ok.sum() > 10 else float("nan")
        log(f"{layer}: pi analytic vs simulated over {int(ok.sum()):,} resolvable (pair, bin) cells: "
            f"r = {rho:.5f}, max |diff| = {mad:.4f}")

        obs = OBS[layer]
        p_ge, p_le = poisson_binomial_sf(pis, obs)
        p_emp = (1 + (counts >= obs[None, :]).sum(axis=0)) / (counts.shape[0] + 1)

        resolvable = p_emp > 5.0 / (counts.shape[0] + 1)
        agree = float(np.corrcoef(np.log10(p_emp[resolvable]), np.log10(p_ge[resolvable]))[0, 1]) \
            if resolvable.sum() > 10 else float("nan")
        log(f"{layer}: p_empirical vs p_poisbinom on {int(resolvable.sum()):,} bins above the "
            f"empirical floor: r(log10) = {agree:.4f}")
        log(f"{layer}: bins at the empirical floor {int((~resolvable).sum()):,}; "
            f"smallest p_poisbinom {p_ge.min():.3e}")

        q_ge = bh(p_ge); q_le = bh(p_le)
        results[layer] = pd.DataFrame({
            "binID": ORDER[layer], f"obs_{layer}": obs, f"exp_{layer}": pis.sum(axis=0),
            f"p_excess_{layer}": p_ge, f"q_excess_{layer}": q_ge,
            f"p_deficit_{layer}": p_le, f"q_deficit_{layer}": q_le,
            f"p_empirical_{layer}": p_emp})
        cal.append({"layer": layer, "n_bins": n_bins, "n_pairs": n_pairs,
                    "replicates": counts.shape[0], "events": int(SIZES[layer].sum()),
                    "pi_sum_err": err, "pi_corr_sim": rho, "pi_max_abs_diff": mad,
                    "p_emp_vs_pb_logcorr": agree,
                    "n_called": int((q_ge < a.fdr).sum())})
        np.savez_compressed(f"{OUT}/atac_null_reps_{layer}.npz", counts=counts, pis=pis.astype(np.float32))

    B = results[LAYERS[0]]
    for layer in LAYERS[1:]:
        B = B.merge(results[layer], on="binID", how="outer")
    B.to_csv(f"{OUT}/atac_null_bins.tsv.gz", sep="\t", index=False)
    pd.DataFrame(cal).to_csv(f"{OUT}/calibration.tsv", sep="\t", index=False)

    # ---- genes inherit the bin of their midpoint, exactly as atac_09 and the CNA focal test
    gpath = f"{A}/core_group_freq_focal_short_test/seed_1/step2_genes.tsv.gz"
    if os.path.exists(gpath):
        # NOTE (23/12/2026): step2_genes.tsv.gz carries chr/start/end and NO binID - the first run
        # crashed here on KeyError: 'binID'. Map genes exactly as atac_09 does (the gene inherits the
        # bin of its MIDPOINT, merged on chr+idx), so the two gene tables stay row-for-row comparable.
        G = pd.read_csv(gpath, sep="\t", dtype={"chr": str})[
            ["chr", "start", "end", "ensg", "gene", "cgc_A", "cgc_D", "intogen"]]
        G["idx"] = (G["start"] + G["end"]) // 2 // a.window + 1
        n_all = len(G)
        Bk = B.copy()
        Bk["chr"] = Bk["binID"].str.split("_").str[0]
        Bk["idx"] = Bk["binID"].str.split("_").str[1].astype(int)
        GG = G.merge(Bk, on=["chr", "idx"], how="inner")
        log(f"genes: {n_all:,} protein-coding; {len(GG):,} with a tested midpoint bin")
        for layer in LAYERS:                       # BH over GENES, per layer x direction, as atac_09
            for d in ("excess", "deficit"):
                GG[f"q_{d}_{layer}"] = bh(GG[f"p_{d}_{layer}"].to_numpy(float))
        GG.to_csv(f"{OUT}/atac_null_genes.tsv.gz", sep="\t", index=False)
        for layer in LAYERS:
            n = int((GG[f"q_excess_{layer}"] < a.fdr).sum())
            log(f"{layer}: genes with q_excess < {a.fdr}: {n:,} of {len(GG):,}")
    else:
        log(f"WARNING: {gpath} not found; gene-level table not written")

    log(f"written {OUT}/atac_null_bins.tsv.gz, calibration.tsv, atac_null_reps_<layer>.npz")
    _log.close()


def bh(pv):
    """Benjamini-Hochberg over the finite entries; NaN stays NaN (np.minimum.accumulate spreads it)."""
    pv = np.asarray(pv, float)
    q = np.full(pv.size, np.nan)
    m = np.isfinite(pv)
    x = pv[m]; n = x.size
    if n == 0:
        return q
    o = np.argsort(x)
    adj = np.empty(n)
    adj[o] = np.clip(np.minimum.accumulate((x[o] * n / np.arange(1, n + 1))[::-1])[::-1], 0, 1)
    q[m] = adj
    return q


if __name__ == "__main__":
    main()
