#!/usr/bin/env python
"""
Driver calling with the POOLED background (06/12/2026, Gab: "implement driver calling with the pooled background").
Turns the held-out synonymous predictions of pilot_pooled_background.py into an "oof_predictions" file that
gene_level_drivers_classes.py reads unchanged (run it with --exposure wsites).

Why one syn model is enough for every class: the context weights of context_weighted_sites.py are relative to the mean
synonymous rate of the cohort (weight_k = syn rate of context k / mean syn rate), the same weights for every class. So
    rate[b] = mu_syn[b] / wsites_syn[b]       (held-out neutral mutations per weighted site in bin b)
is a regional neutral rate that applies to any class: the neutral expectation of class c in gene g is
    E[g, c] = sum over bins of rate[b] x wsites[g, c, b]
which is what gene_level_drivers_classes.py computes when it gets pred[b, c] = rate[b] x wsites_c[b] and --exposure wsites
(it divides pred by wsites_c[b] and multiplies by the gene's weighted sites). Expectation = no selection on any class
(dN/dS = 1): missense / truncating excess over it is the selection signal, as in the existing decoding.
  mu_syn = held-out (leave-one-chromosome-out) mean of the chosen model: the bin's chromosome was not used to fit it.
  The pooled run's syn exposure is wsites_syn (x n_neutral / n_cases with --syn_counts syn_neutral, which keeps the rate
  per weighted site per patient of the whole cohort); checked against --wsites_bin when no syn_counts were used.
  --model: a model column of heldout_predictions.tsv.gz without "mu_" (axis_partial, axis_transfer, axis_only,
  alone_ridge_<lambda>, ...), or "best_alone" = the alone ridge with the highest held-out deviance explained on syn in
  heldout_deviance.tsv (the reference without pooling; chosen on the same held-out data as axis_partial's settings,
  equally optimistic).
  --rate_scale multiplies the rate (1 = none). For runs with --thin_layer syn --thin_frac f use 1/f, otherwise the
  expectation is f times too small (the decoding does not rescale the "model" expectation).
Bins: only the pooled run's syn rows (cds_bp >= 500, wsites_syn > 0); genes partly in other bins are extrapolated by
gene_level_drivers_classes.py from the covered part (below --min_cov: no score), as with the per-class pilot.
Inputs : --pooled_dir (output of pilot_pooled_background.py), --wsites_bin (bin_weighted_sites.tsv of the same
         resolution, the one given to the pooled run as --exposure_file), --model, --rate_scale
Output : --out (tsv: omic, binID, pred, rate) with omic mut_syn / mut_mis / mut_trunc
Usage  : python make_pooled_background_oof.py --pooled_dir analyses/v4/BRCA/1000000bp/pooled_background_yardstick \
             --wsites_bin analyses/v4/BRCA/1000000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv \
             --model axis_partial --out analyses/v4/BRCA/1000000bp/pooled_drivers/axis_partial/oof_predictions.tsv
         then gene_level_drivers_classes.py --oof <that file> --exposure wsites --wsites_bin <same> \
             --wsites_gene <context_weighted_sites_pooled>/gene_bin_weighted_sites.tsv ... (other arguments as usual)
"""
import argparse, os, sys
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--pooled_dir", required=True)
p.add_argument("--wsites_bin", required=True)
p.add_argument("--model", required=True)
p.add_argument("--rate_scale", type=float, default=1.0)
p.add_argument("--out", required=True)
a = p.parse_args()
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)

P = pd.read_csv(f"{a.pooled_dir}/heldout_predictions.tsv.gz", sep="\t", dtype={"binID": str, "chr": str})
P = P[P["layer"] == "syn"].copy()
model = a.model
if model == "best_alone":
    T = pd.read_csv(f"{a.pooled_dir}/heldout_deviance.tsv", sep="\t")
    t = T[(T["layer"] == "syn") & T["model"].str.startswith("alone")].set_index("model")["dev_explained"]
    model = t.idxmax()
    print(f"best_alone = {model} (held-out deviance explained on syn {t.max():.4f})")
col = f"mu_{model}"
if col not in P.columns:
    sys.exit(f"ERROR: {col} not in {a.pooled_dir}/heldout_predictions.tsv.gz; available: "
             f"{[c[3:] for c in P.columns if c.startswith('mu_')]}")
if P[col].isna().any() or (P[col] <= 0).any():
    sys.exit(f"ERROR: {col} has {int(P[col].isna().sum())} NA and {int((P[col] <= 0).sum())} non-positive values")

W = pd.read_csv(a.wsites_bin, sep="\t", dtype={"binID": str}).set_index("binID")
missing = int((~P["binID"].isin(W.index)).sum())
if missing:
    sys.exit(f"ERROR: {missing} syn bins of the pooled run are not in {a.wsites_bin} (different resolution?)")
w = W.loc[P["binID"]]
# exposure check: equal to wsites_syn unless the run used --syn_counts syn_neutral (then <= wsites_syn)
ratio = P["exposure"].to_numpy() / w["wsites_syn"].to_numpy()
print(f"exposure / wsites_syn over {len(P)} syn bins: min {ratio.min():.4f}, median {np.median(ratio):.4f}, "
      f"max {ratio.max():.4f} (1 = plain wsites_syn; < 1 = copy-neutral share with --syn_counts syn_neutral)")
if ratio.max() > 1 + 1e-6:
    sys.exit("ERROR: exposure above wsites_syn: --wsites_bin is not the exposure file of this pooled run")

rate = P[col].to_numpy() / P["exposure"].to_numpy() * a.rate_scale
out = pd.concat([pd.DataFrame({"omic": f"mut_{c}", "binID": P["binID"].to_numpy(),
                               "pred": rate * w[f"wsites_{c}"].to_numpy(), "rate": rate})
                 for c in ("syn", "mis", "trunc")], ignore_index=True)
out.to_csv(a.out, sep="\t", index=False)
print(f"model {model}, rate_scale {a.rate_scale}: {len(P)} bins; neutral rate per weighted site median {np.median(rate):.3g} "
      f"(range {rate.min():.3g}-{rate.max():.3g}); expected syn total {out.loc[out['omic'] == 'mut_syn', 'pred'].sum():.0f} "
      f"vs observed {P['observed'].sum():.0f} on these bins; written {a.out}")
