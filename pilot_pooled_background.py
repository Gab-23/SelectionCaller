#!/usr/bin/env python
"""
BURNER (04/12/2026, Gab) - decisive test of the pooled ("blank canvas") background at 1 Mb: does a background SHARED
across alteration types (core + shrunk layer modules) predict each layer's neutral events on held-out chromosomes
better than a background fitted on that layer alone?

Layers (neutral events only, choices of Gab 04/12/2026):
  syn       synonymous mutations per bin (mut_n_syn); exposure = context-weighted synonymous sites (wsites_syn)
  cna_gain  patients with >= 1 breakpoint of a GAIN segment in the bin
  cna_loss  patients with >= 1 breakpoint of a LOSS segment in the bin
            altered segment = n_probes > 50 and |seg_mean| > 0.2 (same strict thresholds as filter_GDC_CNA_data.R);
            breakpoints = start and end of the altered segment, except the first start / last end of each
            chromosome of a patient (chromosome ends, not breakpoints); ALL breakpoints used (no neutrality filter);
            exposure = n patients x mean array probes in the bin (probe density estimated from n_probes of the
            unfiltered segments, spread uniformly along each segment, averaged over patients)

Model (penalised Poisson GLM on the stacked rows bin x layer, log link):
  log mu[i,l] = log exposure[i,l] + alpha_l + x_i . beta_core + x_i . delta_l
  - alpha_l   layer intercept (not penalised)
  - beta_core shared background (small fixed ridge, CORE_RIDGE, only for numerical stability)
  - delta_l   layer module, ridge penalty lambda_module: lambda -> infinity = core only (every layer the same),
              larger lambda = stronger pooling. The fit "alone" (one GLM per layer) is the no-pooling reference.
  - rows weighted so that every layer has the same total weight (Gab: equal per layer), mean weight 1.
  Poisson, not negative binomial: the dispersion does not change the fitted mean much and the comparison is on the
  mean (held-out Poisson deviance); NB matters later for the tests, not here.
Features: same rules as pilot_interaction_identity.py (--gene_na_to_zero always on; distance NA -> 2 Mb; drop >= 50% NA
  and constant columns; Hi-C eigenvectors oriented by GC per chromosome; targets, exposures and dist.to.closest.OG/TSG
  excluded). For the LINEAR model: distances log10(1 + d), every feature then z-scored on the training chromosomes;
  remaining NA -> 0 after z-scoring (= training mean), counted in the log.
NOTE (04/12/2026, Gab, after the first run): the fit "alone" had only the fixed ridge CORE_RIDGE, so it overfitted
  and the comparison favoured pooling (more shrinkage, not necessarily sharing). Now "alone" is fitted with the ridge on
  its features tuned over the SAME grid as the modules (alone_ridge_<x>; alone_ridge_1 = the old "alone"), and the
  summary compares the best alone with the best pooled fit per layer (both chosen on the held-out data: optimistic
  in the same way). Held-out predictions and per-chromosome deviances are saved to find where a layer breaks.
NOTE (04/12/2026, Gab, after the second run): the additive core above has ONE sign for every layer, so a layer running
  opposite to the others (syn vs CNA) can only escape through a large module, which the single lambda punishes; and one
  lambda for all layers forces all-or-nothing pooling. Added the model "axis_partial" (partial pooling towards a SIGNED
  shared axis, one lambda per layer):
    log mu[i,l] = log exposure[i,l] + alpha_l + gamma_l * s_i + x_i . delta_l,     s_i = x_i . beta
  - s        shared axis (one score per bin), sd(s) = 1 on the training rows, sign fixed by gamma_syn > 0
  - gamma_l  sign and strength of layer l on the axis (not penalised)
  - delta_l  how far layer l departs from its signed axis, ridge lambda_l * ||delta_l||^2: large lambda_l = the layer
             leans on the shared axis (it pools), small lambda_l = it behaves almost alone
  - beta     small fixed ridge CORE_RIDGE (stability with collinear features), as beta_core
  Fit: alternating penalised Poisson GLMs (beta fixed -> per layer alpha, gamma, delta; then alpha, gamma, delta fixed
  -> beta on all rows with equal per-layer weights), until the penalised objective stops changing; 3 starts per fit
  (beta from the ridge fit of each layer alone), best training objective kept.
  Choice of (lambda_syn, lambda_gain, lambda_loss): coordinate search on the held-out data (leave one chromosome out)
  over the --lambdas grid, criterion = mean held-out deviance explained over the layers (equal per layer); start at the
  middle of the grid, one layer at a time, until a full pass changes nothing (max --axis_passes passes). The full grid
  (n_lambdas^3 triples) is too slow at this size; coordinate search may miss a better triple (reported in the log).
  Chosen on the held-out data like the best alone and best pooled fits: optimistic in the same way.
NOTE (04/12/2026, Gab, after the first axis_partial run): with the fixed ridge CORE_RIDGE = 1 on beta the alternating
  fit did not converge on real data (most starts hit the round limit: slow creep of beta along nearly collinear
  predictors, X'X condition number ~1e6; total_n_ohnologs and its _trans version got +-2.7). The ridge on beta is now
  TUNED: a 4th coordinate of the search over --beta_ridges (start 1e4 if in the grid), and the round limit is
  --axis_max_rounds (300). Diagnosis on the BRCA data: ridge 1e4 converges in ~50 rounds and the axis loads on
  25_Quies / GC / promoter states instead of the ohnolog pair. CORE_RIDGE is unchanged for the other models.
NOTE (04/12/2026, Gab, after the axis2 run): two options, both off by default (default = previous behaviour).
  --layer_weighting events: each layer's rows weighted by 1 / (the layer's training events), mean weight 1, so every
    layer has an equal say in the SHARED parameters (beta, and the core of the old pooled model) whatever its event
    volume (default "rows": equal total weight per layer by rows, as before). Within one layer the weight is a constant
    and only rescales lambda_l, which is tuned. Not divided by the overdispersion (that would be inverse-variance
    weighting, a different goal). Alone fits are unweighted, as before.
  --thin_layer L --thin_frac f: binomial thinning of layer L's counts (each event kept with probability f, seed
    --thin_seed), to make one layer data-poor on purpose. Every model is FITTED on the thinned counts with exposure x f
    for that layer (so its rate stays on the full-data scale) and SCORED on the held-out chromosomes against the FULL
    counts and exposure. Question: does borrowing the shared axis help a layer more as it gets data-poorer?
NOTE (04/12/2026, Gab: "compute the yardstick and implement 1, 2, 3"):
  YARDSTICK - how much of each layer's own background does the shared axis carry? At the chosen axis_partial setting,
    on the same held-out chromosomes, two models per target layer l (only alpha_l and gamma_l are fitted on layer l,
    unpenalised; NO module, delta_l = 0):
      axis_transfer  the axis (beta) is fitted on the OTHER layers only (axis_partial with their lambdas and the chosen
                     beta ridge), then alpha_l, gamma_l on layer l's training rows: transfer to a layer whose own
                     background is never used for the direction
      axis_only      the axis of the full axis_partial fit (all layers) with layer l's module dropped
    share = dev_explained(model) / dev_explained(best alone) (the layer's own neutral-trained background), in
    yardstick.tsv. Both models are also rows of heldout_deviance.tsv.
  (1) DOSAGE-FREE SYN: --syn_counts <table from make_copy_neutral_syn_counts.py> replaces mut_n_syn:
      --syn_count_column syn_neutral  synonymous mutations of the patients copy-neutral in the bin, exposure =
                                      wsites_syn x n_neutral / n_cases (rate on the per-patient scale of the cohort)
      --syn_count_column syn_all      same definition and patients, no dosage removal (control: separates the effect of
                                      the new count definition from the effect of removing dosage)
      syn rows also need n_neutral >= --min_neutral_patients (both columns, so the two runs use the same rows).
  (2) --axis_rank K (default 1 = the model above): K shared axes, s_ik = x_i . beta_k,
      log mu[i,l] = log E + alpha_l + sum_k gamma_lk s_ik + x_i . delta_l. Identifiability: the axes are whitened
      (uncorrelated, sd 1 on the training rows), rotated so that the gamma columns are orthogonal and ordered by size
      (SVD of gamma), and gamma_syn,k >= 0 (with a syn layer first). K = 1 gives the previous model exactly. With 3
      layers, rank 2 still constrains: every predictor's 3 layer effects (axis part) lie in one common plane.
  (3) finer resolution: no code change (--bin_size 100000 with the 100 kb dataset and weighted sites).
Validation: leave one chromosome out. Per layer: held-out deviance explained = 1 - dev(model) / dev(layer intercept +
  exposure only, fitted on the training chromosomes).

Outputs in --out_dir:
  heldout_deviance.tsv  cohort, layer, model (alone_ridge_<x> / pooled_lambda_<x> / core_only), dev_model, dev_null,
                        dev_explained (summed over the held-out chromosomes)
  heldout_deviance_by_chr.tsv  same, per held-out chromosome (NOTE 04/12/2026)
  heldout_predictions.tsv.gz   per row (bin x layer): binID, layer, chr, observed, exposure, held-out mean of every
                        model and of the null (NOTE 04/12/2026)
  module_size.tsv       per lambda and layer: ||delta_l|| / ||beta_core|| (full data fit): how far a layer departs
  coefficients.tsv      full-data coefficients (core and modules) per lambda
  layer_counts.tsv      per bin: counts and exposures of the three layers (to check the inputs)
  heldout_deviance_axis.tsv  axis_partial: every setting (3 lambdas + beta ridge) tried by the coordinate search, held-out deviance
                        explained per layer and their mean (NOTE 04/12/2026)
  axis_parameters.tsv   axis_partial, full-data fit at the chosen triple: per layer lambda_l, alpha_l, gamma_l,
                        ||delta_l||, ||delta_l|| / ||gamma_l beta|| (NOTE 04/12/2026)
  axis_coefficients.tsv per feature: beta (axis loading), Spearman correlation of s with the feature, delta_l per
                        layer (NOTE 04/12/2026)
  yardstick.tsv         per layer: dev explained of best alone, axis_transfer, axis_only and their shares (NOTE 04/12/2026)
  (with --axis_rank K > 1: gamma / beta / spearman_s_feature are axis 1; gamma_k, beta_k, spearman_s<k>_feature added)
  (heldout_deviance.tsv, heldout_deviance_by_chr.tsv and heldout_predictions.tsv.gz also contain axis_partial at the
   chosen triple)
  log.txt
Usage (cluster, pilot env, from the project root):
  python pilot_pooled_background.py --cohort BRCA \
      --dataset data/feature_matrix/<1 Mb dataset of the cohort> \
      --exposure_file analyses/v4/BRCA/1000000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv \
      --segments resources/GDC/CNAs/aggregated/BRCA_female.bed \
      --out_dir analyses/v4/BRCA/1000000bp/pooled_background
  NOTE (04/12/2026): add --syn_counts analyses/v4/BRCA/1000000bp/copy_neutral_syn/syn_counts.tsv
  [--syn_count_column syn_all] for the dosage-free syn layer (table from make_copy_neutral_syn_counts.py),
  --axis_rank 2 for two shared axes; 100 kb: the 100 kb dataset and weighted sites with --bin_size 100000.
"""
import argparse, os, sys, time
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--cohort", required=True)
p.add_argument("--dataset", required=True)
p.add_argument("--exposure_file", required=True, help="bin_weighted_sites.tsv (wsites_syn) at the same resolution")
p.add_argument("--segments", required=True, help="UNFILTERED GDC segments (chr start end n_probes seg_mean sample)")
p.add_argument("--bin_size", type=int, default=1_000_000)
p.add_argument("--min_probes", type=float, default=50)
p.add_argument("--min_abs_seg_mean", type=float, default=0.2)
p.add_argument("--min_exonic_bp", type=float, default=500, help="syn rows: bins with cds_bp below this are dropped")
p.add_argument("--lambdas", type=float, nargs="+", default=[1, 10, 100, 1000, 10000, 100000, 1000000],
               help="ridge penalties of the layer modules (on the weighted deviance scale, z-scored features)")
p.add_argument("--axis_passes", type=int, default=3,
               help="axis_partial: max passes of the coordinate search over the per-layer lambdas (NOTE 04/12/2026)")
p.add_argument("--beta_ridges", type=float, nargs="+", default=[1, 100, 10000, 1000000],
               help="axis_partial: grid of the ridge on the axis direction beta, tuned (NOTE 04/12/2026)")
p.add_argument("--axis_max_rounds", type=int, default=300,
               help="axis_partial: max rounds of the alternating fit (NOTE 04/12/2026; was 100)")
p.add_argument("--layer_weighting", choices=["rows", "events"], default="rows",
               help="stacked fits: rows = equal total weight per layer (before); events = weight 1 / layer events "
                    "(equal say in the shared parameters) (NOTE 04/12/2026)")
p.add_argument("--thin_layer", default=None, help="layer to thin (syn, cna_gain, cna_loss); none by default")
p.add_argument("--thin_frac", type=float, default=1.0, help="share of the layer's events kept (binomial thinning)")
p.add_argument("--thin_seed", type=int, default=1)
# NOTE (04/12/2026): dosage-free syn counts and rank of the shared axis, see header
p.add_argument("--syn_counts", default=None,
               help="per-bin table from make_copy_neutral_syn_counts.py (binID, syn_all, syn_neutral, n_cases, n_neutral)")
p.add_argument("--syn_count_column", choices=["syn_neutral", "syn_all"], default="syn_neutral")
p.add_argument("--min_neutral_patients", type=int, default=20,
               help="with --syn_counts: syn rows need at least this many copy-neutral patients")
p.add_argument("--axis_rank", type=int, default=1, help="number of shared axes (1 = the original axis_partial)")
p.add_argument("--out_dir", required=True)
a = p.parse_args()
os.makedirs(a.out_dir, exist_ok=True)

CORE_RIDGE = 1.0   # fixed small ridge on beta_core (numerical stability with collinear features); not tuned
LAYERS = ["syn", "cna_gain", "cna_loss"]
if a.thin_layer is not None and (a.thin_layer not in LAYERS or not 0 < a.thin_frac <= 1):
    sys.exit(f"ERROR: --thin_layer must be one of {LAYERS} and --thin_frac in (0, 1]; got {a.thin_layer}, {a.thin_frac}")
if not 1 <= a.axis_rank <= len(LAYERS) - 1:
    sys.exit(f"ERROR: --axis_rank must be between 1 and {len(LAYERS) - 1} (rank {len(LAYERS)} = no constraint); "
             f"got {a.axis_rank}")
t0 = time.time()
log_file = open(f"{a.out_dir}/log.txt", "w")


def log(msg):
    line = f"[{time.time() - t0:.0f}s] {msg}"
    print(line, flush=True)
    log_file.write(line + "\n"); log_file.flush()


log(f"settings: {vars(a)}; CORE_RIDGE {CORE_RIDGE}")

# ======================================== features (same rules as the pilots) ========================================
D = pd.read_csv(a.dataset, sep="\t")
W = pd.read_csv(a.exposure_file, sep="\t", dtype={"binID": str})
if "wsites_syn" not in W.columns:
    sys.exit(f"ERROR: {a.exposure_file} has no wsites_syn column (expected bin_weighted_sites.tsv)")
D = D.merge(W[["binID", "wsites_syn"]], on="binID", how="left")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
VALIDATION_ONLY = [c for c in ("dist.to.closest.OG", "dist.to.closest.TSG") if c in D.columns]
EXPOSURE = [c for c in D.columns if c.startswith(("sites_", "wsites_"))]
FEATS = [c for c in D.columns if c not in ALT + VALIDATION_ONLY + EXPOSURE + ["cds_bp", "binID", "chr", "idx"]]
gene_level = [c for c in FEATS
              if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                       "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in gene_level:
    D[c] = D[c].fillna(0)
dist_cols = [c for c in FEATS if c.startswith("dist")]
for c in dist_cols:
    D[c] = D[c].fillna(2e6)
too_many_na = [c for c in FEATS if D[c].isna().mean() >= 0.5]
constant = [c for c in FEATS if c not in too_many_na and D[c].nunique() <= 1]
FEATS = [c for c in FEATS if c not in too_many_na + constant]
log(f"{len(D)} bins, {len(FEATS)} features; gene-level NA -> 0 in {len(gene_level)}; dropped {len(too_many_na)} "
    f"with >= 50% NA {too_many_na}, {len(constant)} constant {constant}")
eig = [c for c in FEATS if c.startswith("eigen_")]
if eig and "GC_content" in FEATS:
    for ch, rows in D.groupby("chr").groups.items():
        for c in eig:
            r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0:
                D.loc[rows, c] = -D.loc[rows, c]
# linear model: distances on a log scale (they span 0 - 2 Mb or the whole chromosome, very skewed)
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = np.log10(1 + D[c])

# ======================================== CNA breakpoints and probe density ==========================================
S = pd.read_csv(a.segments, sep="\t", header=None, names=["chr", "start", "end", "n_probes", "seg_mean", "sample"])
S["chr"] = S["chr"].astype(str).str.replace("chr", "", regex=False)
S = S.sort_values(["sample", "chr", "start"]).reset_index(drop=True)
n_patients = S["sample"].nunique()
log(f"segments: {len(S)} in {n_patients} patients ({a.segments})")
grp = S.groupby(["sample", "chr"])
S["first_of_chr"] = grp.cumcount() == 0
S["last_of_chr"] = grp.cumcount(ascending=False) == 0
altered = (S["n_probes"] > a.min_probes) & (S["seg_mean"].abs() > a.min_abs_seg_mean)
log(f"altered segments (n_probes > {a.min_probes}, |seg_mean| > {a.min_abs_seg_mean}): {int(altered.sum())} "
    f"(gain {int((altered & (S['seg_mean'] > 0)).sum())}, loss {int((altered & (S['seg_mean'] < 0)).sum())})")
bp_rows = []
for side, pos_col, skip_col in (("start", "start", "first_of_chr"), ("end", "end", "last_of_chr")):
    m = altered & ~S[skip_col]
    bp_rows.append(pd.DataFrame({"sample": S.loc[m, "sample"], "chr": S.loc[m, "chr"], "pos": S.loc[m, pos_col],
                                 "layer": np.where(S.loc[m, "seg_mean"] > 0, "cna_gain", "cna_loss")}))
BP = pd.concat(bp_rows, ignore_index=True)
n_chr_ends = int((altered & S["first_of_chr"]).sum() + (altered & S["last_of_chr"]).sum())
# bin index as in the backbone: bin k covers [(k - 1) * size, k * size)
BP["binID"] = BP["chr"] + "_" + (BP["pos"] // a.bin_size + 1).astype(int).astype(str)
# one event per patient, layer and bin (two adjacent altered segments share one boundary; per-patient counts)
n_before = len(BP)
BP = BP.drop_duplicates(["sample", "layer", "binID"])
log(f"breakpoints: {n_before} (chromosome ends excluded: {n_chr_ends}); {len(BP)} after one per patient x layer x bin")
cna_counts = BP.groupby(["binID", "layer"]).size().unstack(fill_value=0).reindex(columns=["cna_gain", "cna_loss"],
                                                                                   fill_value=0)

# probe density: each segment's probes spread uniformly along it, summed per bin, averaged over patients
seg_first = (S["start"] // a.bin_size).astype(int).to_numpy()
seg_last = ((S["end"] - 1) // a.bin_size).astype(int).to_numpy()
n_span = seg_last - seg_first + 1
rep = np.repeat(np.arange(len(S)), n_span)
k = np.concatenate([np.arange(f, l + 1) for f, l in zip(seg_first, seg_last)])
ov_start = np.maximum(S["start"].to_numpy()[rep], k * a.bin_size)
ov_end = np.minimum(S["end"].to_numpy()[rep], (k + 1) * a.bin_size)
seg_len = (S["end"] - S["start"]).clip(lower=1).to_numpy()[rep]
probes_in_bin = S["n_probes"].to_numpy()[rep] * np.clip(ov_end - ov_start, 0, None) / seg_len
P = pd.DataFrame({"binID": S["chr"].to_numpy()[rep] + "_" + (k + 1).astype(str), "probes": probes_in_bin})
probe_density = P.groupby("binID")["probes"].sum() / n_patients

D["cna_gain"] = D["binID"].map(cna_counts["cna_gain"]).fillna(0)
D["cna_loss"] = D["binID"].map(cna_counts["cna_loss"]).fillna(0)
D["probe_density"] = D["binID"].map(probe_density).fillna(0)
n_bp_outside = int(len(BP) - D[["cna_gain", "cna_loss"]].to_numpy().sum())
log(f"breakpoint events outside the dataset bins (blacklisted / filtered bins): {n_bp_outside}")

# ======================================== stacked rows (bin x layer) ================================================
rows = []
syn_ok = (D["cds_bp"] >= a.min_exonic_bp) & (D["wsites_syn"] > 0) & D["mut_n_syn"].notna()
log(f"syn rows: {int(syn_ok.sum())} of {len(D)} bins (cds_bp >= {a.min_exonic_bp}, wsites_syn > 0, count not NA)")
D["syn_used"], D["syn_exposure"] = D["mut_n_syn"], D["wsites_syn"]
if a.syn_counts is not None:
    # NOTE (04/12/2026): dosage-free syn (see header); same rows for syn_neutral and syn_all
    SC = pd.read_csv(a.syn_counts, sep="\t", dtype={"binID": str})
    missing_cols = {"binID", "syn_all", "syn_neutral", "n_cases", "n_neutral"} - set(SC.columns)
    if missing_cols:
        sys.exit(f"ERROR: {a.syn_counts} lacks columns {sorted(missing_cols)} (expected make_copy_neutral_syn_counts.py output)")
    SC = D[["binID"]].merge(SC, on="binID", how="left")
    in_table = SC["n_neutral"].notna().to_numpy()
    enough = (SC["n_neutral"] >= a.min_neutral_patients).to_numpy()
    n_before = int(syn_ok.sum())
    syn_ok = syn_ok & in_table & enough
    log(f"--syn_counts {a.syn_counts}, column {a.syn_count_column}: syn rows {n_before} -> {int(syn_ok.sum())} "
        f"(dropped {int((~in_table & (D['cds_bp'] >= a.min_exonic_bp)).sum())} bins absent from the table, and bins "
        f"with < {a.min_neutral_patients} copy-neutral patients); pipeline mut_n_syn on these rows "
        f"{D.loc[syn_ok, 'mut_n_syn'].sum():.0f}, table syn_all {SC.loc[syn_ok, 'syn_all'].sum():.0f}, "
        f"syn_neutral {SC.loc[syn_ok, 'syn_neutral'].sum():.0f}")
    D["syn_used"] = SC[a.syn_count_column].to_numpy(float)
    if a.syn_count_column == "syn_neutral":
        # only n_neutral of the n_cases patients can contribute events: exposure scaled by that share
        D["syn_exposure"] = D["wsites_syn"] * (SC["n_neutral"] / SC["n_cases"]).to_numpy()
rows.append(pd.DataFrame({"bin": np.where(syn_ok)[0], "layer": "syn", "y": D.loc[syn_ok, "syn_used"].to_numpy(),
                          "exposure": D.loc[syn_ok, "syn_exposure"].to_numpy()}))
cna_ok = D["probe_density"] > 0
log(f"CNA rows: {int(cna_ok.sum())} of {len(D)} bins (probe density > 0); exposure = {n_patients} patients x probes")
for layer in ("cna_gain", "cna_loss"):
    rows.append(pd.DataFrame({"bin": np.where(cna_ok)[0], "layer": layer, "y": D.loc[cna_ok, layer].to_numpy(),
                              "exposure": n_patients * D.loc[cna_ok, "probe_density"].to_numpy()}))
R = pd.concat(rows, ignore_index=True)
R["chr"] = D["chr"].to_numpy()[R["bin"]]
# NOTE (04/12/2026): y / exposure are what the models are FITTED on; y_full / exposure_full what they are SCORED on.
# Identical unless --thin_layer is given.
R["y_full"], R["exposure_full"] = R["y"].astype(float), R["exposure"].astype(float)
if a.thin_layer is not None:
    m_thin = (R["layer"] == a.thin_layer).to_numpy()
    rng_thin = np.random.default_rng(a.thin_seed)
    R["y"] = R["y"].astype(float)
    R.loc[m_thin, "y"] = rng_thin.binomial(R.loc[m_thin, "y"].astype(int).to_numpy(), a.thin_frac).astype(float)
    R.loc[m_thin, "exposure"] = R.loc[m_thin, "exposure"] * a.thin_frac   # keeps the fitted rate on the full scale
    log(f"THINNING: {a.thin_layer} counts kept with probability {a.thin_frac} (seed {a.thin_seed}): "
        f"{R.loc[m_thin, 'y_full'].sum():.0f} -> {R.loc[m_thin, 'y'].sum():.0f} events for fitting; scoring on the full counts")
D[["binID", "mut_n_syn", "wsites_syn", "syn_used", "syn_exposure", "cna_gain", "cna_loss", "probe_density"]].to_csv(
    f"{a.out_dir}/layer_counts.tsv", sep="\t", index=False)
for layer in LAYERS:
    m = R["layer"] == layer
    log(f"  {layer}: {int(m.sum())} rows, {R.loc[m, 'y'].sum():.0f} events, mean {R.loc[m, 'y'].mean():.2f} per bin")
X_all = D[FEATS].to_numpy(float)
n_feat = len(FEATS)


# ======================================== penalised Poisson GLM (Newton / IRLS) =====================================
def fit_poisson(Z, y, offset, weight, penalty, max_iter=100, tol=1e-8, b_init=None):
    """Maximise sum w (y eta - exp(eta)) - 0.5 b' diag(penalty) b with eta = offset + Z b. Newton steps with step
    halving; returns b. penalty: one value per column of Z (0 = not penalised). b_init: optional start (NOTE 04/12/2026,
    used by the alternating fit of axis_partial; without it the start is as before)."""
    def objective(b_, eta_):
        return np.sum(weight * (y * eta_ - np.exp(eta_))) - 0.5 * np.sum(penalty * b_ ** 2)
    # start: layer intercepts (the unpenalised first columns, one per row) at the overall mean log rate; avoids overflow
    b = np.zeros(Z.shape[1])
    b[:int(np.sum(penalty == 0))] = np.log(max((weight * y).sum(), 1e-12) / (weight * np.exp(offset)).sum())
    if b_init is not None:
        b = np.array(b_init, dtype=float)
    eta = offset + Z @ b
    obj = objective(b, eta)
    for _ in range(max_iter):
        mu = np.exp(eta)
        grad = Z.T @ (weight * (y - mu)) - penalty * b
        hess = (Z * (weight * mu)[:, None]).T @ Z + np.diag(penalty)
        step = np.linalg.solve(hess, grad)
        t = 1.0
        while True:
            b_new = b + t * step
            eta_new = offset + Z @ b_new
            obj_new = objective(b_new, eta_new)
            if obj_new >= obj - 1e-10 or t < 1e-6:
                break
            t /= 2
        converged = abs(obj_new - obj) < tol * (abs(obj) + 1)
        b, eta, obj = b_new, eta_new, obj_new
        if converged:
            return b
    log(f"  WARNING: Newton did not converge in {max_iter} iterations (objective {obj:.4g})")
    return b


def deviance_poisson(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def design(Xz, layer_idx, layers_in, with_modules):
    """Columns: one intercept per layer, core features, then (optionally) one block of features per layer (module)."""
    n = len(layer_idx)
    L = len(layers_in)
    inter = np.zeros((n, L))
    inter[np.arange(n), layer_idx] = 1
    blocks = [inter, Xz]
    if with_modules:
        for l in range(L):
            blocks.append(Xz * (layer_idx == l)[:, None])
    return np.hstack(blocks)


def penalties(L, lam_module, with_modules):
    pen = [np.zeros(L), np.full(n_feat, CORE_RIDGE)]
    if with_modules:
        pen.append(np.full(L * n_feat, lam_module))
    return np.concatenate(pen)


def layer_weights(layer_idx, L, y):
    """rows (default): equal total weight per layer, mean weight 1 (Gab 04/12/2026: weight, do not undersample).
    events (NOTE 04/12/2026): weight 1 / (layer's events in these rows), mean weight 1 -> equal say in shared parameters."""
    n = len(layer_idx)
    if a.layer_weighting == "rows":
        counts = np.bincount(layer_idx, minlength=L)
        return n / (L * counts[layer_idx])
    events = np.bincount(layer_idx, weights=y, minlength=L)
    if np.any(events <= 0):
        sys.exit(f"ERROR: --layer_weighting events: a layer has no events in the training rows ({events})")
    w = 1.0 / events[layer_idx]
    return w * n / w.sum()


def zscore(train_X, other_X):
    mean = np.nanmean(train_X, axis=0)
    sd = np.nanstd(train_X, axis=0)
    sd[sd == 0] = 1
    zt, zo = (train_X - mean) / sd, (other_X - mean) / sd
    n_na = int(np.isnan(zt).sum() + np.isnan(zo).sum())
    return np.nan_to_num(zt), np.nan_to_num(zo), n_na


ALONE_MODELS = [f"alone_ridge_{lam:g}" for lam in a.lambdas]          # NOTE (04/12/2026): tuned ridge, see header
POOLED_MODELS = [f"pooled_lambda_{lam:g}" for lam in a.lambdas]
MODELS = ALONE_MODELS + POOLED_MODELS + ["core_only"]


def fit_and_predict(R_tr, R_te):
    """Fit every model on the training rows and return the held-out mean per model (array per model, rows of R_te)."""
    Xtr_raw, Xte_raw = X_all[R_tr["bin"].to_numpy()], X_all[R_te["bin"].to_numpy()]
    Xtr, Xte, n_na = zscore(Xtr_raw, Xte_raw)
    ltr = R_tr["layer"].map({l: i for i, l in enumerate(LAYERS)}).to_numpy()
    lte = R_te["layer"].map({l: i for i, l in enumerate(LAYERS)}).to_numpy()
    ytr, offtr = R_tr["y"].to_numpy(float), np.log(R_tr["exposure"].to_numpy())
    offte = np.log(R_te["exposure_full"].to_numpy())      # NOTE (04/12/2026): scoring exposure (= exposure if no thinning)
    w = layer_weights(ltr, len(LAYERS), ytr)
    pred = {}
    # alone: one GLM per layer (intercept + features), ridge on the features tuned over the same grid as the modules
    # (NOTE 04/12/2026; before: fixed CORE_RIDGE only)
    for lam in a.lambdas:
        mu = np.full(len(R_te), np.nan)
        for l in range(len(LAYERS)):
            mtr, mte = ltr == l, lte == l
            Ztr = design(Xtr[mtr], np.zeros(mtr.sum(), int), [LAYERS[l]], False)
            pen = np.concatenate([[0.0], np.full(n_feat, lam)])
            b = fit_poisson(Ztr, ytr[mtr], offtr[mtr], np.ones(mtr.sum()), pen)
            mu[mte] = np.exp(offte[mte] + design(Xte[mte], np.zeros(mte.sum(), int), [LAYERS[l]], False) @ b)
        pred[f"alone_ridge_{lam:g}"] = mu
    # pooled: core + modules, ridge lambda on the modules
    Ztr, Zte = design(Xtr, ltr, LAYERS, True), design(Xte, lte, LAYERS, True)
    for lam in a.lambdas:
        b = fit_poisson(Ztr, ytr, offtr, w, penalties(len(LAYERS), lam, True))
        pred[f"pooled_lambda_{lam:g}"] = np.exp(offte + Zte @ b)
    # core only: no modules (lambda -> infinity)
    b = fit_poisson(design(Xtr, ltr, LAYERS, False), ytr, offtr, w, penalties(len(LAYERS), 0, False))
    pred["core_only"] = np.exp(offte + design(Xte, lte, LAYERS, False) @ b)
    # null per layer: intercept + exposure only, fitted on training rows of the layer
    null = np.full(len(R_te), np.nan)
    for l in range(len(LAYERS)):
        mtr, mte = ltr == l, lte == l
        null[mte] = np.exp(offte[mte]) * ytr[mtr].sum() / np.exp(offtr[mtr]).sum()
    pred["null"] = null
    return pred, n_na


# ======================================== leave one chromosome out ==================================================
chroms = [c for c in pd.unique(D["chr"])]
held = {m: np.full(len(R), np.nan) for m in MODELS + ["null"]}
n_na_total = 0
for ch in chroms:
    te = (R["chr"] == ch).to_numpy()
    if not te.any():
        continue
    pred, n_na = fit_and_predict(R[~te], R[te])
    n_na_total += n_na
    for m in held:
        held[m][te] = pred[m]
    log(f"  held-out chromosome {ch}: {int(te.sum())} rows")
log(f"feature NA left after the rules (set to the training mean): {n_na_total} cells over all folds")


# ======================================== axis_partial: signed shared axis, one lambda per layer (NOTE 04/12/2026) ==
def penalised_objective(y, eta, w, delta, beta, lams, beta_ridge):
    return (np.sum(w * (y * eta - np.exp(eta))) - 0.5 * np.sum(np.asarray(lams) * np.sum(delta ** 2, axis=1))
            - 0.5 * beta_ridge * np.sum(beta ** 2))


def axis_eta(X, off, lidx, alpha, gamma, delta, beta):
    """NOTE (04/12/2026): rank K. beta: features x K, gamma: layers x K (K = 1: the previous model)."""
    return off + alpha[lidx] + np.sum(gamma[lidx] * (X @ beta), axis=1) + np.sum(X * delta[lidx], axis=1)


def normalise_axes(X, beta, gamma):
    """NOTE (04/12/2026): identifiability of K axes; only the products gamma_l . s_i are identified.
    (a) whiten: the axes s = X beta become uncorrelated with sd 1 (gamma takes the inverse transform);
    (b) rotate: SVD of gamma, so the gamma columns are orthogonal and ordered by size (axis 1 = largest);
    (c) sign: gamma of layer 0 (syn when present) >= 0 on every axis.
    For K = 1 this is exactly the previous rule: s / sd(s), gamma x sd(s), gamma_syn > 0."""
    S = X @ beta
    Sc = S - S.mean(axis=0)
    cov = Sc.T @ Sc / len(Sc)
    vals, vecs = np.linalg.eigh(cov)
    vals = np.clip(vals, 1e-24, None)
    whiten = vecs @ np.diag(1 / np.sqrt(vals)) @ vecs.T          # cov^(-1/2), symmetric
    unwhiten = vecs @ np.diag(np.sqrt(vals)) @ vecs.T            # cov^(1/2) = inverse of whiten
    beta, gamma = beta @ whiten, gamma @ unwhiten
    _, _, vt = np.linalg.svd(gamma, full_matrices=False)
    beta, gamma = beta @ vt.T, gamma @ vt.T                       # orthogonal rotation: products unchanged
    flip = np.where(gamma[0] < 0, -1.0, 1.0)
    return beta * flip, gamma * flip


def fit_axis_once(X, y, off, lidx, w, lams, beta_ridge, beta_start, max_rounds, tol=1e-8):
    """Alternating fit from one start of beta (features x K). Returns (params dict, penalised objective, converged).
    NOTE (04/12/2026): beta_ridge (tuned) replaces the fixed CORE_RIDGE; max_rounds from --axis_max_rounds.
    NOTE (04/12/2026): rank K (--axis_rank); K = 1 reproduces the previous fit."""
    L, K = len(lams), beta_start.shape[1]
    alpha = np.array([np.log(max(y[lidx == l].sum(), 1e-12) / np.exp(off[lidx == l]).sum()) for l in range(L)])
    beta, _ = normalise_axes(X, beta_start, np.ones((L, K)))
    gamma, delta = np.zeros((L, K)), np.zeros((L, X.shape[1]))
    obj_prev = -np.inf
    for _ in range(max_rounds):
        # (1) beta fixed: one GLM per layer, columns [intercept, s_1..s_K, features]; only delta_l is penalised
        # (lambda_l). Same per-layer weight as the stacked fit, so lambda_l is on the same scale as the pooled lambda.
        s_axes = X @ beta
        for l in range(L):
            m = lidx == l
            Z = np.column_stack([np.ones(m.sum()), s_axes[m], X[m]])
            pen = np.concatenate([np.zeros(1 + K), np.full(X.shape[1], lams[l])])
            b = fit_poisson(Z, y[m], off[m], w[m], pen, b_init=np.concatenate([[alpha[l]], gamma[l], delta[l]]))
            alpha[l], gamma[l], delta[l] = b[0], b[1:1 + K], b[1 + K:]
        # (2) alpha, gamma, delta fixed: beta on all rows; d eta / d beta_k = gamma_lk x_i (one block per axis)
        off_b = off + alpha[lidx] + np.sum(X * delta[lidx], axis=1)
        Zb = np.hstack([X * gamma[lidx, k][:, None] for k in range(K)])
        b = fit_poisson(Zb, y, off_b, w, np.full(X.shape[1] * K, beta_ridge), b_init=beta.flatten(order="F"))
        beta = b.reshape(X.shape[1], K, order="F")
        beta, gamma = normalise_axes(X, beta, gamma)
        obj = penalised_objective(y, axis_eta(X, off, lidx, alpha, gamma, delta, beta), w, delta, beta, lams,
                                  beta_ridge)
        if abs(obj - obj_prev) < tol * (abs(obj) + 1):
            return dict(alpha=alpha, gamma=gamma, delta=delta, beta=beta), obj, True
        obj_prev = obj
    return dict(alpha=alpha, gamma=gamma, delta=delta, beta=beta), obj, False


def fit_axis(X, y, off, lidx, w, setting):
    """setting = (one lambda per layer in lidx, beta_ridge). One start per layer (beta = ridge fit of each layer alone;
    with K axes, axis k starts from the fit of layer l + k, cyclically), keep the best penalised training objective.
    NOTE (04/12/2026): any number of layers (the yardstick fits the axis on a subset) and rank --axis_rank."""
    lams, beta_ridge = setting[:-1], setting[-1]
    L, K = len(lams), a.axis_rank
    alone = []
    for l in range(L):
        m = lidx == l
        Z = np.column_stack([np.ones(m.sum()), X[m]])
        b = fit_poisson(Z, y[m], off[m], np.ones(m.sum()), np.concatenate([[0.0], np.full(X.shape[1], 100.0)]))
        alone.append(b[1:])
    best, n_not_conv = None, 0
    for l in range(L):
        start = np.column_stack([alone[(l + k) % L] for k in range(K)])
        params, obj, conv = fit_axis_once(X, y, off, lidx, w, lams, beta_ridge, start, a.axis_max_rounds)
        n_not_conv += not conv
        if best is None or obj > best[1]:
            best = (params, obj)
    return best[0], n_not_conv


# folds prepared once (z-scoring on the training rows, as fit_and_predict)
folds = []
for ch in chroms:
    te = (R["chr"] == ch).to_numpy()
    if not te.any():
        continue
    Xtr, Xte, _ = zscore(X_all[R.loc[~te, "bin"].to_numpy()], X_all[R.loc[te, "bin"].to_numpy()])
    ltr = R.loc[~te, "layer"].map({l: i for i, l in enumerate(LAYERS)}).to_numpy()
    lte = R.loc[te, "layer"].map({l: i for i, l in enumerate(LAYERS)}).to_numpy()
    folds.append(dict(te=te, Xtr=Xtr, Xte=Xte, ltr=ltr, lte=lte, ytr=R.loc[~te, "y"].to_numpy(float),
                      offtr=np.log(R.loc[~te, "exposure"].to_numpy()),
                      offte=np.log(R.loc[te, "exposure_full"].to_numpy()),
                      w=layer_weights(ltr, len(LAYERS), R.loc[~te, "y"].to_numpy(float))))
y_rows = R["y_full"].to_numpy(float)      # NOTE (04/12/2026): scored on the full counts
layer_masks = [(R["layer"] == layer).to_numpy() for layer in LAYERS]
dev_null_layer = [deviance_poisson(y_rows[m], held["null"][m]) for m in layer_masks]
axis_tried = {}   # setting (3 lambdas + beta ridge) -> (held-out mu, dev explained per layer, mean)


def evaluate_axis(setting):
    setting = tuple(setting)
    if setting in axis_tried:
        return axis_tried[setting][2]
    mu, n_not_conv, fold_params = np.full(len(R), np.nan), 0, []
    for fd in folds:
        params, nnc = fit_axis(fd["Xtr"], fd["ytr"], fd["offtr"], fd["ltr"], fd["w"], setting)
        n_not_conv += nnc
        fold_params.append(params)      # NOTE (04/12/2026): kept for the yardstick (axis_only)
        mu[fd["te"]] = np.exp(axis_eta(fd["Xte"], fd["offte"], fd["lte"], params["alpha"], params["gamma"],
                                       params["delta"], params["beta"]))
    dexp = [1 - deviance_poisson(y_rows[m], mu[m]) / dn for m, dn in zip(layer_masks, dev_null_layer)]
    axis_tried[setting] = (mu, dexp, float(np.mean(dexp)), fold_params)
    log(f"  axis_partial lambdas {setting[:-1]}, beta ridge {setting[-1]:g}: dev explained {np.round(dexp, 4).tolist()}, mean {np.mean(dexp):.4f}"
        + (f"; {n_not_conv} starts not converged" if n_not_conv else ""))
    return axis_tried[setting][2]


grid = sorted(a.lambdas)
ridge_grid = sorted(a.beta_ridges)
grids = [grid] * len(LAYERS) + [ridge_grid]          # NOTE (04/12/2026): 4th coordinate = ridge on beta
ridge_start = 10000.0 if 10000.0 in ridge_grid else ridge_grid[len(ridge_grid) // 2]
current = [grid[len(grid) // 2]] * len(LAYERS) + [ridge_start]
log(f"axis_partial: coordinate search over lambda_l in {grid} and beta ridge in {ridge_grid}, start {current}")
best_value = evaluate_axis(current)
for n_pass in range(a.axis_passes):
    changed = False
    for l in range(len(grids)):
        for lam in grids[l]:
            trial = list(current)
            trial[l] = lam
            value = evaluate_axis(trial)
            if value > best_value + 1e-10:
                best_value, current, changed = value, trial, True
    log(f"  pass {n_pass + 1}: lambdas {current[:-1]}, beta ridge {current[-1]:g}, mean dev explained {best_value:.4f}")
    if not changed:
        break
if changed:
    log(f"  WARNING: the coordinate search still changed in the last pass ({a.axis_passes}); raise --axis_passes")
AXIS_LAMBDAS = tuple(current)
held["axis_partial"] = axis_tried[AXIS_LAMBDAS][0]
MODELS = MODELS + ["axis_partial"]
pd.DataFrame([dict(cohort=a.cohort, **{f"lambda_{layer}": lam for layer, lam in zip(LAYERS, k)},
                   beta_ridge=k[-1], **{f"dev_expl_{layer}": d for layer, d in zip(LAYERS, v[1])}, mean_dev_expl=v[2],
                   chosen=k == AXIS_LAMBDAS) for k, v in axis_tried.items()]).to_csv(
    f"{a.out_dir}/heldout_deviance_axis.tsv", sep="\t", index=False)
log(f"axis_partial: chosen lambdas {dict(zip(LAYERS, AXIS_LAMBDAS))}, beta ridge {AXIS_LAMBDAS[-1]:g} "
    f"({len(axis_tried)} settings tried)")


# ======================================== yardstick: axis_transfer and axis_only (NOTE 04/12/2026) ==================
def fit_on_axes(S_tr, y_tr, off_tr, S_te, off_te):
    """Target layer on given axes only: intercept + gamma (one per axis), unpenalised, NO module. Held-out mean."""
    Z_tr = np.column_stack([np.ones(len(S_tr)), S_tr])
    b = fit_poisson(Z_tr, y_tr, off_tr, np.ones(len(S_tr)), np.zeros(Z_tr.shape[1]))
    return np.exp(off_te + np.column_stack([np.ones(len(S_te)), S_te]) @ b)


held["axis_transfer"], held["axis_only"] = np.full(len(R), np.nan), np.full(len(R), np.nan)
chosen_fold_params = axis_tried[AXIS_LAMBDAS][3]
n_not_conv_transfer = 0
for fd, params in zip(folds, chosen_fold_params):
    te_rows = np.where(fd["te"])[0]
    for l in range(len(LAYERS)):
        mtr, mte = fd["ltr"] == l, fd["lte"] == l
        if not mte.any():
            continue
        # axis_only: the full fit's axes, the layer's module dropped, alpha_l and gamma_l refitted
        held["axis_only"][te_rows[mte]] = fit_on_axes(fd["Xtr"][mtr] @ params["beta"], fd["ytr"][mtr], fd["offtr"][mtr],
                                                      fd["Xte"][mte] @ params["beta"], fd["offte"][mte])
        # axis_transfer: axes fitted on the other layers only (their chosen lambdas, same beta ridge and weighting)
        others = fd["ltr"] != l
        other_layers = [k for k in range(len(LAYERS)) if k != l]
        lidx_o = np.searchsorted(other_layers, fd["ltr"][others])          # re-index 0..L-2
        setting_o = tuple(AXIS_LAMBDAS[k] for k in other_layers) + (AXIS_LAMBDAS[-1],)
        w_o = layer_weights(lidx_o, len(other_layers), fd["ytr"][others])
        params_o, nnc = fit_axis(fd["Xtr"][others], fd["ytr"][others], fd["offtr"][others], lidx_o, w_o, setting_o)
        n_not_conv_transfer += nnc
        held["axis_transfer"][te_rows[mte]] = fit_on_axes(fd["Xtr"][mtr] @ params_o["beta"], fd["ytr"][mtr],
                                                          fd["offtr"][mtr], fd["Xte"][mte] @ params_o["beta"],
                                                          fd["offte"][mte])
if n_not_conv_transfer:
    log(f"  WARNING: yardstick axis_transfer: {n_not_conv_transfer} starts not converged")
MODELS = MODELS + ["axis_transfer", "axis_only"]

out_rows = []
for layer in LAYERS:
    m = (R["layer"] == layer).to_numpy()
    y = R.loc[m, "y_full"].to_numpy(float)
    dev_null = deviance_poisson(y, held["null"][m])
    for model in MODELS:
        dev = deviance_poisson(y, held[model][m])
        out_rows.append(dict(cohort=a.cohort, layer=layer, model=model, n_rows=int(m.sum()), dev_model=dev,
                             dev_null=dev_null, dev_explained=1 - dev / dev_null))
T = pd.DataFrame(out_rows)
T.to_csv(f"{a.out_dir}/heldout_deviance.tsv", sep="\t", index=False)
log("held-out deviance explained (leave one chromosome out):\n" +
    T.pivot(index="model", columns="layer", values="dev_explained").reindex(MODELS).round(4).to_string())
# NOTE (04/12/2026): best alone vs best pooled per layer (both chosen on the held-out data)
summary = []
for layer in LAYERS:
    t = T[T["layer"] == layer].set_index("model")["dev_explained"]
    best_alone, best_pooled = t[ALONE_MODELS].idxmax(), t[POOLED_MODELS].idxmax()
    summary.append(dict(layer=layer, best_alone=best_alone, dev_expl_alone=t[best_alone], best_pooled=best_pooled,
                        dev_expl_pooled=t[best_pooled], pooled_minus_alone=t[best_pooled] - t[best_alone],
                        core_only=t["core_only"], axis_partial=t["axis_partial"],
                        axis_minus_alone=t["axis_partial"] - t[best_alone]))   # NOTE (04/12/2026): axis_partial
log("best alone vs best pooled:\n" + pd.DataFrame(summary).round(4).to_string(index=False))
# NOTE (04/12/2026): yardstick = share of the layer's own background (best alone) carried by the shared axis
yard = []
for row in summary:
    t = T[T["layer"] == row["layer"]].set_index("model")["dev_explained"]
    yard.append(dict(cohort=a.cohort, layer=row["layer"], axis_rank=a.axis_rank, best_alone=row["best_alone"],
                     dev_expl_alone=row["dev_expl_alone"], dev_expl_axis_partial=t["axis_partial"],
                     dev_expl_axis_transfer=t["axis_transfer"], dev_expl_axis_only=t["axis_only"],
                     share_axis_transfer=t["axis_transfer"] / row["dev_expl_alone"],
                     share_axis_only=t["axis_only"] / row["dev_expl_alone"]))
YS = pd.DataFrame(yard)
YS.to_csv(f"{a.out_dir}/yardstick.tsv", sep="\t", index=False)
log("YARDSTICK (share = dev explained / dev explained of the best alone fit; no module for the target layer):\n"
    + YS.drop(columns=["cohort"]).round(4).to_string(index=False))

# NOTE (04/12/2026): per held-out chromosome deviances and per-row predictions
chr_rows = []
for layer in LAYERS:
    for ch in chroms:
        m = ((R["layer"] == layer) & (R["chr"] == ch)).to_numpy()
        if not m.any():
            continue
        y = R.loc[m, "y_full"].to_numpy(float)
        dev_null = deviance_poisson(y, held["null"][m])
        for model in MODELS:
            dev = deviance_poisson(y, held[model][m])
            chr_rows.append(dict(cohort=a.cohort, layer=layer, chr=ch, model=model, n_rows=int(m.sum()), dev_model=dev,
                                 dev_null=dev_null, dev_explained=1 - dev / dev_null if dev_null > 0 else np.nan))
pd.DataFrame(chr_rows).to_csv(f"{a.out_dir}/heldout_deviance_by_chr.tsv", sep="\t", index=False)
PRED = pd.DataFrame({"binID": D["binID"].to_numpy()[R["bin"]], "layer": R["layer"], "chr": R["chr"],
                     "observed": R["y_full"], "exposure": R["exposure_full"], "observed_fit": R["y"], **{f"mu_{m}": held[m] for m in MODELS + ["null"]}})
PRED.to_csv(f"{a.out_dir}/heldout_predictions.tsv.gz", sep="\t", index=False)

# ======================================== full-data fit: module size and coefficients ===============================
Xz, _, _ = zscore(X_all[R["bin"].to_numpy()], X_all[R["bin"].to_numpy()])   # all rows are training here
lidx = R["layer"].map({l: i for i, l in enumerate(LAYERS)}).to_numpy()
y, off = R["y"].to_numpy(float), np.log(R["exposure"].to_numpy())   # full-data fit on the fitting counts
w = layer_weights(lidx, len(LAYERS), y)
Z = design(Xz, lidx, LAYERS, True)
size_rows, coef_rows = [], []
for lam in a.lambdas:
    b = fit_poisson(Z, y, off, w, penalties(len(LAYERS), lam, True))
    core = b[len(LAYERS):len(LAYERS) + n_feat]
    for l, layer in enumerate(LAYERS):
        delta = b[len(LAYERS) + n_feat * (l + 1): len(LAYERS) + n_feat * (l + 2)]
        size_rows.append(dict(cohort=a.cohort, lambda_module=lam, layer=layer, norm_core=np.linalg.norm(core),
                              norm_module=np.linalg.norm(delta),
                              module_over_core=np.linalg.norm(delta) / max(np.linalg.norm(core), 1e-12)))
        coef_rows += [dict(cohort=a.cohort, lambda_module=lam, term=f"module_{layer}", feature=f, coef=c)
                      for f, c in zip(FEATS, delta)]
    coef_rows += [dict(cohort=a.cohort, lambda_module=lam, term="core", feature=f, coef=c) for f, c in zip(FEATS, core)]
b = fit_poisson(design(Xz, lidx, LAYERS, False), y, off, w, penalties(len(LAYERS), 0, False))
coef_rows += [dict(cohort=a.cohort, lambda_module=np.inf, term="core", feature=f, coef=c)
              for f, c in zip(FEATS, b[len(LAYERS):])]
M = pd.DataFrame(size_rows)
M.to_csv(f"{a.out_dir}/module_size.tsv", sep="\t", index=False)
pd.DataFrame(coef_rows).to_csv(f"{a.out_dir}/coefficients.tsv", sep="\t", index=False)
log("module size ||delta_l|| / ||beta_core|| (full data):\n" +
    M.pivot(index="lambda_module", columns="layer", values="module_over_core").round(3).to_string())

# NOTE (04/12/2026): axis_partial on all data at the chosen lambdas
params, n_not_conv = fit_axis(Xz, y, off, lidx, w, AXIS_LAMBDAS)
if n_not_conv:
    log(f"  WARNING: full-data axis_partial: {n_not_conv} starts not converged")
S_full = Xz @ params["beta"]          # NOTE (04/12/2026): bins x K axes
par_rows = []
for l, layer in enumerate(LAYERS):
    # norm of the layer's axis part, i.e. of the per-feature effects beta . gamma_l (K = 1: |gamma_l| ||beta||)
    norm_axis = np.linalg.norm(params["beta"] @ params["gamma"][l])
    par_rows.append(dict(cohort=a.cohort, layer=layer, lambda_layer=AXIS_LAMBDAS[l], beta_ridge=AXIS_LAMBDAS[-1],
                         alpha=params["alpha"][l], gamma=params["gamma"][l, 0],
                         **{f"gamma_{k + 1}": params["gamma"][l, k] for k in range(1, a.axis_rank)},
                         norm_delta=np.linalg.norm(params["delta"][l]),
                         delta_over_axis=np.linalg.norm(params["delta"][l]) / max(norm_axis, 1e-12)))
AP = pd.DataFrame(par_rows)
AP.to_csv(f"{a.out_dir}/axis_parameters.tsv", sep="\t", index=False)


def spearman_with_features(s):
    return [pd.Series(s).corr(pd.Series(Xz[:, j]), method="spearman") for j in range(n_feat)]


AC = pd.DataFrame({"cohort": a.cohort, "feature": FEATS, "beta": params["beta"][:, 0],
                   "spearman_s_feature": spearman_with_features(S_full[:, 0]),
                   **{f"beta_{k + 1}": params["beta"][:, k] for k in range(1, a.axis_rank)},
                   **{f"spearman_s{k + 1}_feature": spearman_with_features(S_full[:, k]) for k in range(1, a.axis_rank)},
                   **{f"delta_{layer}": params["delta"][l] for l, layer in enumerate(LAYERS)}})
AC.sort_values("beta", key=np.abs, ascending=False).to_csv(f"{a.out_dir}/axis_coefficients.tsv", sep="\t", index=False)
log("axis_partial, full data (gamma: sign and strength per layer; delta_over_axis: departure from the signed axis):\n"
    + AP.round(4).to_string(index=False))
log("axis loadings, top 10 by |beta|:\n" + AC.reindex(AC["beta"].abs().sort_values(ascending=False).index)
    .head(10)[["feature", "beta", "spearman_s_feature"]].round(3).to_string(index=False))
log(f"written {a.out_dir}/heldout_deviance.tsv, heldout_deviance_by_chr.tsv, heldout_predictions.tsv.gz, module_size.tsv, coefficients.tsv, layer_counts.tsv, heldout_deviance_axis.tsv, axis_parameters.tsv, axis_coefficients.tsv, yardstick.tsv, log.txt")
