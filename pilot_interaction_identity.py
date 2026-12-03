#!/usr/bin/env python
"""
PILOT - identity of the predictors from two chained models (background on a neutral class, selection on top), mutations.

Idea (discussed with Gab, 23/11/2026): background (occurrence) acts on the mutation SUPPLY of a bin, which is shared by
every consequence class; selection acts on the CONSEQUENCE. Synonymous mutations are (nearly) neutral, so:
  1. background model: XGBoost on SYNONYMOUS counts only (offset log(sites_syn)) -> features important here = background;
  2. selection model:  XGBoost on the CONTRAST class only (missense or truncating), offset = log(sites of the class) +
     the background log-rate predicted by model 1 for that bin -> it only sees what the background does not explain;
     features important here = selection.
  label: O = important only in 1, S = only in 2, both = in 1 and 2, none = neither.
This is the same structure Gab plans for the final method (background model -> offset of the selection model), used
here to assign the identity of the predictors.
NOTE (23/11/2026): first written as ONE stacked model (two rows per bin + class indicator, selection = feature x class
interaction). Rejected after the toy test: with a real interaction present XGBoost splits on the class indicator and
every feature, even pure noise and every shadow, got a "significant" interaction (64 of 64 noise features called S).

Details
  bins: cds_bp >= --min_exonic_bp and sites > 0 for both classes (as the pilot).
  CV: interleaved blocks with buffer on the bins (INTERLEAVED_KFOLD_IDXS), the same folds for both models.
  The background prediction used as offset is OUT-OF-FOLD (each bin gets the log-rate from the background model that did
  not see it), so the selection model never sees a background fitted on its own synonymous counts. Limit: the offsets of
  the training bins of a fold come from background models that saw that fold's test bins (synonymous counts only).
  Importance: mean |SHAP| (log-rate scale) on the held-out bins of each fold, mean over --seeds.
  Shadows: one per feature (the feature circularly shifted within each chromosome: same distribution and autocorrelation,
  no alignment with the target), inside BOTH models. A feature is important in a model only if its importance is above
  the maximum importance of the shadows in that model (Boruta rule): this is the floor of generic overfitting.
  Background under-fit (null of the selection model): if model 1 captures only part of a strong background feature, the
  rest appears in model 2 as false selection. Parametric bootstrap: a background model fitted on ALL synonymous counts
  generates synonymous and contrast counts with NO selection (contrast = sites x background rate x class mean); the whole
  procedure (both models, folds, seeds) is rerun on --n_null simulated datasets. p_sel_j = (1 + #null with importance >=
  observed) / (1 + n_null), uncorrected. Selection is called only if the feature beats its shadows AND p_sel < --alpha.
  direction_j (selection model) = Spearman(feature j, SHAP_j) on held-out bins: > 0 = higher values raise the contrast
  class above the background (excess), < 0 = depletion (selection in both directions).
Assumption (cannot be tested here): synonymous mutations are neutral and share the supply of the contrast class once the
exposure (possible sites) is accounted for. Supply differences the exposure misses (trinucleotide context, signatures)
appear as "selection". Correlated features share credit in XGBoost: read the table by blocks of correlated features.

Inputs
  --dataset   feature matrix (data/feature_matrix/<name>), one resolution (start at 1 Mb)
  --labels    optional: prior labels (config/predictor_identity_labels.tsv), only for the comparison table
Outputs (in --out_dir)
  chained_identity.tsv     one row per (contrast, feature, incl. shadows): imp_bg, imp_sel (mean and sd over seeds),
                           shadow thresholds, null mean of imp_sel, p_sel, z_sel, direction, label, prior label
  chained_null.tsv         imp_sel per (contrast, feature, null repeat)
  model_fit.tsv            per contrast and seed: held-out deviance explained of the background model (synonymous, vs
                           constant rate), of the background offset alone on the contrast class, and of the selection
                           model on top of it
  label_vs_prior_<contrast>.tsv  crosstab of the new labels vs the prior labels (only with --labels)
NOTE (30/11/2026, Gab: "two-part model", supply x selection with selection fixed to 1 on synonymous): two additions,
defaults unchanged.
  --exposure_file  bin_weighted_sites.tsv of context_weighted_sites.py: the context-weighted sites wsites_syn / wsites_mis
                   / wsites_trunc replace sites_* as exposure (offsets and the sites > 0 filter). In the class interaction
                   tests this removed the GC / replication-timing "selection" (sequence context), which the 1 Mb chained
                   run of 23/11 still called S.
  --driver_check   diagnostic, labels NEVER used in training: does the selection part find the selected genes?
                   selection multiplier of a bin = out-of-fold prediction of the selection model / its offset (background
                   x class scale), mean over seeds; also the background's own out-of-fold log-rate (is the syn-trained
                   background itself driver-like = sponge?). Driver bins = dist.to.closest.OG/TSG == 0 (cohort IntOGen,
                   as driver_separability.py); groups any / OG / TSG vs other bins of the model. Metrics: AUC, AP / base
                   rate. Nulls: (a) circular shift of the driver labels along the genome-ordered bins (N_LABEL_SHIFTS),
                   (b) the same AUC computed on each parametric-bootstrap null rerun (no selection simulated).
                   Output: driver_check.tsv (contrast, score, group, n_driver_bins, auc, ap_over_base, p_shift,
                   null_boot_auc_mean, null_boot_auc_q95, p_boot) and selection_multiplier.tsv (per bin).
NOTE (30/11/2026, Gab: robustness, multiple testing): two more additions, defaults unchanged.
  --null_seeds     seeds of the null reruns (default: the same as --seeds). With fewer seeds than the observed run the
                   null importances vary more than the observed seed mean: p values become conservative.
  Corrected p values (new columns of chained_identity.tsv, over the REAL features of a contrast, shadows excluded):
    p_sel_bh    Benjamini-Hochberg of p_sel.
    p_sel_maxT  family-wise (Westfall-Young max-T, single step): every null rerun gives z_rj = (imp_null_rj - mean_j) /
                sd_j (mean, sd of feature j over the null reruns), M_r = max_j z_rj; p_sel_maxT_j =
                (1 + #{r: M_r >= z_sel_j}) / (1 + n_null). Standardising puts features with different null scales on one
                ruler. Smallest possible value 1 / (1 + n_null): use n_null >= 100 for this to be informative.
    sel_sig_maxT / label_maxT  as sel_sig / label, with p_sel_maxT in place of p_sel (shadow rule unchanged).
NOTE (30/11/2026, Gab: speed): two more options, defaults unchanged (outputs byte-identical without them).
  --null_workers N    the null reruns are fitted N at a time in threads (XGBoost releases the GIL), each with
                      max(1, n_jobs // N) XGBoost threads. The simulated counts are drawn BEFORE, in the same order as the
                      sequential loop, so results do not depend on N (tested: N = 1 vs 4 identical on toy data).
  --rng_per_contrast  each contrast gets its own random generator, seeded with (random_seed, fixed code of the contrast),
                      so a run with --contrasts mut_trunc alone gives the same shadows / nulls / results as the combined
                      run (tested). Off by default: one generator shared in order by the contrasts (earlier runs).
NOTE (01/12/2026, Gab): --cv loco = leave one chromosome out (one fold per chromosome, same folds for both models and
  for the null reruns), instead of the interleaved blocks. Reason: at 20 kb the interleaved CV used 100-bin blocks with
  a 2-bin buffer (--max_buffer_bins default, meant for 1 Mb), so the model trained right next to every held-out block;
  the strongest shadows were shifted positional predictors (dist_to_telomere / centromere, eigen_2), more important than
  the real ones, i.e. position encoders recalling the regional rate. Default (interleaved) unchanged.
NOTE (01/12/2026, Gab: speed): the null reruns can be split across jobs (nodes); results identical to one job.
  --null_range START END   PARTS: draws all n_null simulated datasets (same random stream), fits only reruns
                           START..END-1, writes null_part_<contrast>_<START>_<END>.tsv (+ .settings.tsv); no observed
                           fit, no labels.
  --null_parts_dir DIR     MERGE: observed fit as usual, null reruns read from DIR (must cover 0..n_null-1 once, with
                           the same settings, else it stops) -> the usual outputs.
  Same arguments in every part and in the merge (apart from these two, --out_dir, --n_jobs, --null_workers).
NOTE (01/12/2026, Gab: the max of all shadows is too strict, the strongest shadows are shifted positional predictors;
  use the shadow strategy of pilot_omics_background.py --shadow_mode per_feature, single predictors, both models).
  --shadow_mode max          (default, as before) one shifted copy per feature; a feature is important in a model if
                             its importance (mean over folds and seeds) is above the MAXIMUM over ALL shadows.
  --shadow_mode per_feature  --n_shadows shifted copies of EVERY feature (SHADOW<c>__<feature>, each copy its own
                             random shift per chromosome, offset 10-90% as before), all in the same model. In each CV
                             fold (a chromosome with --cv loco) the feature beats its shadows if its held-out importance
                             (mean over --seeds) is above the maximum of its OWN copies in that fold; it is important in
                             the model if it wins in at least --used_frac_folds of the folds (pilot: >= 0.5). Same rule
                             in the background model (bg_sig) and in the selection model (first condition of sel_sig,
                             the bootstrap p condition unchanged). Columns thr_bg / thr_sel become per feature (maximum
                             of its own copies, mean over folds: descriptive only, the call is the vote); new columns
                             frac_folds_bg / frac_folds_sel. Shadow rows never pass. No p and no correction for the
                             background call (as before). The null reruns contain the same shadow copies (same model
                             as the observed one), so their cost grows with the number of columns.
  Memory (both modes, results unchanged): each null rerun is summarised as soon as it is fitted (its per-bin SHAP is
  dropped at once instead of after the whole slice).
NOTE (02/12/2026, Gab: local action of a feature): --local_stats adds LOCAL summaries of the selection importance, so
  a feature acting strongly in few bins is not diluted by the genome-wide mean |SHAP|. Defaults unchanged (without the
  option every output is byte-identical). For every fit (observed seeds and null reruns), per column, from the held-out
  SHAP of the selection model:
    mean        mean |SHAP| over all bins (= imp_sel; built-in check: its p values must equal p_sel / p_sel_maxT)
    top0.005, top0.01, top0.05   mean |SHAP| over the q share of bins where that column's |SHAP| is largest (primary
                q = 0.01; 0.005 and 0.05 = sensitivity, fixed before any run)
    excess      sum |SHAP| x w / sum w, w = max(observed - offset, 0) of the contrast class (where the background
                under-predicts; the null reruns use their simulated counts, so the test stays valid)
    gene_top0.01  mean |SHAP| per gene unit (runs of bins with gaps <= 2 bins), then the mean of the top 1% of units
    max         maximum |SHAP| (reference only: one bin decides it)
  Each statistic gets the same null treatment as imp_sel (empirical p, BH and Westfall-Young max-T over the real
  features), written to chained_identity_local.tsv (contrast, feature, shadow, stat, obs, null_mean, null_sd, p,
  p_bh, p_maxT). No shadow bar is applied there. Parts / merge carry the local null values (kind loc_<stat>).
NOTE (03/12/2026, Gab: is the top predictor of a bin an S feature, and is that bin a known driver?): --save_shap writes
  the per-bin held-out SHAP of the selection model (mean over --seeds, the same matrix used for the direction) to
  <out_dir>/bins_shap_<contrast>.tsv.gz: binID, observed count of the class, out-of-fold log selection multiplier and
  background log-rate per site (means over seeds), dist.to.closest.OG / TSG if present, then one column per feature and
  shadow (SHAP on the log-rate scale, float32). --shap_only does the observed fits only (no null reruns, --n_null
  ignored) and writes, instead of chained_identity.tsv, shap_only_importance.tsv (contrast, feature, shadow, imp_bg,
  imp_sel): with the settings of a finished run they must equal its imp_bg / imp_sel (built-in reproducibility check;
  the observed fit uses no random draws apart from the shadows, which come first). Defaults unchanged: without the
  options every output is byte-identical.
Usage (cluster, pilot env, from the root of the repository)
  python pilot_interaction_identity.py --dataset data/feature_matrix/<1 Mb dataset> --gene_na_to_zero \
      --labels config/predictor_identity_labels.tsv --block_bins 2 --max_buffer_bins 2 --out_dir <dir>
"""
import argparse, os, sys, time
import numpy as np, pandas as pd
import xgboost as xgb
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, average_precision_score
from joblib import Parallel, delayed   # NOTE (30/11/2026): --null_workers

sys.path.insert(0, os.getcwd())
try:
    from workflow.scripts.helpers.INTERLEAVED_KFOLD_IDXS import INTERLEAVED_KFOLD_IDXS
except ImportError:
    sys.exit("workflow/scripts/helpers/INTERLEAVED_KFOLD_IDXS.py is needed: run from the root of the repository.")

p = argparse.ArgumentParser()
p.add_argument("--dataset", required=True)
p.add_argument("--labels", default=None, help="optional prior labels, only for the comparison table")
p.add_argument("--contrasts", nargs="+", default=["mut_mis", "mut_trunc"], help="classes modelled on top of mut_syn")
p.add_argument("--gene_na_to_zero", action="store_true", help="as in pilot_predictor_identity.py")
p.add_argument("--min_exonic_bp", type=float, default=500)
p.add_argument("--n_splits", type=int, default=5)
p.add_argument("--cv", choices=["interleaved", "loco"], default="interleaved",
               help="NOTE (01/12/2026): interleaved blocks with buffer (default, as before) or leave one chromosome out")
p.add_argument("--block_bins", type=int, default=2, help="2 at 1 Mb, 100 at 20 kb (as the identity runs)")
p.add_argument("--max_buffer_bins", type=int, default=2)
p.add_argument("--n_trees", type=int, default=300)
p.add_argument("--n_jobs", type=int, default=4)
p.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
p.add_argument("--null_seeds", type=int, nargs="+", default=None,
               help="NOTE (30/11/2026): seeds of the null reruns (default: --seeds); fewer = faster, conservative p")
p.add_argument("--n_null", type=int, default=20, help="parametric-bootstrap reruns (null of the selection model)")
p.add_argument("--alpha", type=float, default=0.05, help="uncorrected empirical p threshold of the selection model")
p.add_argument("--random_seed", type=int, default=1, help="shadows and simulated null counts")
p.add_argument("--null_workers", type=int, default=1,
               help="NOTE (30/11/2026): null reruns fitted in parallel threads (results independent of this value)")
p.add_argument("--rng_per_contrast", action="store_true",
               help="NOTE (30/11/2026): one generator per contrast, so contrasts can run as separate jobs")
p.add_argument("--null_range", type=int, nargs=2, default=None, metavar=("START", "END"),
               help="NOTE (01/12/2026): PARTS mode: fit only the null reruns START..END-1 (0-based) and write "
                    "null_part_<contrast>_<START>_<END>.tsv in --out_dir; no observed fit, no labels")
p.add_argument("--null_parts_dir", default=None,
               help="NOTE (01/12/2026): MERGE mode: observed fit as usual, null reruns read from the null_part_* files "
                    "of this directory instead of being fitted (they must cover 0..n_null-1 exactly once)")
p.add_argument("--out_dir", default="chained_identity")
p.add_argument("--exposure_file", default=None,
               help="NOTE (30/11/2026): bin_weighted_sites.tsv (context_weighted_sites.py); wsites_* replace sites_* as exposure")
p.add_argument("--driver_check", action="store_true",
               help="NOTE (30/11/2026): AUC/AP of the out-of-fold selection multiplier on cohort OG/TSG bins (diagnostic only)")
p.add_argument("--shadow_mode", choices=["max", "per_feature"], default="max",
               help="NOTE (01/12/2026): max = one shadow per feature, threshold = max of all shadows (as before); "
                    "per_feature = --n_shadows copies of each feature, vote over folds against its own copies")
p.add_argument("--n_shadows", type=int, default=10, help="NOTE (01/12/2026): copies per feature with per_feature")
p.add_argument("--used_frac_folds", type=float, default=0.5,
               help="NOTE (01/12/2026): per_feature: fraction of folds the feature must win (pilot --used_frac_chroms)")
p.add_argument("--local_stats", action="store_true",
               help="NOTE (02/12/2026): local summaries of the selection importance -> chained_identity_local.tsv")
p.add_argument("--save_shap", action="store_true",
               help="NOTE (03/12/2026): write the per-bin SHAP of the selection model (bins_shap_<contrast>.tsv.gz)")
p.add_argument("--shap_only", action="store_true",
               help="NOTE (03/12/2026): observed fits only (no null reruns), implies --save_shap")
a = p.parse_args()
if a.shap_only:   # NOTE (03/12/2026)
    a.save_shap = True
    if a.null_range is not None or a.null_parts_dir is not None:
        sys.exit("ERROR: --shap_only does the observed fits only: it cannot be combined with --null_range / --null_parts_dir")
    if len(a.contrasts) > 1 and not a.rng_per_contrast:
        sys.exit("ERROR: --shap_only with several contrasts needs --rng_per_contrast: without it the shadows of the later "
                 "contrasts depend on the skipped null draws and would differ from those of a full run")
if a.shadow_mode == "per_feature" and a.n_shadows < 1:
    sys.exit(f"ERROR: --n_shadows {a.n_shadows}: at least 1 copy per feature is needed")
if 1 / (1 + a.n_null) >= a.alpha and not a.shap_only:
    sys.exit(f"--n_null {a.n_null}: the smallest possible p_sel is 1/(1+n_null) = {1 / (1 + a.n_null):.3f} >= --alpha "
             f"{a.alpha}: no feature could ever be called S; use n_null >= {int(np.ceil(1 / a.alpha))}")
null_seeds = a.null_seeds if a.null_seeds is not None else a.seeds   # NOTE (30/11/2026)
os.makedirs(a.out_dir, exist_ok=True)
# NOTE (01/12/2026): parts / merge modes (null reruns split across jobs). Settings that change the null reruns are
# written in every part and checked at the merge, so parts of different runs can never be mixed.
if a.null_range is not None and a.null_parts_dir is not None:
    sys.exit("ERROR: --null_range (parts mode) and --null_parts_dir (merge mode) cannot be used together")
if a.null_range is not None and not (0 <= a.null_range[0] < a.null_range[1] <= a.n_null):
    sys.exit(f"ERROR: --null_range {a.null_range} must satisfy 0 <= START < END <= --n_null ({a.n_null})")
PART_SETTINGS = dict(dataset=os.path.basename(a.dataset), exposure_file=os.path.basename(a.exposure_file or ""),
                     cv=a.cv, n_splits=a.n_splits, block_bins=a.block_bins, max_buffer_bins=a.max_buffer_bins,
                     n_trees=a.n_trees, seeds=" ".join(map(str, a.seeds)), null_seeds=" ".join(map(str, null_seeds)),
                     n_null=a.n_null, random_seed=a.random_seed, rng_per_contrast=a.rng_per_contrast,
                     gene_na_to_zero=a.gene_na_to_zero, min_exonic_bp=a.min_exonic_bp, driver_check=a.driver_check,
                     shadow_mode=a.shadow_mode, n_shadows=a.n_shadows)   # NOTE (01/12/2026): shadows change the nulls
if a.local_stats:   # NOTE (02/12/2026): only when on, so the settings of runs without it stay as before
    PART_SETTINGS["local_stats"] = True
LOCAL_STATS = ["mean", "top0.005", "top0.01", "top0.05", "excess", "gene_top0.01", "max"]   # NOTE (02/12/2026)
t0 = time.time()
def log(msg): print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)

TARGETS = {"mut_syn": ("mut_n_syn", "sites_syn"), "mut_mis": ("mut_n_mis", "sites_mis"),
           "mut_trunc": ("mut_n_trunc", "sites_trunc")}
bad = [c for c in a.contrasts if c not in TARGETS or c == "mut_syn"]
if bad:
    sys.exit(f"--contrasts: only mut_mis / mut_trunc (modelled on top of mut_syn); got {bad}")
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist")

# ============================ data and feature set (same rules as pilot_predictor_identity.py) ============================
D = pd.read_csv(a.dataset, sep="\t")
if a.exposure_file:  # NOTE (30/11/2026): context-weighted exposure; wsites_* are excluded from the features (EXPOSURE)
    W = pd.read_csv(a.exposure_file, sep="\t", dtype={"binID": str})
    need = ["binID", "wsites_syn", "wsites_mis", "wsites_trunc"]
    missing = [c for c in need if c not in W.columns]
    if missing:
        sys.exit(f"ERROR: {a.exposure_file} lacks {missing} (expected bin_weighted_sites.tsv of context_weighted_sites.py)")
    D = D.merge(W[need], on="binID", how="left")
    log(f"--exposure_file: {len(W)} bins; dataset bins without weighted sites: {int(D['wsites_syn'].isna().sum())} "
        f"(removed below by the sites > 0 filter)")
    TARGETS = {k: (v[0], "w" + v[1]) for k, v in TARGETS.items()}
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
chrom_order = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
D = D.sort_values(["chr", "idx"], key=lambda s: s.map(chrom_order) if s.name == "chr" else s).reset_index(drop=True)
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
VALIDATION_ONLY = [c for c in ("dist.to.closest.OG", "dist.to.closest.TSG") if c in D.columns]
EXPOSURE = [c for c in D.columns if c.startswith(("sites_", "wsites_"))]
FEATS = [c for c in D.columns if c not in ALT + VALIDATION_ONLY + EXPOSURE + ["cds_bp", "binID", "chr", "idx"]]
if a.gene_na_to_zero:
    gene_level = [c for c in FEATS
                  if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                           "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
                  or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
    for c in gene_level:
        D[c] = D[c].fillna(0)
    log(f"--gene_na_to_zero: NA set to 0 in {len(gene_level)} gene-level features")
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = D[c].fillna(2e6)
too_many_na = [c for c in FEATS if D[c].isna().mean() >= 0.5]
constant = [c for c in FEATS if c not in too_many_na and D[c].nunique() <= 1]
FEATS = [c for c in FEATS if c not in too_many_na + constant]
log(f"{len(D)} bins, {len(FEATS)} features; dropped {len(too_many_na)} with >= 50% NA {too_many_na}, "
    f"{len(constant)} constant {constant}")
eig = [c for c in FEATS if c.startswith("eigen_")]
if eig and "GC_content" in FEATS:
    for ch, rows in D.groupby("chr").groups.items():
        for c in eig:
            r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0:
                D.loc[rows, c] = -D.loc[rows, c]
L = None
if a.labels:
    L = pd.read_csv(a.labels, sep="\t", dtype=str).set_index("feature")
    missing = [f for f in FEATS if f not in L.index]
    if missing:
        sys.exit(f"{a.labels}: {len(missing)} features have no row: {missing}")


def deviance_poisson(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def write_null_part(out_dir, contrast, null_range, summaries, names):
    """NOTE (01/12/2026): parts mode. One long table per (contrast, slice): null_rep, kind ('imp' = selection importance
    of feature `key`; 'auc_<score>' = null driver AUC of group `key`), value; plus the run settings in a side file."""
    rows = []
    for r in sorted(summaries):
        imp, auc = summaries[r][:2]
        rows += [dict(null_rep=r, kind="imp", key=name, value=imp[j]) for j, name in enumerate(names)]
        for score, per_group in auc.items():
            rows += [dict(null_rep=r, kind=f"auc_{score}", key=g, value=v) for g, v in per_group.items()]
        if len(summaries[r]) == 3:   # NOTE (02/12/2026): local statistics (--local_stats)
            for stat, vals in summaries[r][2].items():
                rows += [dict(null_rep=r, kind=f"loc_{stat}", key=name, value=vals[j]) for j, name in enumerate(names)]
    stem = f"{out_dir}/null_part_{contrast}_{null_range[0]}_{null_range[1]}"
    pd.DataFrame(rows).to_csv(f"{stem}.tsv", sep="\t", index=False)
    pd.DataFrame([dict(contrast=contrast, start=null_range[0], end=null_range[1], **PART_SETTINGS)]).to_csv(
        f"{stem}.settings.tsv", sep="\t", index=False)
    log(f"  written {stem}.tsv (null reruns {null_range[0]}..{null_range[1] - 1}) and its .settings.tsv")


def read_null_parts(parts_dir, contrast, names):
    """NOTE (01/12/2026): merge mode. Reads every null_part_<contrast>_*.tsv of parts_dir; fails if the settings differ
    from this run, if a rerun is missing or duplicated, or if the feature names differ. Floats are read back exactly
    (round_trip), so the merged run equals a single-job run."""
    import glob
    files = sorted(glob.glob(f"{parts_dir}/null_part_{contrast}_*_*.settings.tsv"))
    if not files:
        sys.exit(f"ERROR: no null_part_{contrast}_*.settings.tsv in {parts_dir}: run the parts first (--null_range)")
    covered = []
    summaries = {}
    for f in files:
        S = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False).iloc[0]
        for key, val in PART_SETTINGS.items():
            if key not in S.index:   # NOTE (02/12/2026): e.g. parts run without --local_stats merged into a run with it
                sys.exit(f"ERROR: {f}: setting {key} missing (parts run with different options, e.g. without "
                         f"--local_stats); rerun the parts with the same arguments as the merge")
            if str(S[key]) != str(val):
                sys.exit(f"ERROR: {f}: setting {key} = {S[key]!r} but this merge run has {val!r}: parts of a different "
                         f"run; rerun the parts with the same arguments")
        P = pd.read_csv(f.replace(".settings.tsv", ".tsv"), sep="\t", float_precision="round_trip")
        covered += list(range(int(S["start"]), int(S["end"])))
        for r, G in P.groupby("null_rep"):
            I = G[G["kind"] == "imp"].set_index("key")["value"]
            if list(I.index) != list(names):
                sys.exit(f"ERROR: {f}: feature names of rerun {r} differ from this run (different dataset / options?)")
            is_auc = G["kind"].str.startswith("auc_")   # NOTE (02/12/2026): loc_* rows are not AUCs
            auc = {kind[4:]: dict(zip(H["key"], H["value"])) for kind, H in G[is_auc].groupby("kind")}
            loc = {kind[4:]: H.set_index("key")["value"].reindex(names).to_numpy(float)
                   for kind, H in G[G["kind"].str.startswith("loc_")].groupby("kind")}
            summaries[int(r)] = (I.to_numpy(float), auc, loc) if loc else (I.to_numpy(float), auc)
    expected = list(range(PART_SETTINGS["n_null"]))
    if sorted(covered) != expected or sorted(summaries) != expected:
        missing = sorted(set(expected) - set(covered)); dup = len(covered) - len(set(covered))
        sys.exit(f"ERROR: parts in {parts_dir} for {contrast} do not cover 0..{PART_SETTINGS['n_null'] - 1} exactly once "
                 f"(missing {missing[:10]}{'...' if len(missing) > 10 else ''}, {dup} duplicated)")
    return summaries


def corr_len(y, max_lag=3000):
    """Lag (bins) at which the autocorrelation of y drops below 0.5 (buffer of the CV, as in the pilot)."""
    y = y - y.mean(); v = np.dot(y, y)
    if v == 0: return 1
    for lag in range(1, min(max_lag, len(y) - 1)):
        if np.dot(y[:-lag], y[lag:]) / v < 0.5: return lag
    return max_lag


N_LABEL_SHIFTS = 1000   # NOTE (30/11/2026): circular shifts of the driver labels (driver_check)


def driver_scores(score, flags, rng_local):
    """NOTE (30/11/2026). AUC and AP of a per-bin score for each driver group; p by circular shift of the labels along
    the genome-ordered bins (keeps the clustering of driver bins). Returns a list of dicts."""
    out = []
    n = len(score)
    min_shift = max(1, n // 20)
    shifts = rng_local.integers(min_shift, n - min_shift, N_LABEL_SHIFTS)
    for group, is_driver in flags.items():
        y = is_driver.astype(int)
        if y.sum() < 10:
            continue
        auc = roc_auc_score(y, score)
        null = np.array([roc_auc_score(np.roll(y, k), score) for k in shifts])
        out.append(dict(group=group, n_driver_bins=int(y.sum()), auc=auc,
                        ap_over_base=average_precision_score(y, score) / y.mean(),
                        p_shift=(1 + np.sum(np.abs(null - 0.5) >= abs(auc - 0.5))) / (1 + N_LABEL_SHIFTS)))
    return out


def fit_poisson(X, y, log_offset, seed, nthread=None):
    # NOTE (30/11/2026): nthread per call (null reruns in parallel threads); default a.n_jobs as before
    params = dict(XGB_PARAMS, objective="count:poisson", nthread=a.n_jobs if nthread is None else nthread, seed=seed)
    return xgb.train(params, xgb.DMatrix(X, label=y, base_margin=log_offset), num_boost_round=a.n_trees)


rng = np.random.default_rng(a.random_seed)
result_rows, null_rows, fit_rows = [], [], []
local_rows = []   # NOTE (02/12/2026): --local_stats
shap_only_rows = []   # NOTE (03/12/2026): --shap_only
check_rows, mult_tabs = [], []   # NOTE (30/11/2026): driver_check
CONTRAST_CODE = {"mut_mis": 1, "mut_trunc": 2}   # NOTE (30/11/2026): fixed codes for --rng_per_contrast
for contrast in a.contrasts:
    if a.rng_per_contrast:
        rng = np.random.default_rng([a.random_seed, CONTRAST_CODE[contrast]])
    syn_count, syn_sites = TARGETS["mut_syn"]
    con_count, con_sites = TARGETS[contrast]
    keep = ((D["cds_bp"] >= a.min_exonic_bp) & (D[syn_sites] > 0) & (D[con_sites] > 0)
            & D[syn_count].notna() & D[con_count].notna())
    d = D[keep].reset_index(drop=True)
    log(f"{contrast} on top of mut_syn: {len(D) - len(d)} of {len(D)} bins removed (cds_bp < {a.min_exonic_bp:g}, no "
        f"sites of one of the two classes or NA count); {len(d)} bins")
    n_bins = len(d)
    chroms = d["chr"].to_numpy()
    if a.local_stats:   # NOTE (02/12/2026): gene units for gene_top0.01 (runs of bins with gaps <= 2 bins)
        idx_ = d["idx"].to_numpy()
        gene_unit = np.zeros(n_bins, int)
        for i_ in range(1, n_bins):
            gene_unit[i_] = gene_unit[i_ - 1] + int(chroms[i_] != chroms[i_ - 1] or idx_[i_] - idx_[i_ - 1] > 2)
        n_units = gene_unit.max() + 1

    # shadow features: one per feature, circularly shifted within each chromosome
    # NOTE (01/12/2026): with --shadow_mode per_feature, --n_shadows copies of every feature (copy by copy, each with
    # its own shifts), named SHADOW<c>__<feature> as in pilot_omics_background.py
    shadow_names, shadow_cols = [], []
    copies = [None] if a.shadow_mode == "max" else range(a.n_shadows)
    for copy in copies:
        for src in FEATS:
            x = d[src].to_numpy(float).copy()
            for c in np.unique(chroms):
                m = np.where(chroms == c)[0]; n = len(m)
                x[m] = np.roll(x[m], int(rng.integers(int(.1 * n), max(int(.1 * n) + 1, int(.9 * n)))))
            shadow_names.append(f"shadow_{src}" if copy is None else f"SHADOW{copy}__{src}")
            shadow_cols.append(x)
    X = np.column_stack([d[FEATS].to_numpy(float)] + shadow_cols)
    names = FEATS + shadow_names
    is_shadow = np.array([n.startswith(("shadow_", "SHADOW")) for n in names])
    k = len(names)
    # column indices of the own copies of each real feature (per_feature mode)
    own_copies = {j: [names.index(f"SHADOW{c}__{f}") for c in copies] for j, f in enumerate(FEATS)} \
        if a.shadow_mode == "per_feature" else None

    y_syn_obs = d[syn_count].to_numpy(float); s_syn = d[syn_sites].to_numpy(float)
    y_con_obs = d[con_count].to_numpy(float); s_con = d[con_sites].to_numpy(float)
    rate = y_con_obs / s_con
    ell = int(np.median([corr_len(rate[chroms == c]) for c in np.unique(chroms)]))
    buffer = min(ell, a.max_buffer_bins)
    if a.cv == "loco":
        # NOTE (01/12/2026, Gab): leave one chromosome out. With interleaved 100-bin blocks and the 2-bin buffer
        # (--max_buffer_bins default, meant for 1 Mb bins) the model trained next to every held-out block, so smooth
        # positional predictors (and their shifted shadows: dist_to_telomere / centromere, eigenvectors) could recall
        # the regional rate. A held-out chromosome has no neighbours in training: no buffer needed.
        folds = [(np.where(chroms != c)[0], np.where(chroms == c)[0]) for c in np.unique(chroms)]
        buffer = "none (whole chromosome)"
    else:
        folds = list(INTERLEAVED_KFOLD_IDXS(d["binID"].to_numpy(), a.n_splits, a.block_bins, buffer,
                                            MIN_TRAIN_FRACTION=0.05).values())
    tested = np.zeros(n_bins, bool)
    for tr, te in folds:
        tested[te] = True
    if not tested.all():
        sys.exit(f"{contrast}: {int((~tested).sum())} bins are in no test fold: the importances would be wrong")
    log(f"  buffer {buffer} bins, {len(folds)} folds, {len(FEATS)} features + {len(shadow_names)} shadows, seeds {a.seeds}")
    if a.shadow_mode == "per_feature":   # NOTE (01/12/2026)
        n_win = int(np.ceil(a.used_frac_folds * len(folds)))
        log(f"  shadows per feature: {a.n_shadows} own copies; important = beats the max of its own copies in >= "
            f"{a.used_frac_folds} of the {len(folds)} folds (>= {n_win} folds)")

    def chained(y_syn, y_con, seed, want_fit=False, nthread=None):
        """Both models, out of fold. Returns imp_bg, imp_sel (mean |SHAP| over held-out bins), the held-out SHAP of the
        selection model (for the direction) and, with want_fit, the held-out deviances."""
        # 1. background model on synonymous counts; out-of-fold log-rate per site (without the offset) for every bin
        imp_bg, bg_lograte = np.zeros(k), np.full(n_bins, np.nan)
        pred_syn = np.full(n_bins, np.nan)
        # NOTE (01/12/2026): importance of each fold separately (mean |SHAP| over its held-out bins), for the
        # per_feature shadow vote; returned only with want_fit (observed data), the null reruns do not need it
        imp_bg_fold, imp_sel_fold = np.zeros((len(folds), k)), np.zeros((len(folds), k))
        for i_fold, (tr, te) in enumerate(folds):
            syn_mean = np.log(max(y_syn[tr].sum(), 1e-12) / s_syn[tr].sum())
            booster = fit_poisson(X[tr], y_syn[tr], np.log(s_syn[tr]) + syn_mean, seed, nthread)
            # margin = syn_mean only (no sites): the prediction is the log rate per site of the held-out bins
            dte = xgb.DMatrix(X[te], base_margin=np.full(len(te), syn_mean))
            bg_lograte[te] = booster.predict(dte, output_margin=True)
            abs_phi = np.abs(booster.predict(dte, pred_contribs=True)[:, :k])
            imp_bg += abs_phi.sum(axis=0)
            imp_bg_fold[i_fold] = abs_phi.mean(axis=0)
            pred_syn[te] = s_syn[te] * np.exp(bg_lograte[te])
        # 2. selection model on the contrast class, offset = log(sites) + background log-rate (+ class scale)
        imp_sel, shap_sel = np.zeros(k), np.zeros((n_bins, k))
        pred_con, pred_off = np.full(n_bins, np.nan), np.full(n_bins, np.nan)
        expected = s_con * np.exp(bg_lograte)
        for i_fold, (tr, te) in enumerate(folds):
            scale = np.log(max(y_con[tr].sum(), 1e-12) / expected[tr].sum())      # class mean on top of the background
            offset = np.log(expected) + scale
            booster = fit_poisson(X[tr], y_con[tr], offset[tr], seed, nthread)
            dte = xgb.DMatrix(X[te], base_margin=offset[te])
            phi = booster.predict(dte, pred_contribs=True)[:, :k]
            imp_sel += np.abs(phi).sum(axis=0)
            imp_sel_fold[i_fold] = np.abs(phi).mean(axis=0)   # NOTE (01/12/2026)
            shap_sel[te] = phi
            pred_con[te] = booster.predict(dte)
            pred_off[te] = np.exp(offset[te])
        out = (imp_bg / n_bins, imp_sel / n_bins, shap_sel)
        # NOTE (30/11/2026): out-of-fold selection multiplier (selection prediction / its offset) and background log-rate
        out = out + (np.log(pred_con / pred_off), bg_lograte)
        if want_fit:
            const_syn = s_syn * y_syn.sum() / s_syn.sum()
            const_con = s_con * y_con.sum() / s_con.sum()
            fit = dict(dev_expl_bg_on_syn=1 - deviance_poisson(y_syn, pred_syn) / deviance_poisson(y_syn, const_syn),
                       dev_expl_bg_offset_on_contrast=1 - deviance_poisson(y_con, pred_off) / deviance_poisson(y_con, const_con),
                       dev_expl_sel_on_top=1 - deviance_poisson(y_con, pred_con) / deviance_poisson(y_con, pred_off))
            out = out + (fit, imp_bg_fold, imp_sel_fold)   # NOTE (01/12/2026): per-fold importances
        if a.local_stats:   # NOTE (02/12/2026): local summaries, LAST element of the tuple (see header)
            out = out + (local_summaries(np.abs(shap_sel), y_con, pred_off),)
        return out

    def local_summaries(abs_phi, y_con, pred_off):
        """NOTE (02/12/2026): local summaries of |SHAP| (n_bins x k) per column; see the header."""
        res = {"mean": abs_phi.mean(axis=0), "max": abs_phi.max(axis=0)}
        srt = -np.sort(-abs_phi, axis=0)                  # each column sorted, largest first
        for q in (0.005, 0.01, 0.05):
            res[f"top{q}"] = srt[:max(1, int(np.ceil(q * n_bins)))].mean(axis=0)
        w = np.maximum(y_con - pred_off, 0.0)
        res["excess"] = (abs_phi * w[:, None]).sum(axis=0) / w.sum() if w.sum() > 0 else res["mean"]
        unit_mean = pd.DataFrame(abs_phi).groupby(gene_unit).mean().to_numpy()   # units x k
        res["gene_top0.01"] = (-np.sort(-unit_mean, axis=0))[:max(1, int(np.ceil(0.01 * n_units)))].mean(axis=0)
        return res

    # observed data, every seed
    imp_bg_s, imp_sel_s, shap_sum = [], [], np.zeros((n_bins, k))
    imp_bg_fold_s, imp_sel_fold_s = [], []   # NOTE (01/12/2026): per-fold importances, per seed
    log_mult_sum, bg_lograte_sum = np.zeros(n_bins), np.zeros(n_bins)   # NOTE (30/11/2026)
    # NOTE (01/12/2026): parts mode skips the observed fit (it uses no random draws, so the shadows and the simulated
    # counts are the same as in a full run)
    local_obs_s = []   # NOTE (02/12/2026): local summaries per seed (--local_stats)
    for seed in (a.seeds if a.null_range is None else []):
        res_ = chained(y_syn_obs, y_con_obs, seed, want_fit=True)
        imp_bg, imp_sel, shap_sel, log_mult, bg_lograte, fit, imp_bg_fold, imp_sel_fold = res_[:8]
        if a.local_stats:
            local_obs_s.append(res_[8])
        imp_bg_s.append(imp_bg); imp_sel_s.append(imp_sel); shap_sum += shap_sel
        imp_bg_fold_s.append(imp_bg_fold); imp_sel_fold_s.append(imp_sel_fold)
        log_mult_sum += log_mult; bg_lograte_sum += bg_lograte
        fit_rows.append(dict(contrast=contrast, seed=seed, n_bins=n_bins, **fit))
        log(f"  seed {seed}: deviance explained: background on synonymous {fit['dev_expl_bg_on_syn']:.4f}, background "
            f"offset on {contrast} {fit['dev_expl_bg_offset_on_contrast']:.4f}, selection model on top "
            f"{fit['dev_expl_sel_on_top']:.4f}")
    if a.null_range is None:
        imp_bg_s, imp_sel_s = np.array(imp_bg_s), np.array(imp_sel_s)
        imp_bg, imp_sel = imp_bg_s.mean(axis=0), imp_sel_s.mean(axis=0)
        shap_mean = shap_sum / len(a.seeds)
    if a.save_shap and a.null_range is None:   # NOTE (03/12/2026): per-bin SHAP of the selection model (see header)
        B = pd.DataFrame({"binID": d["binID"].to_numpy(), "observed": y_con_obs,
                          "log_sel_multiplier": log_mult_sum / len(a.seeds),
                          "bg_lograte": bg_lograte_sum / len(a.seeds)})
        for col in ("dist.to.closest.OG", "dist.to.closest.TSG"):
            if col in d.columns:
                B[col] = d[col].to_numpy()
        B = pd.concat([B, pd.DataFrame(shap_mean.astype(np.float32), columns=names)], axis=1)
        B.to_csv(f"{a.out_dir}/bins_shap_{contrast}.tsv.gz", sep="\t", index=False, float_format="%.6g")
        log(f"  written bins_shap_{contrast}.tsv.gz ({n_bins} bins, {k} SHAP columns)")
    if a.shap_only:   # NOTE (03/12/2026): no null reruns; importances kept for the reproducibility check
        for j, name in enumerate(names):
            shap_only_rows.append(dict(contrast=contrast, feature=name, shadow=bool(is_shadow[j]),
                                       imp_bg=imp_bg[j], imp_sel=imp_sel[j]))
        continue

    # null of the selection model: parametric bootstrap from a background model fitted on ALL synonymous counts
    syn_mean_all = np.log(y_syn_obs.sum() / s_syn.sum())
    gen = fit_poisson(X, y_syn_obs, np.log(s_syn) + syn_mean_all, a.seeds[0])
    gen_rate = np.exp(gen.predict(xgb.DMatrix(X, base_margin=np.full(n_bins, syn_mean_all)), output_margin=True))
    mu_syn_null = s_syn * gen_rate
    mu_con_null = s_con * gen_rate * y_con_obs.sum() / (s_con * gen_rate).sum()
    log(f"  null generator (background only, no selection): expected totals syn {mu_syn_null.sum():.0f} (observed "
        f"{y_syn_obs.sum():.0f}), {contrast} {mu_con_null.sum():.0f} (observed {y_con_obs.sum():.0f})")
    # NOTE (30/11/2026): driver flags of the bins of this contrast (labels only for the diagnostic)
    if a.driver_check:
        for col in ("dist.to.closest.OG", "dist.to.closest.TSG"):
            if col not in d.columns:
                sys.exit(f"ERROR: --driver_check needs {col} in the dataset")
        flags = {"OG": (d["dist.to.closest.OG"] == 0).to_numpy(), "TSG": (d["dist.to.closest.TSG"] == 0).to_numpy()}
        flags["any"] = flags["OG"] | flags["TSG"]
        log_mult_obs = log_mult_sum / len(a.seeds)
        bg_lograte_obs = bg_lograte_sum / len(a.seeds)
    imp_sel_null, null_auc = [], {"selection_multiplier": [], "background_lograte": []}
    # NOTE (30/11/2026): simulated counts drawn first, in the order of the old sequential loop (syn then contrast per
    # rerun), then the reruns are fitted in parallel threads (--null_workers); the results do not depend on the workers
    # NOTE (01/12/2026): ALL n_null reruns are drawn in every mode (parts included), so the random stream and therefore
    # every simulated dataset is the same whichever subset a job fits.
    sims = []
    for r in range(a.n_null):
        y_syn_sim = rng.poisson(mu_syn_null).astype(float)
        y_con_sim = rng.poisson(mu_con_null).astype(float)
        sims.append((y_syn_sim, y_con_sim))
    threads_per_worker = max(1, a.n_jobs // a.null_workers)

    def one_null(r):
        y_syn_sim, y_con_sim = sims[r]
        return [chained(y_syn_sim, y_con_sim, seed, nthread=threads_per_worker) for seed in null_seeds]

    def summarise(runs):
        """NOTE (01/12/2026): what the rest of the script keeps of one null rerun: the selection importances and the
        null driver AUCs (moved here unchanged from the loop below, so parts can save exactly these numbers)."""
        imp = np.mean([run[1] for run in runs], axis=0)
        auc = {}
        if a.driver_check:
            auc["selection_multiplier"] = {g: roc_auc_score(f.astype(int), np.mean([run[3] for run in runs], axis=0))
                                           for g, f in flags.items() if f.sum() >= 10}
            auc["background_lograte"] = {g: roc_auc_score(f.astype(int), np.mean([run[4] for run in runs], axis=0))
                                         for g, f in flags.items() if f.sum() >= 10}
        if a.local_stats:   # NOTE (02/12/2026): local summaries, mean over the null seeds
            return imp, auc, {st: np.mean([run[-1][st] for run in runs], axis=0) for st in LOCAL_STATS}
        return imp, auc

    if a.null_parts_dir is not None:
        # NOTE (01/12/2026): MERGE mode: read the parts instead of fitting
        summaries = read_null_parts(a.null_parts_dir, contrast, names)
        log(f"  {a.n_null} null reruns read from {a.null_parts_dir} (parts)")
    else:
        todo = range(a.n_null) if a.null_range is None else range(a.null_range[0], a.null_range[1])
        if a.null_workers > 1:
            log(f"  {len(todo)} null reruns ({todo.start}..{todo.stop - 1}) on {a.null_workers} threads x "
                f"{threads_per_worker} XGBoost threads")
            # NOTE (01/12/2026): each rerun is summarised inside its worker, so its per-bin SHAP (n_bins x columns, large
            # with per_feature shadows) is freed at once instead of being kept for the whole slice; same numbers
            all_sums = Parallel(n_jobs=a.null_workers, backend="threading")(
                delayed(lambda r: summarise(one_null(r)))(r) for r in todo)
            summaries = dict(zip(todo, all_sums))
        else:
            summaries = {}
            for r in todo:   # sequential, as before
                summaries[r] = summarise(one_null(r))
    if a.null_range is not None:
        # NOTE (01/12/2026): PARTS mode: write this slice of the null and go to the next contrast
        write_null_part(a.out_dir, contrast, a.null_range, summaries, names)
        continue
    local_null = {st: [] for st in LOCAL_STATS}   # NOTE (02/12/2026)
    for r in range(a.n_null):
        imp_sel_r, auc_r = summaries[r][:2]
        if a.local_stats:
            if len(summaries[r]) < 3:
                sys.exit(f"ERROR: --local_stats but null rerun {r} has no local statistics (parts run without it?)")
            for st in LOCAL_STATS:
                local_null[st].append(summaries[r][2][st])
        imp_sel_null.append(imp_sel_r)
        if a.driver_check:   # NOTE (30/11/2026): AUC (group any) of the scores when no selection exists
            null_auc["selection_multiplier"].append(auc_r["selection_multiplier"])
            null_auc["background_lograte"].append(auc_r["background_lograte"])
        for j, name in enumerate(names):
            null_rows.append(dict(contrast=contrast, feature=name, null_rep=r, imp_sel=imp_sel_r[j]))
        log(f"  null {r + 1}/{a.n_null} done")
    imp_sel_null = np.array(imp_sel_null)

    # NOTE (30/11/2026): driver diagnostic on the observed out-of-fold scores
    if a.driver_check:
        rng_check = np.random.default_rng(a.random_seed + 1)
        for score_name, score in (("selection_multiplier", log_mult_obs), ("background_lograte", bg_lograte_obs)):
            for row in driver_scores(score, flags, rng_check):
                boot = np.array([nb[row["group"]] for nb in null_auc[score_name]])
                row.update(contrast=contrast, score=score_name, null_boot_auc_mean=boot.mean(),
                           null_boot_auc_q95=np.quantile(boot, 0.95),
                           p_boot=(1 + np.sum(np.abs(boot - 0.5) >= abs(row["auc"] - 0.5))) / (1 + len(boot)))
                check_rows.append(row)
                log(f"  driver check {contrast} {score_name} {row['group']} ({row['n_driver_bins']} bins): AUC "
                    f"{row['auc']:.3f} (p_shift {row['p_shift']:.3f}; null bootstrap mean {row['null_boot_auc_mean']:.3f}, "
                    f"q95 {row['null_boot_auc_q95']:.3f}, p_boot {row['p_boot']:.3f}), AP {row['ap_over_base']:.1f}x base")
        mult_tabs.append(pd.DataFrame({"contrast": contrast, "binID": d["binID"], "log_selection_multiplier": log_mult_obs,
                                       "background_lograte": bg_lograte_obs, "driver_OG": flags["OG"],
                                       "driver_TSG": flags["TSG"]}))

    # thresholds and labels
    thr_bg = imp_bg[is_shadow].max()
    thr_sel = imp_sel[is_shadow].max()
    # NOTE (01/12/2026): shadow condition of each model as a vector (bg_pass, sel_pass). max mode: above the max of all
    # shadows (as before). per_feature mode: vote over folds against the feature's own copies (see header).
    bg_pass, sel_pass = imp_bg > thr_bg, imp_sel > thr_sel
    if a.shadow_mode == "per_feature":
        fold_bg = np.mean(imp_bg_fold_s, axis=0)     # folds x columns, mean over seeds
        fold_sel = np.mean(imp_sel_fold_s, axis=0)
        frac_bg, frac_sel = np.full(k, np.nan), np.full(k, np.nan)
        thr_bg, thr_sel = np.full(k, np.nan), np.full(k, np.nan)
        for j, cols in own_copies.items():
            frac_bg[j] = np.mean(fold_bg[:, j] > fold_bg[:, cols].max(axis=1))
            frac_sel[j] = np.mean(fold_sel[:, j] > fold_sel[:, cols].max(axis=1))
            thr_bg[j], thr_sel[j] = imp_bg[cols].max(), imp_sel[cols].max()   # descriptive only
        bg_pass = np.nan_to_num(frac_bg, nan=0.0) >= a.used_frac_folds    # shadow rows (NaN) never pass
        sel_pass = np.nan_to_num(frac_sel, nan=0.0) >= a.used_frac_folds
    thr_bg = np.broadcast_to(thr_bg, (k,)); thr_sel = np.broadcast_to(thr_sel, (k,))
    p_sel = (1 + (imp_sel_null >= imp_sel).sum(axis=0)) / (1 + a.n_null)
    z_sel = (imp_sel - imp_sel_null.mean(axis=0)) / imp_sel_null.std(axis=0, ddof=1)
    # NOTE (30/11/2026): corrected p values over the real features (shadows excluded): BH and max-T (see header)
    real_j = np.where(~is_shadow)[0]
    null_mean, null_sd = imp_sel_null.mean(axis=0), imp_sel_null.std(axis=0, ddof=1)
    null_sd_safe = np.where(null_sd > 0, null_sd, np.nan)   # a feature never used in the nulls has sd 0: left out of the max
    z_null = (imp_sel_null[:, real_j] - null_mean[real_j]) / null_sd_safe[real_j]
    max_null = np.nanmax(z_null, axis=1)                   # one maximum per null rerun
    z_obs = (imp_sel - null_mean) / null_sd_safe
    p_maxT = np.full(k, np.nan)
    for j in real_j:
        if np.isnan(z_obs[j]):   # null sd 0: the observed importance is compared with the constant null directly
            p_maxT[j] = 1.0 if imp_sel[j] <= null_mean[j] else 1 / (1 + a.n_null)
        else:
            p_maxT[j] = (1 + np.sum(max_null >= z_obs[j])) / (1 + a.n_null)
    p_bh = np.full(k, np.nan)
    order = real_j[np.argsort(p_sel[real_j])]
    m = len(real_j)
    ranked = p_sel[order] * m / np.arange(1, m + 1)
    p_bh[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    n_sd0 = int(np.sum(null_sd[real_j] == 0))
    if n_sd0:
        log(f"  {contrast}: {n_sd0} real features with null sd 0 (never used in the null reruns): left out of the max-T")
    for j, name in enumerate(names):
        bg_sig = bool(bg_pass[j])                                   # NOTE (01/12/2026): shadow condition as a vector
        sel_sig = bool(sel_pass[j] and p_sel[j] < a.alpha)
        label = {(True, False): "O", (False, True): "S", (True, True): "both", (False, False): "none"}[(bg_sig, sel_sig)]
        # NOTE (30/11/2026): same rule with the family-wise max-T p (NaN for shadows)
        sel_sig_maxT = bool(sel_pass[j] and p_maxT[j] < a.alpha) if not is_shadow[j] else False
        label_maxT = {(True, False): "O", (False, True): "S", (True, True): "both",
                      (False, False): "none"}[(bg_sig, sel_sig_maxT)]
        xj = X[:, j]; ok = ~np.isnan(xj)
        direction = spearmanr(xj[ok], shap_mean[ok, j])[0] if ok.sum() > 2 else np.nan
        prior = (L.loc[name, contrast].strip().upper() if (L is not None and name in L.index) else "")
        row = dict(contrast=contrast, feature=name, shadow=bool(is_shadow[j]),
                   imp_bg=imp_bg[j], imp_bg_sd=imp_bg_s[:, j].std(ddof=1), thr_bg=thr_bg[j], bg_sig=bg_sig,
                   imp_sel=imp_sel[j], imp_sel_sd=imp_sel_s[:, j].std(ddof=1), thr_sel=thr_sel[j],
                   imp_sel_null_mean=imp_sel_null[:, j].mean(), p_sel=p_sel[j], z_sel=z_sel[j],
                   sel_sig=sel_sig, direction=direction, label=label, prior_label=prior,
                   p_sel_bh=p_bh[j], p_sel_maxT=p_maxT[j], sel_sig_maxT=sel_sig_maxT,
                   label_maxT=label_maxT)   # NOTE (30/11/2026)
        if a.shadow_mode == "per_feature":   # NOTE (01/12/2026): fraction of folds won against its own copies
            row.update(frac_folds_bg=frac_bg[j], frac_folds_sel=frac_sel[j])
        result_rows.append(row)
    if a.local_stats:   # NOTE (02/12/2026): the same null tests on every local summary (no shadow bar)
        for st in LOCAL_STATS:
            obs_st = np.mean([ls[st] for ls in local_obs_s], axis=0)
            nul_st = np.array(local_null[st])
            p_st = (1 + (nul_st >= obs_st).sum(axis=0)) / (1 + a.n_null)
            mu_st, sd_st = nul_st.mean(axis=0), nul_st.std(axis=0, ddof=1)
            sd_safe = np.where(sd_st > 0, sd_st, np.nan)
            max_st = np.nanmax((nul_st[:, real_j] - mu_st[real_j]) / sd_safe[real_j], axis=1)
            z_st = (obs_st - mu_st) / sd_safe
            pmax_st = np.full(k, np.nan)
            for j in real_j:
                if np.isnan(z_st[j]):
                    pmax_st[j] = 1.0 if obs_st[j] <= mu_st[j] else 1 / (1 + a.n_null)
                else:
                    pmax_st[j] = (1 + np.sum(max_st >= z_st[j])) / (1 + a.n_null)
            pbh_st = np.full(k, np.nan)
            order_st = real_j[np.argsort(p_st[real_j])]
            ranked_st = p_st[order_st] * len(real_j) / np.arange(1, len(real_j) + 1)
            pbh_st[order_st] = np.minimum(1.0, np.minimum.accumulate(ranked_st[::-1])[::-1])
            for j, name in enumerate(names):
                local_rows.append(dict(contrast=contrast, feature=name, shadow=bool(is_shadow[j]), stat=st,
                                       obs=obs_st[j], null_mean=mu_st[j], null_sd=sd_st[j], p=p_st[j],
                                       p_bh=pbh_st[j], p_maxT=pmax_st[j]))
        loc_df = pd.DataFrame([r for r in local_rows if r["contrast"] == contrast and not r["shadow"]])
        log(f"  {contrast}: local statistics, real features with max-T p < {a.alpha}: " + "; ".join(
            f"{st} {int((loc_df.loc[loc_df['stat'] == st, 'p_maxT'] < a.alpha).sum())}" for st in LOCAL_STATS))
    R = pd.DataFrame([r for r in result_rows if r["contrast"] == contrast])
    real, shad = R[~R["shadow"]], R[R["shadow"]]
    log(f"  {contrast}: labels {real['label'].value_counts().to_dict()}; shadows with p_sel < {a.alpha}: "
        f"{int((shad['p_sel'] < a.alpha).sum())} of {len(shad)} (shadows can never pass the shadow rule)")
    log(f"  {contrast}: labels with max-T p (family-wise) {real['label_maxT'].value_counts().to_dict()}; "
        f"S/both with max-T: {sorted(real.loc[real['label_maxT'].isin(['S', 'both']), 'feature'])}")   # NOTE (30/11/2026)
    if L is not None:
        T = pd.crosstab(real["prior_label"], real["label"])
        T.to_csv(f"{a.out_dir}/label_vs_prior_{contrast}.tsv", sep="\t")
        log(f"  {contrast}: new label (columns) vs prior label (rows):\n{T.to_string()}")

if a.null_range is not None:   # NOTE (01/12/2026): parts mode writes only its null slices
    log(f"parts mode: null reruns {a.null_range[0]}..{a.null_range[1] - 1} written in {a.out_dir}; run the merge "
        f"(--null_parts_dir {a.out_dir}) once every slice is done")
    sys.exit(0)
if a.shap_only:   # NOTE (03/12/2026): observed fits only
    pd.DataFrame(shap_only_rows).to_csv(f"{a.out_dir}/shap_only_importance.tsv", sep="\t", index=False)
    pd.DataFrame(fit_rows).to_csv(f"{a.out_dir}/model_fit.tsv", sep="\t", index=False)
    log(f"--shap_only: written shap_only_importance.tsv, model_fit.tsv, bins_shap_<contrast>.tsv.gz in {a.out_dir}")
    sys.exit(0)
pd.DataFrame(result_rows).to_csv(f"{a.out_dir}/chained_identity.tsv", sep="\t", index=False)
pd.DataFrame(null_rows).to_csv(f"{a.out_dir}/chained_null.tsv", sep="\t", index=False)
pd.DataFrame(fit_rows).to_csv(f"{a.out_dir}/model_fit.tsv", sep="\t", index=False)
if a.local_stats:   # NOTE (02/12/2026)
    pd.DataFrame(local_rows).to_csv(f"{a.out_dir}/chained_identity_local.tsv", sep="\t", index=False)
    log(f"written chained_identity_local.tsv in {a.out_dir}")
if a.driver_check:   # NOTE (30/11/2026)
    pd.DataFrame(check_rows).to_csv(f"{a.out_dir}/driver_check.tsv", sep="\t", index=False)
    pd.concat(mult_tabs).to_csv(f"{a.out_dir}/selection_multiplier.tsv", sep="\t", index=False)
    log(f"written driver_check.tsv, selection_multiplier.tsv in {a.out_dir}")
log(f"written chained_identity.tsv, chained_null.tsv, model_fit.tsv in {a.out_dir}")
