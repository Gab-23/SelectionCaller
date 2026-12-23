#!/usr/bin/env python
"""
BURNER (11/12/2026, Gab) - CORE TEST at the level of groups of correlated predictors: which groups carry signal in
EVERY alteration layer (any sign)? Meant to build the core of a CNA placement null (core = signal in all layers;
intersected afterwards with the mutation O labels).

Layers (as pilot_pooled_background.py, same inputs and exposures; Gab 11/12: synonymous only for mutations, CNA as
BREAKPOINTS, not frequency):
  syn       synonymous mutations per bin (mut_n_syn), exposure = context-weighted synonymous sites (wsites_syn),
            bins with cds_bp >= --min_exonic_bp
  cna_gain  patients with >= 1 breakpoint of a GAIN segment in the bin, exposure = patients x mean array probes
  cna_loss  same for LOSS segments
  Two filters (Gab 11/12):
  - breakpoints of ARM- and CHROMOSOME-level segments removed (other mechanism, centromeric breakpoints): a segment is
    chromosome-level if it covers >= --whole_frac of its chromosome (bp, chromosome end = last dataset bin), else
    arm-level if it covers >= --whole_frac of one arm (p = start of the chromosome - centromere start, q = centromere
    end - chromosome end). Same rule as cna_decoy_frequency.py, measured in bp instead of backbone bins.
  - bins within --driver_window bp of an IntOGen driver of the cohort (Compendium_Cancer_Genes.tsv, CANCER_TYPE ==
    cohort; gene body from GENCODE PC v45) removed from ALL three layers (selection kept out of the core test).
Groups: features clustered as in pilot_predictor_identity.py (Spearman, distance 1 - |rho|, complete linkage, cut at
  |rho| >= --redundancy_rho), on the 100 kb matrix after preprocessing.
Model per layer: ridge Poisson GLM, log mu = log exposure + intercept + x . b, features z-scored on the training
  chromosomes, leave one chromosome out. Ridge per layer tuned once on the FULL model (grid --ridges, best held-out
  deviance; optimistic in the same way for every comparison), then fixed.
Test per group G and layer l:
  unique gain  = held-out deviance explained of the full model (all groups) - same without G
  null         = the same gain with G's columns circularly shifted along the genome-ordered bins (one shift for all
                 columns of G, the same shifted matrix for the three layers), --n_shifts shifts, shift uniform in
                 [10%, 90%] of the bins
  p_l          = (1 + #null gains >= observed) / (n_shifts + 1)
  p_core       = max over layers of p_l (intersection-union test: core = signal in EVERY layer); q_core = BH over groups
  marginal gain (sensitivity, no null): dev explained of G alone - intercept only
Mutation labels (07/12 tuned run, 20 kb, analyses/v4/<C>/20000bp/bg_threshold_tuning/mut_{mis,trunc}/tuned_labels.tsv):
  per group, members O (bg_sig_tuned in mis or trunc) and S (p_sel_bh < 0.2 in mis or trunc), as in the 11/12 step 0.

Outputs (--out_dir, default analyses/v4/<C>/100000bp/core_group_test):
  groups.tsv            feature, group, members of its group
  core_test.tsv         per group: members, per layer unique gain, null mean, p, marginal gain, sign; p_core, q_core,
                        mutation labels of the members
  coefficients.tsv      full-data fit per layer: coefficient of every feature (z-scored scale)
  null_gains.tsv.gz     every null gain (group, shift, layer)
  layer_counts.tsv      per bin: counts, exposures, kept or not (driver window)
  log.txt
NOTE (11/12/2026, Gab, after the first run: no test of core membership, threshold rule instead):
  --redundancy_rho 0.7 --one_per_group: ONE randomly chosen member per group (seed --rep_seed) enters the models;
  --n_shifts 0: no shift test (core_test.tsv / null_gains.tsv.gz not written);
  core_threshold.tsv: per group, the representative's full-data coefficient per layer; core = |coef| >= --thr in EVERY
    layer (the 04/12 threshold rule, log rate per SD); a core representative brings back all members of its group,
    each with its mutation labels;
  fixes: --syn_counts <copy_neutral_syn/syn_counts.tsv> (make_copy_neutral_syn_counts.py; dosage removed): syn count =
    syn_neutral, exposure = wsites_syn x n_neutral / n_cases, rows need n_neutral >= --min_neutral_patients (as
    pilot_pooled_background.py); ridge grid extended to 1e7 (the first run chose the top of the old grid, 1e4).
NOTE (11/12/2026, Gab: "do step 1 on BRCA"): --step1_from <core_threshold.tsv of a --one_per_group run with the SAME
  --redundancy_rho / --rep_seed> compares predictor SETS (one representative per group) on the CNA breakpoint layers
  only (cna_gain, cna_loss): does the core set describe where CNAs break better than random sets of the same size?
    core_O    representatives of the core groups that are not S on mutations (Gab 11/12: O + unlabelled members,
              one per group)
    core_S    representatives of the core groups that are S on mutations
    all       every representative (all groups)
    random    --n_random sets of len(core_O) representatives drawn from all groups (seed --seed)
  Per set and layer: ridge tuned on the held-out deviance (same grid), held-out deviance explained (LOCO) on all CNA
  bins and on GENE-DESERT bins only (no protein-coding gene overlapping the bin and the closest one >= --desert_dist
  bp away; the model is fitted on all bins, only the scoring is restricted). Output step1_sets.tsv (one row per set and
  layer) and step1_summary.tsv (core_O vs the random sets: rank, share of random sets it beats); then exit.
NOTE (11/12/2026, Gab: "first define a core, then the modules, use that to generate a null"): --forward_from
  <core_threshold.tsv of a --one_per_group run with the SAME --redundancy_rho / --rep_seed / --whole_frac> = FORWARD
  MODULE SELECTION per CNA layer (cna_gain, cna_loss separately), on group representatives:
    start   the full core (every core group, no O/S filter)
    round   ridge retuned on the current set (grid --ridges); every remaining group's representative added in turn ->
            held-out deviance explained gain (LOCO); the best candidate is KEPT only if its gain beats the 95th
            percentile of --forward_shifts null gains; --forward_null max (default): per shift, the best gain over
            ALL remaining candidates shifted by it (max of shadows: the winner is the best of many); matched: the
            winner's own shifts only (kept 2 pure-noise predictors in the toy, 11/12); else stop (also at
            --forward_max_rounds)
    output  forward_<layer>.tsv (one row per round: candidate, gain, shifted q95, kept, dev explained, ridge, the
            runner-up) and forward_final_sets.tsv (final predictors per layer, core or module); log_forward.txt
NOTE (11/12/2026, Gab: assign contested predictors to the role where they "win more"): --null_drop_from
  <forward_final_sets.tsv> --null_drop F1 F2 ...: per CNA layer, held-out deviance explained (ridge tuned, LOCO) of the
  final null set and of the same set without each Fi -> null_drop.tsv (dev_expl_full, dev_expl_without, share = drop /
  dev_expl_full), log_null_drop.txt; then exit.
NOTE (11/12/2026, Gab: "now do step 2 on BRCA") --step2_null F1 F2 ...: GENERATIVE CNA NULL and its test.
  Placement model per CNA layer: breakpoint propensity b(x) = probe density(x) x exp(alpha + x . beta) of the bin, beta
    from the breakpoint GLM (offset log(patients x probe density), drivers +-1 Mb excluded, ridge tuned), fitted
    LEAVE ONE CHROMOSOME OUT: b on a chromosome comes from the model fitted without it. Bins absent from the dataset
    (blacklist / filtered) or without probes: b = 0 (no breakpoint possible there).
  Events: every altered FOCAL segment (same filters as the breakpoints) keeps its patient, type and length in bins L;
    its position is regenerated GENOME-WIDE (any chromosome where it fits, Claude's choice, as the "genome" decoys):
    start s with probability b(s) b(s + L - 1) / Z_L (both ends must break). Expected events covering bin x =
    sum over events of P(cover x), exact (prefix sums per distinct L; no sampling).
  Nulls compared: exposure_only (beta = 0: probe density only, ~ the uniform decoys), null (the --step2_null
    predictors), all (every group representative).
  Read-out per protein-coding gene (GENCODE PC v45, symbol unique on its chromosome; its midpoint bin): observed focal
    events covering it vs expected; score log2((obs + 1) / (exp + 1)); AP / base rate for CGC v103 genes with code A
    (gains) / D (losses), tier 1 and tier 1+2, split by IntOGen driver of the cohort; calibration: median score of
    non-CGC genes, Spearman obs vs exp over bins. Outputs step2_genes.tsv.gz, step2_summary.tsv, step2_bins.tsv.gz.
NOTE (11/12/2026, Gab: "use the IntOGen list and refit the breakpoint model") --drop_driver_segments: focal altered
  segments overlapping (GENCODE PC v45 coordinates) an IntOGen driver of the cohort are removed BEFORE their
  breakpoints are counted (whole selected events out, not only the bins near the driver); the driver +- window bin
  exclusion is kept as before. Events placed by step 2 are NOT changed by this flag. Step 2 now also logs the held-out
  deviance explained of each propensity model.
NOTE (11/12/2026, Gab: "inverse length" fixed weight - the longer the event, the more likely it is selected)
  --length_weight inverse: each focal breakpoint is weighted w = min(1, 1 / L_Mb) (L = length of its segment); per
  patient x layer x bin the LARGEST weight is kept (a short event ending there counts as short), and bin counts are
  sums of weights (non-integer: the Poisson fit works the same, deviances are not comparable with unweighted runs).
  Exposure, filters and step-2 events are unchanged. Default 'none' = previous behaviour (weight 1).
NOTE (13/12/2026, Gab: "clean target first: censored edges, gap rule and probed arm length"). Top breakpoint spikes
  sat at centromere / heterochromatin edges: an end next to a region without probes is CENSORED (the event reached at
  least there, its true end is unknown), like a chromosome end, and carries no information on breakpoint placement.
  --censor_gap G > 0: per patient x chromosome, ALL segments (altered or not) sorted by start; a segment START is
    censored if the gap to the furthest end of the patient's previous segments is > G bp, an END if the gap to the
    patient's next segment start is > G bp (segment boundaries are probes, so such a gap has no probes). With
    --merge_gap, an event inherits the censoring of its outermost start / end. Censored ends are skipped like the
    chromosome ends; dropped counts are logged per side and layer. Default 0 = off (previous behaviour).
  --probed_arms (needs --censor_gap): UNPROBED regions = union over patients of the gaps > G between consecutive
    segments (same array for every patient: a gap in one patient's segmentation is a probe-free stretch for all);
    the --whole_frac rule then uses PROBED bp (bp minus unprobed bp) for the chromosome, the arm and the segment's
    overlap, so a whole-arm event is not called focal because the heterochromatin cannot be covered. Unprobed bp per
    chromosome arm are logged. Applied to the chromosome-level rule as well as the arm rule (same reason).
  Why not the union of segment coverage (proposed first): GDC segments can SPAN probe-free regions (e.g. one BRCA
  segment chr1:113.6-161.9 Mb crosses the centromere and 1q12), so coverage marks heterochromatin as probed.
NOTE (13/12/2026, Gab: "add the union-based censoring"): --censor_union (needs --probed_arms). The per-patient gap rule
  missed long events at the edges of unprobed stretches (unweighted run: 9_685, 19_239 still on top), probably because
  some patients have probes inside a stretch, so their own gap is < --censor_gap. With --censor_union an event START is
  also censored if an unprobed stretch of the union contains it or ends at most --censor_union_dist bp before it, and an
  END if a stretch contains it or starts at most --censor_union_dist bp after it (default: one bin). Only the side facing
  the stretch counts: an event that starts just before a stretch and continues across it keeps its start. Counts
  censored by each rule are logged.
NOTE (14/12/2026, Gab: "use the merged events in the generator"): with --merge_gap > 0, step 2 observes and re-places
  the MERGED focal events (the same units the breakpoint background is learned on), not the raw segments; events
  touching IntOGen drivers are KEPT in step 2 (--drop_driver_segments only removes them from the breakpoint counts).
  With --merge_gap 0 step 2 is unchanged (segments). Agreed generator rules (Gab 14/12): P(start) proportional to
  b(start) x b(end); genome-wide placement; focal events only.
NOTE (14/12/2026, Gab: "re-place terminal events as terminal"): --terminal_anchor. The first frequency null had no
  relation with the observed (Spearman ~0): events touching a chromosome end (TERMINAL: the patient's first or last
  segment on the chromosome is part of the event) are ~50% of the covered bp, but were re-placed anywhere, which gives
  an arch (low coverage at every chromosome end). With --terminal_anchor, INTERSTITIAL events keep P ~ b(start) x
  b(end); TERMINAL events are re-placed at a chromosome end - any chromosome, p or q end, anchored at the first / last
  PROBED bin (acrocentric p arms have no probes) - keeping their length, with P ~ b(internal end) only (the telomeric
  side is not a breakpoint, as in the breakpoint background, which skips chromosome ends). Counts per kind are logged.
NOTE (14/12/2026, Gab: "add the arm-level events and the patient-aware null") --patient_null R (needs --merge_gap > 0):
  a SAMPLED null, R replicates, with the 'null' breakpoint propensity b. Rules agreed with Gab 14/12:
  - every merged altered event of a patient is re-placed: chromosome-level events on a random chromosome, arm-level
    events on a random arm, P proportional to probed length (number of bins with probes); the re-placed event covers
    the whole probed chromosome / arm (first to last probed bin; acrocentric p arms have no probes -> not a target);
    focal events as in the exact null (interstitial P ~ b(start) x b(end); terminal events anchored with
    --terminal_anchor), keeping their length;
  - patient-aware: a re-placed event may not overlap ANY other event of the same patient (gain or loss);
  - placement order per patient: chromosome, then arm, then focal events by decreasing length; an event with no free
    valid position is dropped and counted in the log.
  Frequencies (patients with an event covering the bin, per layer): focal-only and all events (focal + arm +
  chromosome), observed and null (mean and SD over replicates). Outputs step2_patient_bins.tsv.gz and
  step2_patient_reps.npz (per-replicate counts, for the test, later).
NOTE (14/12/2026, Gab: "keep arm events fixed for the focal null") --fix_large_events (with --patient_null): arm and
  chromosome events are NOT re-placed: each stays at its observed position and occupies that patient's genome; only
  focal events are re-placed around them. This is the focal null (arm events = background of focal events); without
  the flag the run is the arm null (arm events re-placed). Fixed events may overlap each other as observed (merging).
NOTE (14/12/2026, Gab: "rebuild the background with fragile sites"; modules enter only the layer where the forward
  selection on the clean target kept them) --step2_null_gain_extra F ... / --step2_null_loss_extra F ...: predictors
  added to the 'null' model of ONE layer only (e.g. eigen_5 for gains, num.overlapping.FGS for losses). Default none =
  unchanged.
NOTE (14/12/2026, Gab: "use 3 Mb as cutoff and rerun the focal test") --short_max_bp X: step 2 observes, re-places and
  counts only SHORT focal events (merged event end - start <= X bp); longer focal events are treated like arm events:
  with --patient_null they stay at their observed position and occupy the patient's genome (needs --fix_large_events),
  and they are not counted in the focal frequency (they are in the 'all events' one). The breakpoint background is
  unchanged (learned on all focal events). Default 0 = off.
NOTE (15/12/2026, Gab: "test only homozygous deletions on essential genes", threshold -1.3, generator null)
  --deep_max_seg_mean T (T < 0): step 2 observes, re-places and counts only DEEP deletions = altered focal loss
  SEGMENTS (not merged events: merging would label the shallow loss in between as deep) with seg_mean < T. With
  --patient_null, a patient's deep deletions only block each other (they usually sit inside that patient's shallow
  losses, so shallow and arm events are not placed and do not block); with --short_max_bp, long deep deletions stay in
  place. The gain layer is empty. Placement weights = the loss breakpoint background (learned on all focal losses).
  Default 0 = off.
Usage (cluster, pilot env, project root):
  python core_group_test.py --cohort BRCA [--n_shifts 100] [--workers 30]
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one thread per worker (pooled fits)
    os.environ[v] = "1"
import argparse, re, sys, time   # NOTE (16/12/2026): re for the dataset bin-size check
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

DATASETS = {
    "BRCA": "data/feature_matrix/hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_"
            "carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
    "LUAD": "data/feature_matrix/hg38_binned_100000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_"
            "carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11"}
SEGMENTS = {"BRCA": "resources/GDC/CNAs/aggregated/BRCA_female.bed", "LUAD": "resources/GDC/CNAs/aggregated/LUAD_ALL.bed"}
LAYERS = ["syn", "cna_gain", "cna_loss"]

p = argparse.ArgumentParser()
p.add_argument("--cohort", required=True, choices=["BRCA", "LUAD"])
p.add_argument("--root", default=".", help="project root (toy tests use another folder)")
p.add_argument("--bin_size", type=int, default=100_000)
# NOTE (16/12/2026): DATASETS below holds only the 100 kb matrices, while --bin_size drives the segment-to-bin
# arithmetic. Running --bin_size 20000 therefore read the 100 kb matrix silently and produced a meaningless fit
# (0 core groups, held-out deviance ~0.002). --dataset makes the matrix explicit, and the check after it refuses a
# matrix whose own bin size does not match --bin_size.
p.add_argument("--dataset", default=None,
               help="feature matrix to use; default = the cohort's entry in DATASETS (100 kb)")
p.add_argument("--min_probes", type=float, default=50)
p.add_argument("--min_abs_seg_mean", type=float, default=0.2)
p.add_argument("--min_exonic_bp", type=float, default=500)
p.add_argument("--whole_frac", type=float, default=0.9)
p.add_argument("--driver_window", type=int, default=1_000_000)
p.add_argument("--redundancy_rho", type=float, default=0.5)
p.add_argument("--ridges", type=float, nargs="+", default=[1, 10, 100, 1000, 1e4, 1e5, 1e6, 1e7])   # NOTE (11/12/2026): was up to 1e4
p.add_argument("--one_per_group", action="store_true", help="one random member per group in the models (NOTE 11/12/2026)")
p.add_argument("--rep_seed", type=int, default=1)
p.add_argument("--thr", type=float, default=0.01, help="threshold rule: |coef| >= thr in every layer")
p.add_argument("--syn_counts", default=None, help="copy_neutral_syn/syn_counts.tsv (dosage-free syn, NOTE 11/12/2026)")
p.add_argument("--min_neutral_patients", type=int, default=20)
p.add_argument("--step1_from", default=None, help="core_threshold.tsv: run step 1 (set comparison), NOTE 11/12/2026")
p.add_argument("--n_random", type=int, default=200)
p.add_argument("--step1_core", choices=["O", "all"], default="O",
               help="step 1 reference set: core_O (not S on mutations) or core_all (every core group, no O/S filter; "
                    "NOTE 11/12/2026, Gab: drop the O/S definition); random sets have its size")
p.add_argument("--desert_dist", type=float, default=500_000)
p.add_argument("--forward_from", default=None, help="core_threshold.tsv: forward module selection (NOTE 11/12/2026)")
p.add_argument("--forward_shifts", type=int, default=20)
p.add_argument("--forward_max_rounds", type=int, default=30)
p.add_argument("--null_drop_from", default=None, help="forward_final_sets.tsv (NOTE 11/12/2026)")
p.add_argument("--merge_gap", type=float, default=0,
               help="merge same-type altered segments of a patient closer than this (bp) into events (NOTE 11/12/2026)")
p.add_argument("--length_weight", choices=["none", "inverse"], default="none",
               help="weight of each breakpoint by its segment length (NOTE 11/12/2026)")
p.add_argument("--censor_gap", type=float, default=0,
               help="segment ends next to a probe-free gap > this (bp) are censored, not breakpoints (NOTE 13/12/2026)")
p.add_argument("--probed_arms", action="store_true",
               help="arm / chromosome rule on probed bp (unprobed = gaps > --censor_gap; NOTE 13/12/2026)")
p.add_argument("--censor_union", action="store_true",
               help="also censor ends facing an unprobed stretch of the union (needs --probed_arms; NOTE 13/12/2026)")
p.add_argument("--censor_union_dist", type=float, default=None, help="bp; default = --bin_size")
p.add_argument("--terminal_anchor", action="store_true",
               help="step 2: re-place terminal events at chromosome ends, weighted by their internal end (NOTE 14/12/2026)")
p.add_argument("--patient_null", type=int, default=0,
               help="step 2: replicates of the sampled patient-aware null with arm / chromosome events (NOTE 14/12/2026)")
p.add_argument("--fix_large_events", action="store_true",
               help="--patient_null: keep arm / chromosome events at their observed position (NOTE 14/12/2026)")
p.add_argument("--deep_max_seg_mean", type=float, default=0,
               help="step 2: only deep deletions (loss segments with seg_mean < this, negative) (NOTE 15/12/2026)")
p.add_argument("--short_max_bp", type=float, default=0,
               help="step 2: only focal events <= this length (bp) are re-placed and counted (NOTE 14/12/2026)")
p.add_argument("--drop_driver_segments", action="store_true",
               help="remove focal segments overlapping an IntOGen driver before counting breakpoints (NOTE 11/12/2026)")
p.add_argument("--step2_null", nargs="*", default=None, help="predictors of the CNA null: run step 2 (NOTE 11/12/2026)")
p.add_argument("--step2_null_gain_extra", nargs="*", default=[],
               help="extra predictors of the 'null' model for gains only (NOTE 14/12/2026)")
p.add_argument("--step2_null_loss_extra", nargs="*", default=[],
               help="extra predictors of the 'null' model for losses only (NOTE 14/12/2026)")
p.add_argument("--null_drop", nargs="*", default=[], help="predictors to drop one at a time from the null")
p.add_argument("--forward_null", choices=["matched", "max"], default="max",
               help="matched: the winner vs its own shifts; max: the winner vs the best SHIFTED candidate of every shift "
                    "(accounts for picking the best of many; NOTE 11/12/2026, matched kept noise in the toy)")
p.add_argument("--n_shifts", type=int, default=100)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--workers", type=int, default=30)
p.add_argument("--out_dir", default=None)
a = p.parse_args()
if a.deep_max_seg_mean > 0:   # NOTE (15/12/2026)
    sys.exit(f"ERROR: --deep_max_seg_mean {a.deep_max_seg_mean} must be negative (a log2 ratio threshold, e.g. -1.3)")
if a.short_max_bp > 0 and a.patient_null > 0 and not a.fix_large_events:   # NOTE (14/12/2026)
    sys.exit("ERROR: --short_max_bp with --patient_null needs --fix_large_events (long focal events stay in place)")
if a.fix_large_events and a.patient_null <= 0:   # NOTE (14/12/2026)
    sys.exit("ERROR: --fix_large_events needs --patient_null > 0 (it only changes the patient-aware null)")
R0 = a.root
out = a.out_dir or f"{R0}/analyses/v4/{a.cohort}/{a.bin_size}bp/core_group_test"
os.makedirs(out, exist_ok=True)
t0 = time.time()
# NOTE (11/12/2026): step 1 writes its own log (it overwrote the log of the threshold run in the same folder)
log_file = open(f"{out}/log_step2.txt" if a.step2_null is not None else
                f"{out}/log_null_drop.txt" if a.null_drop_from is not None else
                f"{out}/log_forward.txt" if a.forward_from is not None else
                f"{out}/log.txt" if a.step1_from is None else f"{out}/log_step1_core_{a.step1_core}.txt", "w")


def log(msg):
    line = f"[{time.time() - t0:.0f}s] {msg}"
    print(line, flush=True)
    log_file.write(line + "\n"); log_file.flush()


log(f"settings: {vars(a)}")

# ======================================== features (same rules as pilot_pooled_background.py) =======================
# NOTE (16/12/2026): the matrix is --dataset when given, otherwise the cohort's 100 kb default. Its own bin size is
# read from the name (hg38_binned_<bp>_...) and must match --bin_size: mixing them gives a silently wrong fit.
dataset_path = a.dataset if a.dataset else DATASETS[a.cohort]
dataset_bp = re.search(r"hg38_binned_(\d+)_", os.path.basename(dataset_path))
if not dataset_bp:
    sys.exit(f"ERROR: cannot read the bin size from the dataset name '{os.path.basename(dataset_path)}'; "
             f"it must contain 'hg38_binned_<bp>_'.")
if int(dataset_bp.group(1)) != a.bin_size:
    sys.exit(f"ERROR: --bin_size {a.bin_size} but the dataset is binned at {dataset_bp.group(1)} bp "
             f"({os.path.basename(dataset_path)}). Pass --dataset with the matrix of the right resolution.")
D = pd.read_csv(f"{R0}/{dataset_path}", sep="\t")
W = pd.read_csv(f"{R0}/analyses/v4/{a.cohort}/{a.bin_size}bp/context_weighted_sites_pooled/bin_weighted_sites.tsv",
                sep="\t", dtype={"binID": str})
if "wsites_syn" not in W.columns:
    sys.exit("ERROR: bin_weighted_sites.tsv has no wsites_syn column")
D = D.merge(W[["binID", "wsites_syn"]], on="binID", how="left")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
# genome order (needed by the circular shift): 1..22, X, Y, then by bin index
chr_rank = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24}
unknown = sorted(set(D["chr"]) - set(chr_rank))
if unknown:
    sys.exit(f"ERROR: unexpected chromosomes in the dataset: {unknown}")
D = D.assign(_r=D["chr"].map(chr_rank)).sort_values(["_r", "idx"]).drop(columns="_r").reset_index(drop=True)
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
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = np.log10(1 + D[c])

# ======================================== groups of correlated features ==============================================
rho = D[FEATS].corr(method="spearman").abs().fillna(0)
dist = 1 - rho.to_numpy()
np.fill_diagonal(dist, 0)
tree = linkage(squareform(dist, checks=False), method="complete")
gid = fcluster(tree, t=1 - a.redundancy_rho, criterion="distance")
G = pd.DataFrame({"feature": FEATS, "group": gid})
G["members"] = G["group"].map(G.groupby("group")["feature"].apply(lambda s: ",".join(s)))
G.to_csv(f"{out}/groups.tsv", sep="\t", index=False)
GROUPS = sorted(G["group"].unique())
cols_of = {g: np.where(G["group"].to_numpy() == g)[0] for g in GROUPS}
log(f"groups (complete linkage, |rho| >= {a.redundancy_rho}): {len(GROUPS)} from {len(FEATS)} features; "
    f"largest {G['group'].value_counts().max()}")
MEMBERS = {g: [FEATS[j] for j in cols_of[g]] for g in GROUPS}
if a.one_per_group:
    rng_rep = np.random.default_rng(a.rep_seed)
    REP = {g: MEMBERS[g][int(rng_rep.integers(len(MEMBERS[g])))] for g in GROUPS}
    MODEL_FEATS = [REP[g] for g in GROUPS]
    cols_of = {g: np.array([i]) for i, g in enumerate(GROUPS)}       # column of the representative in the model
    G["representative"] = G["group"].map(REP)
    G.to_csv(f"{out}/groups.tsv", sep="\t", index=False)
    log(f"one random member per group (seed {a.rep_seed}): {len(MODEL_FEATS)} model predictors; representatives of "
        f"multi-member groups: " + "; ".join(f"{REP[g]} <- {','.join(MEMBERS[g])}" for g in GROUPS if len(MEMBERS[g]) > 1))
else:
    MODEL_FEATS = list(FEATS)

# ======================================== CNA breakpoints (arm / chromosome-level segments removed) ==================
S = pd.read_csv(f"{R0}/{SEGMENTS[a.cohort]}", sep="\t", header=None,
                names=["chr", "start", "end", "n_probes", "seg_mean", "sample"])
S["chr"] = S["chr"].astype(str).str.replace("chr", "", regex=False)
S = S.sort_values(["sample", "chr", "start"]).reset_index(drop=True)
n_patients = S["sample"].nunique()
grp = S.groupby(["sample", "chr"])
S["first_of_chr"] = grp.cumcount() == 0
S["last_of_chr"] = grp.cumcount(ascending=False) == 0
# NOTE (13/12/2026): censored ends (--censor_gap) and unprobed regions (--probed_arms), from ALL segments of a patient
if a.censor_union and not a.probed_arms:   # NOTE (13/12/2026)
    sys.exit("ERROR: --censor_union needs --probed_arms (it uses the union of unprobed stretches)")
if a.probed_arms and a.censor_gap <= 0:
    sys.exit("ERROR: --probed_arms needs --censor_gap > 0 (unprobed regions are the gaps > --censor_gap)")
# furthest end of the patient's previous segments (running max: robust to overlapping or nested segments)
prev_end_all = S.groupby(["sample", "chr"])["end"].cummax().groupby([S["sample"], S["chr"]]).shift()
next_start_all = S.groupby(["sample", "chr"])["start"].shift(-1)
S["gap_before"] = S["start"] - prev_end_all          # NaN for the first segment of the chromosome
S["gap_after"] = next_start_all - S["end"]           # NaN for the last segment of the chromosome
S["censor_start"] = (S["gap_before"] > a.censor_gap) if a.censor_gap > 0 else False
S["censor_end"] = (S["gap_after"] > a.censor_gap) if a.censor_gap > 0 else False
UNPROBED = {}                                        # chr -> (starts, ends, cumulative bp before each interval)
if a.probed_arms:
    # gaps between consecutive segments, plus the stretch before the first / after the last segment of the patient
    # (chromosome start = 0, end = last dataset bin; e.g. acrocentric p arms have no probes at all)
    chrom_end_bp = D.groupby("chr")["idx"].max() * a.bin_size
    inner = S["gap_before"] > a.censor_gap
    lead = S["first_of_chr"] & (S["start"] > a.censor_gap)
    tail_gap = S["chr"].map(chrom_end_bp) - S["end"]
    trail = S["last_of_chr"] & (tail_gap > a.censor_gap)
    gaps = pd.concat([pd.DataFrame({"chr": S.loc[inner, "chr"], "gs": prev_end_all[inner], "ge": S.loc[inner, "start"]}),
                      pd.DataFrame({"chr": S.loc[lead, "chr"], "gs": 0.0, "ge": S.loc[lead, "start"]}),
                      pd.DataFrame({"chr": S.loc[trail, "chr"], "gs": S.loc[trail, "end"],
                                    "ge": S.loc[trail, "chr"].map(chrom_end_bp)})], ignore_index=True)
    gaps = gaps[gaps["chr"].isin(chrom_end_bp.index)]
    log(f"--probed_arms: probe-free stretches > {a.censor_gap:g} bp: {int(inner.sum())} between segments, "
        f"{int(lead.sum())} before the first, {int(trail.sum())} after the last segment of a patient x chromosome")
    for c, g in gaps.groupby("chr"):
        iv = g[["gs", "ge"]].to_numpy(float)
        iv = iv[np.argsort(iv[:, 0])]
        merged = [list(iv[0])]
        for s0, e0 in iv[1:]:                          # union of overlapping gaps (different patients)
            if s0 <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e0)
            else:
                merged.append([s0, e0])
        m = np.array(merged)
        UNPROBED[c] = (m[:, 0], m[:, 1], np.concatenate([[0.0], np.cumsum(m[:, 1] - m[:, 0])]))


def unprobed_upto(chr_arr, x):
    """Unprobed bp in [0, x) on each row's chromosome (0 without --probed_arms or without gaps)."""
    res = np.zeros(len(x))
    for c in np.unique(chr_arr):
        if c not in UNPROBED:
            continue
        k = chr_arr == c
        s, e, cum = UNPROBED[c]
        xk = x[k]
        n_full = np.searchsorted(e, xk, "right")      # intervals ending at or before x
        part = np.where(n_full < len(s), np.clip(xk - s[np.minimum(n_full, len(s) - 1)], 0, None), 0)
        res[k] = cum[n_full] + part
    return res


def probed_len(chr_arr, lo, hi):
    """Probed bp of [lo, hi) (0 if hi <= lo): length minus unprobed bp (= length without --probed_arms)."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    hi = np.maximum(hi, lo)
    return (hi - lo) - (unprobed_upto(chr_arr, hi) - unprobed_upto(chr_arr, lo))


def scale_of(chr_arr, st, en, cs, ce, cend):
    """focal / arm / chromosome by the --whole_frac rule, on probed bp (plain bp without --probed_arms)."""
    zero = np.zeros(len(st))
    cov_chr = (probed_len(chr_arr, np.maximum(st, 0), np.minimum(en, cend))
               / np.clip(probed_len(chr_arr, zero, cend), 1, None))
    cov_p = probed_len(chr_arr, st, np.minimum(en, cs)) / np.clip(probed_len(chr_arr, zero, cs), 1, None)
    cov_q = (probed_len(chr_arr, np.maximum(st, ce), np.minimum(en, cend))
             / np.clip(probed_len(chr_arr, ce, cend), 1, None))
    return np.where(cov_chr >= a.whole_frac, "chromosome",
                    np.where((cov_p >= a.whole_frac) | (cov_q >= a.whole_frac), "arm", "focal"))


altered = (S["n_probes"] > a.min_probes) & (S["seg_mean"].abs() > a.min_abs_seg_mean)
# NOTE (11/12/2026): length weights need end > start. Checked on ALTERED segments only: BRCA_female.bed has 12
# zero-length segments (start == end, 1-2 probes) that never pass the probe filter and are harmless.
n_bad = int((altered & (S["end"] <= S["start"])).sum())
if n_bad:
    sys.exit(f"ERROR: {n_bad} altered segments with end <= start in {SEGMENTS[a.cohort]}")
log(f"segments with end <= start: {int((S['end'] <= S['start']).sum())}, none altered (ignored by the filters)")
# scale of each segment, in bp
CEN = pd.read_csv(f"{R0}/resources/reference_data/centromeres/hg38.bed", sep="\t", header=None,
                  names=["chr", "start", "end"], usecols=[0, 1, 2])
CEN["chr"] = CEN["chr"].astype(str).str.replace("chr", "", regex=False)
CEN = CEN.groupby("chr").agg(cs=("start", "min"), ce=("end", "max"))
chrom_end = D.groupby("chr")["idx"].max() * a.bin_size
seg_chr = S["chr"].to_numpy()
missing_cen = sorted((set(seg_chr[altered.to_numpy()]) & set(chrom_end.index)) - set(CEN.index))
if missing_cen:
    sys.exit(f"ERROR: chromosomes without a centromere in hg38.bed: {missing_cen}")
cs = S["chr"].map(CEN["cs"]).to_numpy(float)
ce = S["chr"].map(CEN["ce"]).to_numpy(float)
cend = S["chr"].map(chrom_end).to_numpy(float)
st, en = S["start"].to_numpy(float), S["end"].to_numpy(float)
cover_chr = (np.minimum(en, cend) - np.maximum(st, 0)) / cend
cover_p = np.clip(np.minimum(en, cs) - st, 0, None) / cs
cover_q = np.clip(np.minimum(en, cend) - np.maximum(st, ce), 0, None) / np.clip(cend - ce, 1, None)
scale = np.where(cover_chr >= a.whole_frac, "chromosome",
                 np.where((cover_p >= a.whole_frac) | (cover_q >= a.whole_frac), "arm", "focal"))
if a.probed_arms:   # NOTE (13/12/2026): same rule on probed bp; log what changes and the unprobed bp per arm
    scale_bp = scale
    scale = scale_of(seg_chr, st, en, cs, ce, cend)
    log(f"--probed_arms: altered segments by scale, plain bp {pd.Series(scale_bp[altered.to_numpy()]).value_counts().to_dict()}"
        f" -> probed bp {pd.Series(scale[altered.to_numpy()]).value_counts().to_dict()}")
    for c in [c for c in chrom_end.index if c in CEN.index]:
        one = np.array([c])
        p_un = unprobed_upto(one, np.array([CEN.loc[c, "cs"]]))[0]
        q_un = (unprobed_upto(one, np.array([float(chrom_end[c])])) - unprobed_upto(one, np.array([CEN.loc[c, "ce"]])))[0]
        log(f"  chr{c}: unprobed p {p_un / 1e6:.1f} of {CEN.loc[c, 'cs'] / 1e6:.1f} Mb, q {q_un / 1e6:.1f} of "
            f"{(chrom_end[c] - CEN.loc[c, 'ce']) / 1e6:.1f} Mb; stretches "
            + ", ".join(f"{s0 / 1e6:.1f}-{e0 / 1e6:.1f}" for s0, e0 in zip(*UNPROBED.get(c, ([], [], []))[:2])))
scale = np.where(np.isnan(cend), "outside_dataset", scale)
S["scale"] = scale
log(f"segments: {len(S)} in {n_patients} patients; altered {int(altered.sum())}; altered by scale "
    f"{S.loc[altered, 'scale'].value_counts().to_dict()} -> breakpoints of focal segments only")
use = altered & (S["scale"] == "focal")
# NOTE (11/12/2026, Gab: "merge nearby segments into events, then refit"): --merge_gap G > 0: per patient x
# chromosome x type (gain / loss), ALTERED segments whose gap to the previous same-type segment is <= G bp are one
# event (whatever lies in between); events are classified focal / arm / chromosome (same --whole_frac rule) AFTER
# merging; breakpoints = the two outer ends of each focal event (chromosome ends excluded as before). The driver filter
# and the length weight act on events. Default 0 = segments as before. Step-2 placed events stay segments.
if a.merge_gap > 0:
    A = S[altered & S["chr"].isin(chrom_end.index)].copy()
    A["type"] = np.where(A["seg_mean"] > 0, 1, -1)
    A = A.sort_values(["sample", "chr", "type", "start"])
    # furthest end so far (running max): robust to overlapping or nested segments
    A["end_so_far"] = A.groupby(["sample", "chr", "type"])["end"].cummax()
    prev_end = A.groupby(["sample", "chr", "type"])["end_so_far"].shift()
    A["event"] = (prev_end.isna() | ((A["start"] - prev_end) > a.merge_gap)).cumsum()
    BS = A.groupby("event").agg(sample=("sample", "first"), chr=("chr", "first"), seg_mean=("type", "first"),
                                start=("start", "min"), end=("end", "max"), n_segments=("start", "size"),
                                first_of_chr=("first_of_chr", "any"), last_of_chr=("last_of_chr", "any"),
                                censor_start=("censor_start", "first")).reset_index(drop=True)
    # NOTE (13/12/2026): the event START is the start of its first segment (A sorted by start) -> censor_start 'first';
    # its END is the end of the segment with the largest end -> censor_end of that segment
    end_row = A.loc[A.groupby("event")["end"].idxmax(), ["event", "censor_end"]].set_index("event")["censor_end"]
    BS["censor_end"] = end_row.sort_index().to_numpy()
    cs_e = BS["chr"].map(CEN["cs"]).to_numpy(float)
    ce_e = BS["chr"].map(CEN["ce"]).to_numpy(float)
    cend_e = BS["chr"].map(chrom_end).to_numpy(float)
    st_e, en_e = BS["start"].to_numpy(float), BS["end"].to_numpy(float)
    cov_chr_e = (np.minimum(en_e, cend_e) - np.maximum(st_e, 0)) / cend_e
    cov_p_e = np.clip(np.minimum(en_e, cs_e) - st_e, 0, None) / cs_e
    cov_q_e = np.clip(np.minimum(en_e, cend_e) - np.maximum(st_e, ce_e), 0, None) / np.clip(cend_e - ce_e, 1, None)
    BS["scale"] = np.where(cov_chr_e >= a.whole_frac, "chromosome",
                           np.where((cov_p_e >= a.whole_frac) | (cov_q_e >= a.whole_frac), "arm", "focal"))
    if a.probed_arms:   # NOTE (13/12/2026): events classified on probed bp too
        BS["scale"] = scale_of(BS["chr"].to_numpy(), st_e, en_e, cs_e, ce_e, cend_e)
    use_src = BS["scale"] == "focal"
    unit = "events"
    log(f"--merge_gap {a.merge_gap:g}: {len(A)} altered segments -> {len(BS)} events ({int((BS['n_segments'] > 1).sum())} "
        f"with > 1 segment, max {BS['n_segments'].max()}); events by scale "
        f"{BS.groupby([np.where(BS['seg_mean'] > 0, 'gain', 'loss'), 'scale']).size().to_dict()}")
else:
    BS, use_src, unit = S, use, "segments"
use_bp = use_src.copy()
# NOTE (13/12/2026): --censor_union: ends facing an unprobed stretch of the union are censored too (see header)
if a.censor_union:
    dist_u = a.bin_size if a.censor_union_dist is None else a.censor_union_dist
    st_u, en_u, ch_u = BS["start"].to_numpy(float), BS["end"].to_numpy(float), BS["chr"].to_numpy()
    cs_union, ce_union = np.zeros(len(BS), bool), np.zeros(len(BS), bool)
    for c in np.unique(ch_u):
        if c not in UNPROBED:
            continue
        k_rows = ch_u == c
        s_un, e_un = UNPROBED[c][0], UNPROBED[c][1]          # merged, sorted, non-overlapping stretches
        # start: the last stretch starting at or before it must end at or after start - dist
        k = np.searchsorted(s_un, st_u[k_rows], "right") - 1
        cs_union[k_rows] = (k >= 0) & (e_un[np.maximum(k, 0)] >= st_u[k_rows] - dist_u)
        # end: the last stretch starting at or before end + dist must end at or after the end
        k = np.searchsorted(s_un, en_u[k_rows] + dist_u, "right") - 1
        ce_union[k_rows] = (k >= 0) & (e_un[np.maximum(k, 0)] >= en_u[k_rows])
    # NOTE (13/12/2026): the counts are logged in the breakpoint loop below, on the ends that would otherwise become
    # breakpoints (after the driver filter, chromosome ends excluded); the first version logged here and overcounted
    for col, new in (("censor_start", cs_union), ("censor_end", ce_union)):
        before = BS[col].astype(bool).to_numpy()
        BS[f"{col}_union_only"] = new & ~before
        BS[col] = before | new
if a.drop_driver_segments:
    # NOTE (11/12/2026): whole focal segments touching an IntOGen driver are removed from the breakpoint counts
    I0 = pd.read_csv(f"{R0}/resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t",
                     usecols=["SYMBOL", "CANCER_TYPE"])
    drv0 = set(I0.loc[I0["CANCER_TYPE"] == a.cohort, "SYMBOL"])
    G0 = pd.read_csv(f"{R0}/resources/reference_data/gencode/PC/v45_gene.sorted.bed", sep="\t", header=None,
                     usecols=[0, 1, 2, 4], names=["chr", "start", "end", "gene"])
    G0["chr"] = G0["chr"].astype(str).str.replace("chr", "", regex=False)
    G0 = G0[G0["gene"].isin(drv0)]
    if G0.empty:
        sys.exit(f"ERROR: --drop_driver_segments: no IntOGen {a.cohort} driver with GENCODE PC coordinates")
    touch = np.zeros(len(BS), bool)
    for c, rows_c in BS[use_src].groupby("chr").groups.items():
        g = G0[G0["chr"] == c]
        if g.empty:
            continue
        gs, ge = np.sort(g["start"].to_numpy()), np.sort(g["end"].to_numpy())
        # genes overlapping [start, end) = #(gene start < end) - #(gene end <= start)
        n_ov = (np.searchsorted(gs, BS.loc[rows_c, "end"].to_numpy(), "left")
                - np.searchsorted(ge, BS.loc[rows_c, "start"].to_numpy(), "right"))
        touch[BS.index.get_indexer(rows_c)] = n_ov > 0
    use_bp = use_src & ~touch
    for t_name, t_mask in (("gain", BS["seg_mean"] > 0), ("loss", BS["seg_mean"] < 0)):
        log(f"  --drop_driver_segments: {t_name} focal {unit} {int((use_src & t_mask).sum())}, touching one of "
            f"{G0['gene'].nunique()} IntOGen {a.cohort} drivers {int((use_src & t_mask & touch).sum())} -> removed; "
            f"kept {int((use_bp & t_mask).sum())}")
bp_rows = []
for side, skip_col, censor_col in (("start", "first_of_chr", "censor_start"), ("end", "last_of_chr", "censor_end")):
    # NOTE (13/12/2026): ends next to a probe-free gap (--censor_gap) are skipped like chromosome ends
    censored = use_bp & ~BS[skip_col] & BS[censor_col].astype(bool)
    if a.censor_gap > 0:
        for t_name, t_mask in (("gain", BS["seg_mean"] > 0), ("loss", BS["seg_mean"] < 0)):
            union_only = (f", of which by --censor_union only {int((censored & t_mask & BS[f'{censor_col}_union_only']).sum())}"
                          if a.censor_union else "")
            log(f"  --censor_gap {a.censor_gap:g}: {t_name} {side}s of focal {unit} (not chromosome ends) "
                f"{int((use_bp & ~BS[skip_col] & t_mask).sum())}, censored {int((censored & t_mask).sum())}"
                f"{union_only} -> skipped")
    m = use_bp & ~BS[skip_col] & ~censored
    seg_len_mb = (BS.loc[m, "end"] - BS.loc[m, "start"]) / 1e6
    w_bp = np.minimum(1.0, 1.0 / seg_len_mb) if a.length_weight == "inverse" else np.ones(int(m.sum()))
    bp_rows.append(pd.DataFrame({"sample": BS.loc[m, "sample"], "chr": BS.loc[m, "chr"], "pos": BS.loc[m, side],
                                 "layer": np.where(BS.loc[m, "seg_mean"] > 0, "cna_gain", "cna_loss"), "w": w_bp}))
BP = pd.concat(bp_rows, ignore_index=True)
BP["binID"] = BP["chr"] + "_" + (BP["pos"] // a.bin_size + 1).astype(int).astype(str)
n_before = len(BP)
# NOTE (11/12/2026): one per patient x layer x bin keeps the largest weight; counts = sums of weights (weight 1 if none)
BP = BP.sort_values("w", ascending=False).drop_duplicates(["sample", "layer", "binID"])
log(f"breakpoints of focal segments: {n_before}; {len(BP)} after one per patient x layer x bin; length weight "
    f"'{a.length_weight}': total weight {BP['w'].sum():.1f} ({BP.groupby('layer')['w'].sum().round(1).to_dict()})")
cna_counts = BP.groupby(["binID", "layer"])["w"].sum().unstack(fill_value=0).reindex(columns=["cna_gain", "cna_loss"],
                                                                                       fill_value=0)
# probe density: each segment's probes spread uniformly along it, summed per bin, averaged over patients (all segments)
seg_first = (S["start"] // a.bin_size).astype(int).to_numpy()
seg_last = ((S["end"] - 1) // a.bin_size).astype(int).to_numpy()
rep = np.repeat(np.arange(len(S)), seg_last - seg_first + 1)
k = np.concatenate([np.arange(f, l + 1) for f, l in zip(seg_first, seg_last)])
ov = np.clip(np.minimum(S["end"].to_numpy()[rep], (k + 1) * a.bin_size)
             - np.maximum(S["start"].to_numpy()[rep], k * a.bin_size), 0, None)
probes = S["n_probes"].to_numpy()[rep] * ov / (S["end"] - S["start"]).clip(lower=1).to_numpy()[rep]
probe_density = pd.Series(probes).groupby(S["chr"].to_numpy()[rep] + "_" + (k + 1).astype(str)).sum() / n_patients
D["cna_gain"] = D["binID"].map(cna_counts["cna_gain"]).fillna(0)
D["cna_loss"] = D["binID"].map(cna_counts["cna_loss"]).fillna(0)
D["probe_density"] = D["binID"].map(probe_density).fillna(0)

# ======================================== driver windows ============================================================
I = pd.read_csv(f"{R0}/resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t",
                usecols=["SYMBOL", "CANCER_TYPE"])
drivers = set(I.loc[I["CANCER_TYPE"] == a.cohort, "SYMBOL"])
if not drivers:
    sys.exit(f"ERROR: no IntOGen driver with CANCER_TYPE == {a.cohort}")
GB = pd.read_csv(f"{R0}/resources/reference_data/gencode/PC/v45_gene.sorted.bed", sep="\t", header=None,
                 usecols=[0, 1, 2, 4], names=["chr", "start", "end", "gene"])
GB = GB[GB["gene"].isin(drivers)].copy()
GB["chr"] = GB["chr"].astype(str).str.replace("chr", "", regex=False)
no_coord = sorted(drivers - set(GB["gene"]))
log(f"IntOGen drivers of {a.cohort}: {len(drivers)}; with GENCODE PC coordinates {GB['gene'].nunique()}; "
    f"without (not excluded): {no_coord}")
bin_start = (D["idx"].to_numpy() - 1) * a.bin_size
bin_end = D["idx"].to_numpy() * a.bin_size
near = np.zeros(len(D), bool)
for _, g in GB.iterrows():
    near |= ((D["chr"].to_numpy() == g["chr"]) & (bin_end > g["start"] - a.driver_window)
             & (bin_start < g["end"] + a.driver_window))
D["driver_window"] = near
log(f"bins within {a.driver_window} bp of a driver: {int(near.sum())} of {len(D)} -> removed from every layer")

# ======================================== rows per layer =============================================================
syn_ok = (D["cds_bp"] >= a.min_exonic_bp) & (D["wsites_syn"] > 0) & D["mut_n_syn"].notna() & ~D["driver_window"]
cna_ok = (D["probe_density"] > 0) & ~D["driver_window"]
syn_y, syn_E = D["mut_n_syn"].to_numpy(float), D["wsites_syn"].to_numpy(float)
if a.syn_counts is not None:
    SC = D[["binID"]].merge(pd.read_csv(f"{R0}/{a.syn_counts}", sep="\t", dtype={"binID": str}), on="binID", how="left")
    missing_cols = {"syn_neutral", "n_cases", "n_neutral"} - set(SC.columns)
    if missing_cols:
        sys.exit(f"ERROR: {a.syn_counts} lacks columns {sorted(missing_cols)} (make_copy_neutral_syn_counts.py output)")
    n_before = int(syn_ok.sum())
    syn_ok = syn_ok & SC["n_neutral"].notna().to_numpy() & (SC["n_neutral"] >= a.min_neutral_patients).to_numpy()
    syn_y = SC["syn_neutral"].to_numpy(float)
    syn_E = syn_E * (SC["n_neutral"] / SC["n_cases"]).to_numpy()   # only copy-neutral patients can contribute
    log(f"--syn_counts {a.syn_counts}: syn = copy-neutral synonymous; rows {n_before} -> {int(syn_ok.sum())} "
        f"(n_neutral >= {a.min_neutral_patients}); events all {D.loc[syn_ok, 'mut_n_syn'].sum():.0f} -> neutral "
        f"{syn_y[syn_ok.to_numpy()].sum():.0f}")
ROWS = {"syn": (np.where(syn_ok)[0], syn_y[syn_ok.to_numpy()], syn_E[syn_ok.to_numpy()])}
for l in ("cna_gain", "cna_loss"):
    ROWS[l] = (np.where(cna_ok)[0], D.loc[cna_ok, l].to_numpy(float), n_patients * D.loc[cna_ok, "probe_density"].to_numpy())
for l in LAYERS:
    log(f"  {l}: {len(ROWS[l][0])} bins, {ROWS[l][1].sum():.0f} events")
D[["binID", "mut_n_syn", "wsites_syn", "cna_gain", "cna_loss", "probe_density", "driver_window"]].to_csv(
    f"{out}/layer_counts.tsv", sep="\t", index=False)
X_all = D[MODEL_FEATS].to_numpy(float)
na_share = np.isnan(X_all).mean(0)
log(f"features with NA (set to the training mean after z-scoring): "
    + ", ".join(f"{f} {v:.1%}" for f, v in zip(MODEL_FEATS, na_share) if v > 0))
CHR = D["chr"].to_numpy()
CHROMS = list(dict.fromkeys(CHR))


# ======================================== ridge Poisson GLM ==========================================================
def fit_poisson(Z, y, offset, ridge, max_iter=100, tol=1e-8):
    """Maximise sum (y eta - exp(eta)) - 0.5 ridge ||b[1:]||^2, eta = offset + Z b, Z[:, 0] = intercept (free)."""
    pen = np.full(Z.shape[1], ridge); pen[0] = 0
    b = np.zeros(Z.shape[1]); b[0] = np.log(max(y.sum(), 1e-12) / np.exp(offset).sum())
    eta = offset + Z @ b
    obj = np.sum(y * eta - np.exp(eta)) - 0.5 * np.sum(pen * b ** 2)
    for _ in range(max_iter):
        mu = np.exp(eta)
        step = np.linalg.solve((Z * mu[:, None]).T @ Z + np.diag(pen), Z.T @ (y - mu) - pen * b)
        t = 1.0
        while True:
            b_new = b + t * step
            eta_new = offset + Z @ b_new
            obj_new = np.sum(y * eta_new - np.exp(eta_new)) - 0.5 * np.sum(pen * b_new ** 2)
            if obj_new >= obj - 1e-10 or t < 1e-6:
                break
            t /= 2
        done = abs(obj_new - obj) < tol * (abs(obj) + 1)
        b, eta, obj = b_new, eta_new, obj_new
        if done:
            break
    return b


def deviance(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def heldout_dev(X, layer, ridge):
    """Held-out deviance (summed over left-out chromosomes) of the GLM on columns X (n_bins x p; p = 0: intercept only)."""
    bins, y, E = ROWS[layer]
    off = np.log(E)
    c = CHR[bins]
    total = 0.0
    for ch in CHROMS:
        te = c == ch
        if not te.any():
            continue
        tr = ~te
        Xtr, Xte = X[bins[tr]], X[bins[te]]
        if X.shape[1]:
            # NOTE (11/12/2026): features keep NA below 50% (Hi-C, Repli-seq...): z-score with nan-aware moments, then
            # NA -> 0 (= training mean), as zscore() of pilot_pooled_background.py. First run gave NaN deviances.
            m, s = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0); s[s == 0] = 1
            Xtr, Xte = np.nan_to_num((Xtr - m) / s), np.nan_to_num((Xte - m) / s)
        Ztr = np.hstack([np.ones((tr.sum(), 1)), Xtr]); Zte = np.hstack([np.ones((te.sum(), 1)), Xte])
        b = fit_poisson(Ztr, y[tr], off[tr], ridge)
        total += deviance(y[te], np.exp(off[te] + Zte @ b))
    if not np.isfinite(total):
        sys.exit(f"ERROR: non-finite held-out deviance in layer {layer} ({X.shape[1]} columns): check NA / exposures")
    return total


# ======================================== step 1: predictor sets on CNA breakpoints (NOTE 11/12/2026) ================
def heldout_rowdev(X, layer, ridge):
    """As heldout_dev, but returns the held-out deviance of every row of the layer (to score subsets of bins)."""
    bins, y, E = ROWS[layer]
    off = np.log(E)
    c = CHR[bins]
    dev_rows = np.full(len(bins), np.nan)
    for ch in CHROMS:
        te = c == ch
        if not te.any():
            continue
        tr = ~te
        Xtr, Xte = X[bins[tr]], X[bins[te]]
        if X.shape[1]:
            m, s = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0); s[s == 0] = 1
            Xtr, Xte = np.nan_to_num((Xtr - m) / s), np.nan_to_num((Xte - m) / s)
        b = fit_poisson(np.hstack([np.ones((tr.sum(), 1)), Xtr]), y[tr], off[tr], ridge)
        mu = np.clip(np.exp(off[te] + np.hstack([np.ones((te.sum(), 1)), Xte]) @ b), 1e-12, None)
        yt = y[te]
        dev_rows[te] = 2 * (np.where(yt > 0, yt * np.log(np.where(yt > 0, yt, 1) / mu), 0.0) - (yt - mu))
    if not np.all(np.isfinite(dev_rows)):
        sys.exit(f"ERROR: non-finite held-out deviance in layer {layer} ({X.shape[1]} columns)")
    return dev_rows


def step1_job(job):
    name, feats, layer = job
    X = D[feats].to_numpy(float)
    best = None
    for r in a.ridges:
        dr = heldout_rowdev(X, layer, r)
        if best is None or dr.sum() < best[1].sum():
            best = (r, dr)
    return name, layer, len(feats), best[0], best[1]


if a.step1_from is not None:
    if not a.one_per_group:
        sys.exit("ERROR: --step1_from needs --one_per_group (sets are made of group representatives)")
    TH = pd.read_csv(f"{R0}/{a.step1_from}", sep="\t").fillna("")
    rep_now = {g: MODEL_FEATS[cols_of[g][0]] for g in GROUPS}
    if sorted(TH["representative"]) != sorted(rep_now.values()):
        sys.exit(f"ERROR: representatives in {a.step1_from} differ from this run's: use the same --redundancy_rho and "
                 f"--rep_seed as the run that wrote it")
    core = TH[TH["core"].astype(str) == "True"]
    is_s_group = core["mut_O_members"].eq("") & core["mut_unlabelled_members"].eq("")
    SETS = {"core_O": core.loc[~is_s_group, "representative"].tolist(),
            "core_S": core.loc[is_s_group, "representative"].tolist(),
            "core_all": core["representative"].tolist(),
            "all": list(MODEL_FEATS)}
    ref = "core_O" if a.step1_core == "O" else "core_all"
    k_core = len(SETS[ref])
    rng_sets = np.random.default_rng(a.seed)
    for i in range(a.n_random):
        SETS[f"random_{i + 1}"] = [MODEL_FEATS[j] for j in rng_sets.choice(len(MODEL_FEATS), k_core, replace=False)]
    log(f"STEP 1: core_O {SETS['core_O']}; core_S {SETS['core_S']}; core_all {SETS['core_all']}; all "
        f"{len(SETS['all'])}; {a.n_random} random sets of {k_core} (size of {ref})")
    gpc = D["num.overlapping.genes_protein_coding"].fillna(0).to_numpy()
    dgc = D["dist.to.closest.gene_protein_coding"].to_numpy()        # already log10(1 + bp), NA -> 2 Mb
    desert_bin = (gpc == 0) & (dgc >= np.log10(1 + a.desert_dist))
    CNA = ["cna_gain", "cna_loss"]
    DESERT = {l: desert_bin[ROWS[l][0]] for l in CNA}
    for l in CNA:
        log(f"  {l}: desert bins (no PC gene, closest >= {a.desert_dist:g} bp) {int(DESERT[l].sum())} of {len(DESERT[l])}, "
            f"breakpoints there {ROWS[l][1][DESERT[l]].sum():.0f} of {ROWS[l][1].sum():.0f}")
    D0 = {l: heldout_rowdev(D[[]].to_numpy(float), l, 1.0) for l in CNA}     # intercept + exposure only
    jobs1 = [(name, feats, l) for name, feats in SETS.items() for l in CNA]
    out1 = []
    with Pool(a.workers) as pool:
        for name, l, nf, r, dr in pool.imap_unordered(step1_job, jobs1):
            out1.append({"set": name, "layer": l, "n_predictors": nf, "ridge": r,
                         "dev_expl_all": 1 - dr.sum() / D0[l].sum(),
                         "dev_expl_desert": 1 - dr[DESERT[l]].sum() / D0[l][DESERT[l]].sum(),
                         "predictors": ",".join(SETS[name])})
    S1 = pd.DataFrame(out1)
    S1["kind"] = np.where(S1["set"].str.startswith("random_"), "random", S1["set"])
    tag = "" if a.step1_core == "O" else "_core_all"     # NOTE (11/12/2026): separate files per reference set
    S1.sort_values(["layer", "kind", "set"]).to_csv(f"{out}/step1{tag}_sets.tsv", sep="\t", index=False)
    summ = []
    for l in CNA:
        rnd = S1[(S1["layer"] == l) & (S1["kind"] == "random")]
        for name in ("core_O", "core_S", "core_all", "all"):
            row = S1[(S1["layer"] == l) & (S1["set"] == name)].iloc[0]
            r = {"layer": l, "set": name, "n_predictors": row["n_predictors"]}
            for sc in ("all", "desert"):
                v = row[f"dev_expl_{sc}"]
                r |= {f"dev_expl_{sc}": v, f"random_median_{sc}": rnd[f"dev_expl_{sc}"].median(),
                      f"random_q95_{sc}": rnd[f"dev_expl_{sc}"].quantile(0.95),
                      f"share_random_beaten_{sc}": (rnd[f"dev_expl_{sc}"] < v).mean()}
            summ.append(r)
    SM = pd.DataFrame(summ)
    SM.to_csv(f"{out}/step1{tag}_summary.tsv", sep="\t", index=False)
    log("STEP 1 summary:\n" + SM.to_string(index=False))
    log(f"written {out}/step1{tag}_sets.tsv, step1{tag}_summary.tsv")
    sys.exit(0)

# ======================================== step 2: generative CNA null (NOTE 11/12/2026) ==============================
def loco_logb(feats, layer):
    """log(exp(alpha + x.beta)) per dataset bin, each chromosome predicted by the model fitted without it."""
    X = D[feats].to_numpy(float)
    bins, y, E = ROWS[layer]
    if X.shape[1]:
        devs = {r: heldout_dev(X, layer, r) for r in a.ridges}
        ridge = min(devs, key=devs.get)
        log(f"    {layer}, {len(feats)} predictors: held-out deviance explained "
            f"{1 - devs[ridge] / heldout_dev(X[:, :0], layer, 1.0):.4f} (ridge {ridge:g})")
    else:
        ridge = 1.0
    off = np.log(E)
    out_eta = np.full(len(D), np.nan)
    c_rows = CHR[bins]
    for ch in CHROMS:
        tr = c_rows != ch
        Xtr = X[bins[tr]]
        Xall_c = X[CHR == ch]
        if X.shape[1]:
            m, sd = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0); sd[sd == 0] = 1
            Ztr, Zc = np.nan_to_num((Xtr - m) / sd), np.nan_to_num((Xall_c - m) / sd)
        else:
            Ztr, Zc = np.zeros((tr.sum(), 0)), np.zeros(((CHR == ch).sum(), 0))
        b = fit_poisson(np.hstack([np.ones((tr.sum(), 1)), Ztr]), y[tr], off[tr], ridge)
        out_eta[CHR == ch] = b[0] + Zc @ b[1:]
    return out_eta, ridge


def step2_job(job):
    name, feats, layer = job
    eta, ridge = loco_logb(feats, layer)
    return name, layer, ridge, eta


# NOTE (14/12/2026): --patient_null worker; uses globals set in the step-2 block before the Pool is created (fork)
def patient_null_job(job):
    """job = (list of patient indices in PN_PAT, seed). Returns per-replicate covering counts of these patients
    (dict (layer, 'focal' / 'all') -> int32 array R x NG) and the number of events that found no free position."""
    pat_ids, seed = job
    rng = np.random.default_rng(seed)
    R = a.patient_null
    cov = {(l, k): np.zeros((R, NG), np.int32) for l in ("cna_gain", "cna_loss") for k in ("focal", "all")}
    n_fail = {"chromosome": 0, "arm": 0, "focal": 0}
    all_starts = np.arange(NG)
    for i in pat_ids:
        kinds, layers, Ls, terms, obs_g0 = PN_PAT[i]
        for r in range(R):
            occ = np.zeros(NG, np.int32)
            cum = np.zeros(NG + 1, np.int64)
            for kind, l, L, term, og0 in zip(kinds, layers, Ls, terms, obs_g0):
                fixed = a.fix_large_events and kind in ("chromosome", "arm", "focal_long")
                if fixed:   # NOTE (14/12/2026): observed position kept; may overlap another fixed event (as observed)
                    g0, g1 = int(og0), int(og0) + L - 1
                elif kind in ("chromosome", "arm"):
                    S0, E0, W0 = (PN_CHR_S, PN_CHR_E, PN_CHR_W) if kind == "chromosome" else (PN_ARM_S, PN_ARM_E, PN_ARM_W)
                    w = W0 * ((cum[E0 + 1] - cum[S0]) == 0)
                    if w.sum() <= 0:
                        n_fail[kind] += 1; continue
                    j = int(np.searchsorted(np.cumsum(w), rng.random() * w.sum(), side="right"))
                    g0, g1 = int(S0[j]), int(E0[j])
                else:
                    b = PN_B[l]
                    if term:
                        ep = np.minimum(PA + L - 1, NG - 1); sq = np.maximum(QA - L + 1, 0)
                        okp = (PA + L - 1 <= CEG) & ((cum[ep + 1] - cum[PA]) == 0)
                        okq = (QA - L + 1 >= CSG) & ((cum[QA + 1] - cum[sq]) == 0)
                        w = np.concatenate([np.where(okp, b[ep], 0.0), np.where(okq, b[sq], 0.0)])
                        if w.sum() <= 0:
                            n_fail["focal"] += 1; continue
                        j = int(np.searchsorted(np.cumsum(w), rng.random() * w.sum(), side="right"))
                        g0, g1 = (int(PA[j]), int(ep[j])) if j < len(PA) else (int(sq[j - len(PA)]), int(QA[j - len(PA)]))
                    else:
                        st = all_starts[:NG - L + 1]
                        ok = (st + L - 1 <= chrom_end_g[st]) & ((cum[st + L] - cum[st]) == 0)
                        w = np.where(ok, b[st] * b[np.minimum(st + L - 1, NG - 1)], 0.0)
                        if w.sum() <= 0:
                            n_fail["focal"] += 1; continue
                        g0 = int(np.searchsorted(np.cumsum(w), rng.random() * w.sum(), side="right")); g1 = g0 + L - 1
                if not fixed and occ[g0:g1 + 1].any():   # guard: the free-span test must make this impossible
                    raise RuntimeError(f"--patient_null: event placed on an occupied span ({kind}, {l}, bins {g0}-{g1})")
                occ[g0:g1 + 1] = 1
                cum[1:] = np.cumsum(occ)
                cov[(l, "all")][r, g0:g1 + 1] += 1
                if kind == "focal":
                    cov[(l, "focal")][r, g0:g1 + 1] += 1
    return cov, n_fail


if a.step2_null is not None:
    missing = [f for f in a.step2_null + a.step2_null_gain_extra + a.step2_null_loss_extra if f not in D.columns]
    if missing:
        sys.exit(f"ERROR: --step2_null(_gain_extra / _loss_extra) predictors not in the dataset: {missing}")
    # NOTE (14/12/2026): per-layer extra predictors of the 'null' model
    NULL_EXTRA = {"cna_gain": list(a.step2_null_gain_extra), "cna_loss": list(a.step2_null_loss_extra)}
    if not a.one_per_group:
        sys.exit("ERROR: --step2_null needs --one_per_group (the 'all' null uses the group representatives)")
    # global bin grid: every 100 kb position 1..last dataset bin of each chromosome, in genome order
    grid_chr, grid_idx = [], []
    for ch in CHROMS:
        last = int(D.loc[D["chr"] == ch, "idx"].max())
        grid_chr += [ch] * last; grid_idx += list(range(1, last + 1))
    grid_chr, grid_idx = np.array(grid_chr), np.array(grid_idx)
    gpos = {(c, i): k for k, (c, i) in enumerate(zip(grid_chr, grid_idx))}
    d_to_g = np.array([gpos[(c, i)] for c, i in zip(D["chr"], D["idx"])])
    chrom_end_g = np.zeros(len(grid_chr), np.int64)          # last grid index of the bin's chromosome
    for ch in CHROMS:
        k = np.where(grid_chr == ch)[0]; chrom_end_g[k] = k[-1]
    NG = len(grid_chr)
    # focal events in grid coordinates
    # NOTE (14/12/2026): merged focal events (BS[use_src], drivers kept) instead of raw segments (S[use]); identical
    # when --merge_gap 0 (BS = S, use_src = use)
    ev = BS[use_src].copy()
    if a.deep_max_seg_mean < 0:   # NOTE (15/12/2026): deep deletions = raw altered focal loss segments below the threshold
        deep_m = altered & (S["scale"] == "focal") & (S["seg_mean"] < a.deep_max_seg_mean)
        ev = S[deep_m].copy()
        log(f"  --deep_max_seg_mean {a.deep_max_seg_mean:g}: step 2 uses {len(ev)} deep deletion segments in "
            f"{ev['sample'].nunique()} patients (median length {(ev['end'] - ev['start']).median() / 1e6:.2f} Mb); "
            f"gains and shallow losses are not used")
    ev["layer"] = np.where(ev["seg_mean"] > 0, "cna_gain", "cna_loss")
    ev = ev[ev["chr"].isin(CHROMS)]
    ev["g0"] = [gpos.get((c, int(i)), -1) for c, i in zip(ev["chr"], ev["start"] // a.bin_size + 1)]
    ev["g1"] = [gpos.get((c, int(i)), -1) for c, i in zip(ev["chr"], (ev["end"] - 1) // a.bin_size + 1)]
    n_out = int(((ev["g0"] < 0) | (ev["g1"] < 0)).sum())
    ev = ev[(ev["g0"] >= 0) & (ev["g1"] >= 0)]
    ev["L"] = ev["g1"] - ev["g0"] + 1
    if (ev["L"] <= 0).any():   # NOTE (11/12/2026): fail loudly on segments with end <= start
        sys.exit(f"ERROR: {int((ev['L'] <= 0).sum())} focal segments with end <= start in {SEGMENTS[a.cohort]}")
    # NOTE (14/12/2026): --short_max_bp: long focal events leave the re-placed / counted set
    EV_LONG = ev.iloc[0:0].copy()
    if a.short_max_bp > 0:
        long_m = (ev["end"] - ev["start"]) > a.short_max_bp
        EV_LONG = ev[long_m].copy(); ev = ev[~long_m].copy()
        for l in ["cna_gain", "cna_loss"]:
            log(f"  --short_max_bp {a.short_max_bp:g}: {l} short events {int((ev['layer'] == l).sum())} "
                f"({int(ev.loc[ev['layer'] == l, 'L'].sum())} bins covered), long focal events set aside "
                f"{int((EV_LONG['layer'] == l).sum())} ({int(EV_LONG.loc[EV_LONG['layer'] == l, 'L'].sum())} bins covered)")
    log(f"STEP 2: focal events {len(ev)} ({ev['layer'].value_counts().to_dict()}); {n_out} with an end beyond the "
        f"dataset bins dropped; grid {NG} bins; null predictors {a.step2_null}")
    # observed events covering each grid bin
    OBS = {}
    for l in ["cna_gain", "cna_loss"]:
        e = ev[ev["layer"] == l]
        diff = np.zeros(NG + 1)
        np.add.at(diff, e["g0"].to_numpy(), 1); np.add.at(diff, e["g1"].to_numpy() + 1, -1)
        OBS[l] = np.cumsum(diff)[:NG]
    probe_g = np.zeros(NG); probe_g[d_to_g] = D["probe_density"].to_numpy()
    # NOTE (14/12/2026): --terminal_anchor: event kind and the probed chromosome ends (anchors) in grid coordinates
    ev["terminal"] = (ev["first_of_chr"].astype(bool) | ev["last_of_chr"].astype(bool)) if a.terminal_anchor else False
    if a.terminal_anchor:
        for l in ["cna_gain", "cna_loss"]:
            e = ev[ev["layer"] == l]
            log(f"  --terminal_anchor {l}: interstitial {int((~e['terminal']).sum())} events ({e.loc[~e['terminal'], 'L'].sum()} "
                f"bins covered), terminal {int(e['terminal'].sum())} ({e.loc[e['terminal'], 'L'].sum()} bins covered; "
                f"{int((e['first_of_chr'].astype(bool) & e['last_of_chr'].astype(bool)).sum())} touch both ends)")
        PA, QA, CSG, CEG = [], [], [], []      # first / last probed bin, first / last bin of each chromosome
        for ch in CHROMS:
            k = np.where(grid_chr == ch)[0]
            kp = k[probe_g[k] > 0]
            if len(kp) == 0:
                continue
            PA.append(kp[0]); QA.append(kp[-1]); CSG.append(k[0]); CEG.append(k[-1])
        PA, QA, CSG, CEG = map(np.array, (PA, QA, CSG, CEG))
    NULLS = {"exposure_only": [], "null": list(a.step2_null), "all": list(MODEL_FEATS)}
    with Pool(min(a.workers, 6)) as pool:
        ETA = pool.map(step2_job, [(nm, fs + (NULL_EXTRA[l] if nm == "null" else []), l)
                                   for nm, fs in NULLS.items() for l in ["cna_gain", "cna_loss"]])
    for l in ["cna_gain", "cna_loss"]:
        if NULL_EXTRA[l]:
            log(f"  'null' model for {l}: {a.step2_null} + layer-specific {NULL_EXTRA[l]}")
    EXP, BPROP = {}, {}
    for nm, l, ridge, eta in ETA:
        b = np.zeros(NG)
        ok = probe_g > 0
        eta_g = np.full(NG, np.nan); eta_g[d_to_g] = eta
        b[ok] = probe_g[ok] * np.exp(eta_g[ok] - np.nanmax(eta_g[ok]))   # common scale; cancels in Z_L
        b = np.nan_to_num(b)
        e = ev[ev["layer"] == l]
        expv = np.zeros(NG)
        for L, n_L in e.loc[~e["terminal"].astype(bool), "L"].value_counts().items():   # interstitial (all without the flag)
            L = int(L)
            starts = np.arange(NG - L + 1)
            valid = starts + L - 1 <= chrom_end_g[starts]
            w = np.zeros(NG)
            w[starts[valid]] = b[starts[valid]] * b[starts[valid] + L - 1]
            Z = w.sum()
            if Z <= 0:
                sys.exit(f"ERROR: no valid placement for events of {L} bins ({nm}, {l})")
            cs = np.concatenate([[0.0], np.cumsum(w)])
            x = np.arange(NG)
            cover = cs[x + 1] - cs[np.maximum(x - L + 1, 0)]
            expv += n_L * cover / Z
        # NOTE (14/12/2026): terminal events anchored at a probed chromosome end, weight = b(internal end)
        for L, n_L in e.loc[e["terminal"].astype(bool), "L"].value_counts().items():
            L = int(L)
            p_ok = PA + L - 1 <= CEG
            q_ok = QA - L + 1 >= CSG
            wp = np.where(p_ok, b[np.minimum(PA + L - 1, NG - 1)], 0.0)
            wq = np.where(q_ok, b[np.maximum(QA - L + 1, 0)], 0.0)
            Z = wp.sum() + wq.sum()
            if Z <= 0:
                sys.exit(f"ERROR: no valid terminal placement for events of {L} bins ({nm}, {l})")
            diff = np.zeros(NG + 1)
            for k in range(len(PA)):
                if wp[k] > 0:
                    diff[PA[k]] += wp[k]; diff[PA[k] + L] -= wp[k]
                if wq[k] > 0:
                    diff[QA[k] - L + 1] += wq[k]; diff[QA[k] + 1] -= wq[k]
            expv += n_L * np.cumsum(diff)[:NG] / Z
        if not np.isclose(expv.sum(), (e["L"]).sum()):
            sys.exit(f"ERROR: expected coverage {expv.sum():.1f} != total event length {e['L'].sum()} ({nm}, {l})")
        EXP[(nm, l)] = expv
        BPROP[(nm, l)] = b
        log(f"  {nm} {l}: ridge {ridge:g}; Spearman obs vs exp over bins with probes "
            f"{pd.Series(OBS[l][ok]).corr(pd.Series(expv[ok]), method='spearman'):.3f}")
    # NOTE (14/12/2026): --patient_null: sampled patient-aware null with arm / chromosome events (see header)
    if a.patient_null > 0:
        if a.merge_gap <= 0:
            sys.exit("ERROR: --patient_null needs --merge_gap > 0 (it re-places the merged altered events of each patient)")
        AE = BS[BS["scale"].isin(["arm", "chromosome"]) & BS["chr"].isin(CHROMS)].copy()
        AE["layer"] = np.where(AE["seg_mean"] > 0, "cna_gain", "cna_loss")
        last_g = {ch: int(np.where(grid_chr == ch)[0][-1]) for ch in CHROMS}
        AE["g0"] = [gpos.get((c, int(i)), -1) for c, i in zip(AE["chr"], AE["start"] // a.bin_size + 1)]
        AE["g1"] = [gpos.get((c, int(i)), last_g[c]) for c, i in zip(AE["chr"], (AE["end"] - 1) // a.bin_size + 1)]
        n_bad = int((AE["g0"] < 0).sum())
        AE = AE[AE["g0"] >= 0]
        AE["L"] = AE["g1"] - AE["g0"] + 1
        AE["terminal"] = False
        if a.deep_max_seg_mean < 0:   # NOTE (15/12/2026): deep deletions only block each other
            AE = AE.iloc[0:0].copy()
        if len(EV_LONG):   # NOTE (14/12/2026): long focal events (--short_max_bp) stay in place like arm events
            AE = pd.concat([AE, EV_LONG.assign(scale="focal_long", terminal=False)], ignore_index=True)
        log(f"  --patient_null: arm / chromosome events {len(AE)} "
            f"{AE.groupby(['layer', 'scale']).size().to_dict()} ({n_bad} starting beyond the dataset bins dropped)")
        # target spans: probed chromosomes and arms (a bin is in p if it ends before the centromere start, in q if it
        # starts after the centromere end); weight = number of probed bins in the span
        CHR_S, CHR_E, CHR_W, ARM_S, ARM_E, ARM_W, arm_names = [], [], [], [], [], [], []
        for ch in CHROMS:
            k = np.where(grid_chr == ch)[0]
            kp = k[probe_g[k] > 0]
            if len(kp) == 0:
                continue
            CHR_S.append(kp[0]); CHR_E.append(kp[-1]); CHR_W.append(len(kp))
            if ch not in CEN.index:
                continue
            for arm, m in (("p", grid_idx[kp] * a.bin_size <= CEN.loc[ch, "cs"]),
                           ("q", (grid_idx[kp] - 1) * a.bin_size >= CEN.loc[ch, "ce"])):
                if m.sum() > 0:
                    ARM_S.append(kp[m][0]); ARM_E.append(kp[m][-1]); ARM_W.append(int(m.sum())); arm_names.append(f"{ch}{arm}")
        PN_CHR_S, PN_CHR_E, PN_CHR_W = np.array(CHR_S), np.array(CHR_E), np.array(CHR_W, float)
        PN_ARM_S, PN_ARM_E, PN_ARM_W = np.array(ARM_S), np.array(ARM_E), np.array(ARM_W, float)
        log(f"  --patient_null: {len(PN_CHR_S)} target chromosomes, {len(PN_ARM_S)} target arms ({', '.join(arm_names)})")
        if not a.terminal_anchor:   # PA / QA are only built with --terminal_anchor; unused then (no terminal events)
            PA = QA = CSG = CEG = np.array([], np.int64)
        PN_B = {l: BPROP[("null", l)] for l in ("cna_gain", "cna_loss")}
        ok = probe_g > 0
        ALL = pd.concat([ev.assign(scale="focal")[["sample", "layer", "scale", "g0", "g1", "L", "terminal"]],
                         AE[["sample", "layer", "scale", "g0", "g1", "L", "terminal"]]], ignore_index=True)
        # observed: same-patient overlaps (the null forbids them; segmentation should not produce them)
        o = ALL.sort_values(["sample", "g0"])
        prev_g1 = o.groupby("sample")["g1"].cummax().groupby(o["sample"]).shift()
        log(f"  --patient_null: observed events overlapping an earlier event of the same patient: "
            f"{int((o['g0'] <= prev_g1).sum())} of {len(o)}")
        OBS_P = {}
        for l in ("cna_gain", "cna_loss"):
            for k, sub in (("focal", ALL[(ALL["layer"] == l) & (ALL["scale"] == "focal")]), ("all", ALL[ALL["layer"] == l])):
                diff = np.zeros(NG + 1)
                np.add.at(diff, sub["g0"].to_numpy(), 1); np.add.at(diff, sub["g1"].to_numpy() + 1, -1)
                OBS_P[(l, k)] = np.cumsum(diff)[:NG]
        # per patient, placement order: chromosome, arm, focal by decreasing length
        rank = {"chromosome": 0, "arm": 1, "focal_long": 1, "focal": 2}
        ALL["rank"] = ALL["scale"].map(rank)
        ALL = ALL.sort_values(["sample", "rank", "L"], ascending=[True, True, False])
        PN_PAT = [(g["scale"].tolist(), g["layer"].tolist(), g["L"].astype(int).tolist(), g["terminal"].astype(bool).tolist(),
                   g["g0"].astype(int).tolist()) for _, g in ALL.groupby("sample", sort=True)]
        if a.fix_large_events:
            log(f"  --patient_null --fix_large_events: arm / chromosome events kept at their observed position; "
                f"only focal events re-placed")
        chunks = np.array_split(np.arange(len(PN_PAT)), a.workers)
        log(f"  --patient_null: {len(PN_PAT)} patients, {len(ALL)} events, {a.patient_null} replicates, {a.workers} workers")
        with Pool(a.workers) as pool:
            res = pool.map(patient_null_job, [(list(c), a.seed * 100_003 + k) for k, c in enumerate(chunks)])
        REPS = {key: sum(r_[0][key] for r_ in res) for key in res[0][0]}
        fails = {kd: sum(r_[1][kd] for r_ in res) for kd in ("chromosome", "arm", "focal")}
        n_kind = ALL["scale"].value_counts().to_dict()
        log(f"  --patient_null: events with no free valid position (dropped), summed over replicates: "
            + ", ".join(f"{kd} {fails[kd]} of {n_kind.get(kd, 0) * a.patient_null}" for kd in fails)
            + (f"; long focal events kept in place: {n_kind.get('focal_long', 0)}" if a.short_max_bp > 0 else ""))
        for l in ("cna_gain", "cna_loss"):
            tot_f = REPS[(l, "focal")].sum(axis=1)
            obs_f = ALL.loc[(ALL["layer"] == l) & (ALL["scale"] == "focal"), "L"].sum()
            log(f"  --patient_null {l}: focal covered bins per replicate {tot_f.mean():.0f} (observed {obs_f}); "
                f"Spearman obs vs mean null over bins with probes: focal "
                f"{pd.Series(OBS_P[(l, 'focal')][ok]).corr(pd.Series(REPS[(l, 'focal')].mean(0)[ok]), method='spearman'):.3f}, "
                f"all {pd.Series(OBS_P[(l, 'all')][ok]).corr(pd.Series(REPS[(l, 'all')].mean(0)[ok]), method='spearman'):.3f}")
        cols = {"chr": grid_chr, "idx": grid_idx, "probe_density": probe_g}
        for (l, k), v in REPS.items():
            cols[f"obs_{k}_{l}"] = OBS_P[(l, k)]
            cols[f"exp_{k}_{l}"] = v.mean(axis=0)
            cols[f"sd_{k}_{l}"] = v.std(axis=0, ddof=1) if a.patient_null > 1 else np.nan
        pd.DataFrame(cols).to_csv(f"{out}/step2_patient_bins.tsv.gz", sep="\t", index=False)
        np.savez_compressed(f"{out}/step2_patient_reps.npz", **{f"{k}_{l}": v.astype(np.int16) for (l, k), v in REPS.items()})
        log(f"written {out}/step2_patient_bins.tsv.gz, step2_patient_reps.npz")
    # genes
    GB = pd.read_csv(f"{R0}/resources/reference_data/gencode/PC/v45_gene.sorted.bed", sep="\t", header=None,
                     usecols=[0, 1, 2, 3, 4], names=["chr", "start", "end", "ensg", "gene"])
    GB["chr"] = GB["chr"].astype(str).str.replace("chr", "", regex=False)
    GB["ensg"] = GB["ensg"].str.split(".").str[0]
    dup = GB.duplicated(["chr", "gene"], keep=False)
    GB = GB[~dup & GB["chr"].isin(CHROMS)].copy()
    GB["g"] = [gpos.get((c, int(m) // a.bin_size + 1), -1) for c, m in zip(GB["chr"], (GB["start"] + GB["end"]) // 2)]
    n_nobin = int((GB["g"] < 0).sum())
    GB = GB[GB["g"] >= 0]
    GB = GB[probe_g[GB["g"].to_numpy()] > 0]
    log(f"  genes: {len(GB)} protein-coding genes with a unique symbol on their chromosome and a probed midpoint bin "
        f"({int(dup.sum())} duplicated-symbol records and {n_nobin} genes beyond the grid removed)")
    CG = pd.read_csv(f"{R0}/resources/COSMIC/cancer_gene_census/Cosmic_CancerGeneCensus_v103_GRCh38.tsv", sep="\t", dtype=str)
    codes = CG["MUTATION_TYPES"].fillna("").str.split(",").apply(lambda xs: {x.strip() for x in xs})
    CG["ensg"] = CG["SYNONYMS"].fillna("").str.extract(r"(ENSG\d+)", expand=False)
    for code in ("A", "D"):
        sub = CG[codes.apply(lambda s_: code in s_)]
        by_sym = dict(zip(sub["GENE_SYMBOL"], sub["TIER"].astype(int)))
        by_ensg = dict(zip(sub["ensg"].dropna(), sub.loc[sub["ensg"].notna(), "TIER"].astype(int)))
        t = GB["gene"].map(by_sym)
        t = t.fillna(GB["ensg"].map(by_ensg))
        GB[f"cgc_{code}"] = t.fillna(0).astype(int)
        log(f"  CGC {code}: {len(sub)} genes, {int((GB[f'cgc_{code}'] > 0).sum())} in the gene set")
    GB["intogen"] = GB["gene"].isin(drivers)
    from sklearn.metrics import average_precision_score
    rows2 = []
    for l, code in (("cna_gain", "A"), ("cna_loss", "D")):
        GB[f"obs_{l}"] = OBS[l][GB["g"].to_numpy()]
        for nm in NULLS:
            ex = EXP[(nm, l)][GB["g"].to_numpy()]
            GB[f"exp_{nm}_{l}"] = ex
            sc = np.log2((GB[f"obs_{l}"] + 1) / (ex + 1))
            GB[f"score_{nm}_{l}"] = sc
            for tier_name, tiers in (("tier1", {1}), ("tier1+2", {1, 2})):
                pos = GB[f"cgc_{code}"].isin(tiers).to_numpy()
                for subset, m in (("all", np.ones(len(GB), bool)), ("IntOGen", ~pos | GB["intogen"].to_numpy()),
                                  ("not_IntOGen", ~pos | ~GB["intogen"].to_numpy())):
                    yy = pos[m]
                    rows2.append({"layer": l, "null": nm, "cgc": f"{code}_{tier_name}", "subset": subset,
                                  "n_pos": int(yy.sum()), "n_genes": int(m.sum()),
                                  "ap_over_base": average_precision_score(yy, sc.to_numpy()[m]) / yy.mean() if yy.sum() else np.nan,
                                  "median_score_nonCGC": float(np.median(sc.to_numpy()[~pos])),
                                  "share_nonCGC_obs_gt_exp": float((GB[f"obs_{l}"].to_numpy()[~pos] > ex[~pos]).mean())})
    S2 = pd.DataFrame(rows2)
    S2.to_csv(f"{out}/step2_summary.tsv", sep="\t", index=False)
    GB.drop(columns="g").to_csv(f"{out}/step2_genes.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"chr": grid_chr, "idx": grid_idx, "probe_density": probe_g}
                 | {f"obs_{l}": OBS[l] for l in OBS} | {f"exp_{nm}_{l}": v for (nm, l), v in EXP.items()}
                 | {f"b_{nm}_{l}": v for (nm, l), v in BPROP.items()}).to_csv(
        f"{out}/step2_bins.tsv.gz", sep="\t", index=False)
    log("STEP 2 summary (subset all):\n" + S2[S2["subset"] == "all"].round(4).to_string(index=False))
    log(f"written {out}/step2_summary.tsv, step2_genes.tsv.gz, step2_bins.tsv.gz")
    sys.exit(0)

# ======================================== null without one predictor (NOTE 11/12/2026) ==============================
def drop_job(job):
    feats, layer, r = job
    return layer, ",".join(feats), r, heldout_dev(D[feats].to_numpy(float), layer, r)


if a.null_drop_from is not None:
    FS = pd.read_csv(f"{R0}/{a.null_drop_from}", sep="\t")
    rows_d = []
    with Pool(a.workers) as pool:
        for l in ["cna_gain", "cna_loss"]:
            full = FS.loc[FS["layer"] == l, "predictor"].tolist()
            missing = [f for f in a.null_drop if f not in full]
            if missing:
                sys.exit(f"ERROR: {missing} not in the {l} null set {full}")
            dev0 = heldout_dev(D[[]].to_numpy(float), l, 1.0)
            sets = {"full": full} | {f"without_{f}": [x for x in full if x != f] for f in a.null_drop}
            res = pool.map(drop_job, [(fs, l, r) for fs in sets.values() for r in a.ridges])
            best = {}
            for _, key, r, d in res:
                if key not in best or d < best[key][1]:
                    best[key] = (r, d)
            de_full = 1 - best[",".join(full)][1] / dev0
            for f in a.null_drop:
                r, d = best[",".join(sets[f"without_{f}"])]
                rows_d.append({"layer": l, "dropped": f, "dev_expl_full": de_full, "dev_expl_without": 1 - d / dev0,
                               "drop": de_full - (1 - d / dev0), "share": (de_full - (1 - d / dev0)) / de_full,
                               "ridge_without": r, "ridge_full": best[",".join(full)][0]})
                log(f"  {l}: full {de_full:.5f}; without {f} {1 - d / dev0:.5f} -> share {rows_d[-1]['share']:.4f}")
    pd.DataFrame(rows_d).to_csv(f"{out}/null_drop.tsv", sep="\t", index=False)
    log(f"written {out}/null_drop.tsv")
    sys.exit(0)

# ======================================== forward module selection (NOTE 11/12/2026) ================================
def forward_eval(job):
    """Held-out deviance of the current set plus one candidate (optionally circularly shifted)."""
    feats, cand, layer, ridge, shift = job
    X = D[feats + [cand]].to_numpy(float)
    if shift:
        X[:, -1] = np.roll(X[:, -1], shift)
    return cand, shift, heldout_dev(X, layer, ridge)


if a.forward_from is not None:
    if not a.one_per_group:
        sys.exit("ERROR: --forward_from needs --one_per_group (the model uses group representatives)")
    TH = pd.read_csv(f"{R0}/{a.forward_from}", sep="\t").fillna("")
    rep_now = {g: MODEL_FEATS[cols_of[g][0]] for g in GROUPS}
    if sorted(TH["representative"]) != sorted(rep_now.values()):
        sys.exit(f"ERROR: representatives in {a.forward_from} differ from this run's: use the same --redundancy_rho, "
                 f"--rep_seed (and data filters) as the run that wrote it")
    CORE = TH.loc[TH["core"].astype(str) == "True", "representative"].tolist()
    log(f"FORWARD: core ({len(CORE)}) {CORE}; candidates {len(MODEL_FEATS) - len(CORE)} representatives; "
        f"{a.forward_shifts} shifts per round, max {a.forward_max_rounds} rounds")
    rng_f = np.random.default_rng(a.seed)
    n = len(D)
    final_rows = []
    with Pool(a.workers) as pool:
        for l in ["cna_gain", "cna_loss"]:
            dev0 = heldout_dev(D[[]].to_numpy(float), l, 1.0)
            cur = list(CORE)
            for f in CORE:
                final_rows.append({"layer": l, "predictor": f, "role": "core", "round": 0})
            rows_f = []
            for rnd in range(1, a.forward_max_rounds + 1):
                # ridge retuned on the current set
                tune = pool.map(forward_eval, [(cur[:-1], cur[-1], l, r, 0) for r in a.ridges])
                devs = {r: t[2] for r, t in zip(a.ridges, tune)}
                ridge = min(devs, key=devs.get)
                dev_cur = devs[ridge]
                cands = [f for f in MODEL_FEATS if f not in cur]
                if not cands:
                    break
                res = pool.map(forward_eval, [(cur, c, l, ridge, 0) for c in cands])
                gains = sorted(((1 - d / dev0) - (1 - dev_cur / dev0), c) for c, _, d in res)[::-1]
                best_gain, best = gains[0]
                shifts = [int(rng_f.integers(int(0.1 * n), int(0.9 * n))) for _ in range(a.forward_shifts)]
                if a.forward_null == "matched":
                    null = pool.map(forward_eval, [(cur, best, l, ridge, sh) for sh in shifts])
                    null_gain = np.array([(1 - d / dev0) - (1 - dev_cur / dev0) for _, _, d in null])
                else:   # per shift, the largest gain over ALL shifted candidates (same shift for every candidate)
                    null = pool.map(forward_eval, [(cur, c, l, ridge, sh) for sh in shifts for c in cands])
                    best_per_shift = {}
                    for c, sh, d in null:
                        gn = (1 - d / dev0) - (1 - dev_cur / dev0)
                        best_per_shift[sh] = max(best_per_shift.get(sh, -np.inf), gn)
                    null_gain = np.array(list(best_per_shift.values()))
                q95 = float(np.quantile(null_gain, 0.95))
                kept = best_gain > q95
                rows_f.append({"layer": l, "round": rnd, "candidate": best, "gain": best_gain, "shift_q95": q95,
                               "shift_max": null_gain.max(), "kept": kept, "dev_expl_before": 1 - dev_cur / dev0,
                               "ridge": ridge, "runner_up": gains[1][1] if len(gains) > 1 else "",
                               "runner_up_gain": gains[1][0] if len(gains) > 1 else np.nan})
                log(f"  {l} round {rnd}: set {len(cur)}, dev expl {1 - dev_cur / dev0:.4f} (ridge {ridge:g}); best "
                    f"{best} gain {best_gain:+.5f} vs shifted q95 {q95:+.5f} -> {'KEPT' if kept else 'STOP'}")
                if not kept:
                    break
                cur.append(best)
                final_rows.append({"layer": l, "predictor": best, "role": "module", "round": rnd})
            pd.DataFrame(rows_f).to_csv(f"{out}/forward_{l}.tsv", sep="\t", index=False)
            log(f"  {l}: final {len(cur)} predictors ({len(cur) - len(CORE)} modules): {cur[len(CORE):]}")
    FS = pd.DataFrame(final_rows)
    FS["members"] = FS["predictor"].map({MODEL_FEATS[cols_of[g][0]]: ",".join(MEMBERS[g]) for g in GROUPS})
    FS.to_csv(f"{out}/forward_final_sets.tsv", sep="\t", index=False)
    log(f"written {out}/forward_cna_gain.tsv, forward_cna_loss.tsv, forward_final_sets.tsv")
    sys.exit(0)

# ======================================== reference fits =============================================================
DEV0 = {l: heldout_dev(X_all[:, :0], l, 1.0) for l in LAYERS}       # intercept + exposure only


def tune_job(job):
    l, r = job
    return l, r, heldout_dev(X_all, l, r)


RIDGE = {}
with Pool(min(a.workers, len(LAYERS) * len(a.ridges))) as pool:     # NOTE (11/12/2026): parallel (was serial, ~8 min)
    TUNE = pool.map(tune_job, [(l, r) for l in LAYERS for r in a.ridges])
for l in LAYERS:
    devs = {r: d for ll, r, d in TUNE if ll == l}
    RIDGE[l] = min(devs, key=devs.get)
    log(f"  {l}: full-model dev explained per ridge " + ", ".join(f"{r:g}: {1 - d / DEV0[l]:.4f}" for r, d in devs.items())
        + f" -> ridge {RIDGE[l]:g}")
DEV_FULL = {l: heldout_dev(X_all, l, RIDGE[l]) for l in LAYERS}


def de(dev, l):
    return 1 - dev / DEV0[l]


def reduced_and_marginal(g):
    keep = np.setdiff1d(np.arange(len(MODEL_FEATS)), cols_of[g])
    res = {}
    for l in LAYERS:
        res[l] = (heldout_dev(X_all[:, keep], l, RIDGE[l]), heldout_dev(X_all[:, cols_of[g]], l, RIDGE[l]))
    return g, res


def null_job(job):
    g, k, shift = job
    X = X_all.copy()
    X[:, cols_of[g]] = np.roll(X_all[:, cols_of[g]], shift, axis=0)
    return g, k, {l: heldout_dev(X, l, RIDGE[l]) for l in LAYERS}


rng = np.random.default_rng(a.seed)
n = len(D)
RUN_TEST = a.n_shifts > 0      # NOTE (11/12/2026): --n_shifts 0 = threshold rule only, no shift test
jobs = [(g, kk, int(rng.integers(int(0.1 * n), int(0.9 * n)))) for g in GROUPS for kk in range(a.n_shifts)]
with Pool(a.workers if RUN_TEST else 1) as pool:
    RED = dict(pool.map(reduced_and_marginal, GROUPS)) if RUN_TEST else {}
    log(f"reduced and marginal fits done ({len(GROUPS)} groups); {len(jobs)} null jobs")
    NULL = []
    for i, (g, kk, res) in enumerate(pool.imap_unordered(null_job, jobs, chunksize=4) if RUN_TEST else []):
        for l in LAYERS:
            NULL.append((g, kk, l, de(res[l], l) - de(RED[g][l][0], l)))
        if (i + 1) % max(1, len(jobs) // 20) == 0:
            log(f"  null jobs {i + 1}/{len(jobs)}")
NL = pd.DataFrame(NULL, columns=["group", "shift", "layer", "gain_null"])
if RUN_TEST:
    NL.to_csv(f"{out}/null_gains.tsv.gz", sep="\t", index=False)

# ======================================== full-data coefficients (signs) ============================================
coef_rows = []
for l in LAYERS:
    bins, y, E = ROWS[l]
    X = X_all[bins]; m, s = np.nanmean(X, 0), np.nanstd(X, 0); s[s == 0] = 1
    b = fit_poisson(np.hstack([np.ones((len(bins), 1)), np.nan_to_num((X - m) / s)]), y, np.log(E), RIDGE[l])
    coef_rows += [(l, f, b[1 + j]) for j, f in enumerate(MODEL_FEATS)]
CO = pd.DataFrame(coef_rows, columns=["layer", "feature", "coef"])
CO.to_csv(f"{out}/coefficients.tsv", sep="\t", index=False)
coef = CO.pivot(index="feature", columns="layer", values="coef")

# ======================================== mutation labels ============================================================
lab = {}
for kcls in ("mis", "trunc"):
    f = f"{R0}/analyses/v4/{a.cohort}/20000bp/bg_threshold_tuning/mut_{kcls}/tuned_labels.tsv"
    lab[kcls] = pd.read_csv(f, sep="\t").set_index("feature")
is_O = {f: any(f in lab[c].index and bool(lab[c].at[f, "bg_sig_tuned"]) for c in lab) for f in FEATS}
is_S = {f: any(f in lab[c].index and lab[c].at[f, "p_sel_bh"] < 0.2 for c in lab) for f in FEATS}
no_label = [f for f in FEATS if not all(f in lab[c].index for c in lab)]
if no_label:
    log(f"features without mutation labels (treated as not O, not S): {no_label}")

# ======================================== threshold rule (NOTE 11/12/2026) =========================================
trows = []
for g in GROUPS:
    rep_f = MODEL_FEATS[cols_of[g][0]] if a.one_per_group else None
    r = {"group": g, "representative": rep_f or "", "members": ",".join(MEMBERS[g]), "n_members": len(MEMBERS[g])}
    for l in LAYERS:
        if a.one_per_group:
            r[f"coef_{l}"] = coef.at[rep_f, l]
        else:   # without representatives: the member with the largest |coef| in the layer
            cl = coef.loc[MEMBERS[g], l]
            r[f"coef_{l}"] = cl.loc[cl.abs().idxmax()]
    r["core"] = all(abs(r[f"coef_{l}"]) >= a.thr for l in LAYERS)
    r["mut_O_members"] = ",".join(f for f in MEMBERS[g] if is_O[f] and not is_S[f])
    r["mut_S_members"] = ",".join(f for f in MEMBERS[g] if is_S[f])
    r["mut_unlabelled_members"] = ",".join(f for f in MEMBERS[g] if not is_O[f] and not is_S[f])
    trows.append(r)
TT = pd.DataFrame(trows).sort_values(["core", "group"], ascending=[False, True]).reset_index(drop=True)
TT.to_csv(f"{out}/core_threshold.tsv", sep="\t", index=False)
for l in LAYERS:
    log(f"  {l}: ridge {RIDGE[l]:g}, held-out dev explained full model {de(DEV_FULL[l], l):.4f}")
log(f"threshold rule |coef| >= {a.thr} in every layer: {int(TT['core'].sum())} core groups of {len(TT)}\n"
    + TT[TT["core"]][["representative", "members", "coef_syn", "coef_cna_gain", "coef_cna_loss", "mut_O_members",
                      "mut_S_members"]].to_string(index=False))
if not RUN_TEST:
    log(f"written {out}/ (no shift test: --n_shifts 0)")
    sys.exit(0)

# ======================================== summary ===================================================================
rows = []
for g in GROUPS:
    members = MEMBERS[g]
    r = {"group": g, "members": ",".join(members), "n_members": len(members)}
    ps = []
    for l in LAYERS:
        obs = de(DEV_FULL[l], l) - de(RED[g][l][0], l)
        nul = NL.loc[(NL["group"] == g) & (NL["layer"] == l), "gain_null"].to_numpy()
        pv = (1 + np.sum(nul >= obs)) / (len(nul) + 1)
        ps.append(pv)
        # sign: of the member with the largest |coef| in this layer
        cl = coef.loc[[m for m in members if m in coef.index], l]
        r |= {f"gain_{l}": obs, f"null_mean_{l}": nul.mean(), f"null_q95_{l}": np.quantile(nul, 0.95), f"p_{l}": pv,
              f"marginal_{l}": de(RED[g][l][1], l), f"sign_{l}": "+" if cl.loc[cl.abs().idxmax()] > 0 else "-"}
    r["p_core"] = max(ps)
    r["mut_O_members"] = ",".join(f for f in members if is_O[f] and not is_S[f])
    r["mut_S_members"] = ",".join(f for f in members if is_S[f])
    rows.append(r)
T = pd.DataFrame(rows)
order = np.argsort(T["p_core"].to_numpy())
q = T["p_core"].to_numpy()[order] * len(T) / np.arange(1, len(T) + 1)
q = np.minimum.accumulate(q[::-1])[::-1]
T.loc[T.index[order], "q_core"] = np.minimum(q, 1)
T = T.sort_values(["p_core", "group"]).reset_index(drop=True)
T.to_csv(f"{out}/core_test.tsv", sep="\t", index=False)
for l in LAYERS:
    log(f"  {l}: ridge {RIDGE[l]:g}, held-out dev explained full model {de(DEV_FULL[l], l):.4f}")
log("top groups by p_core:\n" + T.head(15)[["group", "members", "p_syn", "p_cna_gain", "p_cna_loss", "p_core", "q_core",
                                            "sign_syn", "sign_cna_gain", "sign_cna_loss"]].to_string(index=False))
log(f"written {out}/")
