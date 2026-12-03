#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab) - SEMI-SYNTHETIC simulation study of the O/S labelling (pilot_interaction_identity.py).
One call = one simulated world: the REAL 20 kb feature matrix (real features, collinearity, spatial structure, exposure)
with SIMULATED counts in which the roles of the predictors are planted, plus the truth table to score the labels.

Design (agreed with Gab, 02/12/2026)
  X       real feature matrix, prepared exactly as the pilot does (gene-level NA -> 0, distances NA -> 2e6, features
          with >= 50% NA or constant dropped; Hi-C eigenvectors oriented by GC); bins of the model only (cds_bp >=
          MIN_EXONIC_BP, context-weighted sites > 0 for synonymous and missense). The OG / TSG distances are NOT used
          (validation-only, as in the real runs; Gab: no positive-control arm).
  roles   drawn AT RANDOM among the real features in every world (no hand-picking), plus SYNTHETIC columns with exact
          truth (scored separately, they are cleaner than real features):
            O        N_O real features: supply of all classes, log-supply = sum beta_i z_i (z = rank-normal score)
            S_broad  1 real feature: the "genes" (see units) in its top decile are drivers with prob Q_BROAD, missense
                     x M_BROAD (selection, but most top-decile genes are not drivers: proxy-like)
            S_neg    1 real feature: genes in its top decile depleted, missense x M_NEG (negative selection)
            C        1 real feature: missense-only supply x exp(GAMMA_C z), NOT selection
            syn_S_rare   synthetic: > 0 only in N_RARE random genes, all drivers, missense x M_RARE
            syn_C_local  synthetic: > 0 in C_LOCAL_FRAC of the bins (hotspots), missense x exp(GAMMA_LOCAL), NOT selection
            syn_S_copy   synthetic, only if COPY_R > 0: noisy copy of S_broad (correlation ~COPY_R), no own effect
            free drivers random genes (FREE_FRAC of the genes), missense x M_FREE, carried by no feature
          truth of every other real feature: "none", or "O-proxy" / "S-proxy" / "C-proxy" if |Spearman| >= PROXY_R
          with a planted feature of that role (scored separately: a label O on an O-proxy is acceptable).
  units   "genes" = runs of consecutive model bins on one chromosome with gaps <= GENE_GAP_BINS (the dataset has no
          gene name per bin); a gene-level value = mean of the feature over its bins.
  counts  synonymous      Poisson(wsites_syn * base * supply)
          missense        Poisson(wsites_mis * base * K * supply * exp(GAMMA_C z_C) * local_C * selection)
          truncating      Poisson(wsites_trunc * base * K_TRUNC * supply)   (not tested: --contrasts mut_mis)
          base, K, K_TRUNC = real totals (so the counts per bin match the real data); SD_LOG_SUPPLY sets the strength of
          the supply (calibration target: background deviance on synonymous of the real cohort, see the log).
  scenarios   one factor at a time from a baseline (SCENARIOS below); --scenario picks one, --rep the replicate seed.
Outputs (--out_dir): sim_dataset.tsv (pilot format: binID, cds_bp, mut_n_*, sites_* = the real context-weighted sites,
  features), truth.tsv (feature, role, source real/synthetic, proxy_of), world.tsv (scenario parameters, drawn roles,
  summary statistics of the simulated vs real counts for the calibration check).
Usage (cluster, pilot env, repository root):
  python sim_semisynthetic_dataset.py --dataset data/feature_matrix/<20 kb dataset> \
      --exposure_file analyses/v4/<C>/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv \
      --scenario baseline --rep 1 --out_dir analyses/v4/sim_study/<C>/baseline/rep1
  then pilot_interaction_identity.py --dataset <out_dir>/sim_dataset.tsv --contrasts mut_mis ... (see sim_study_submit.sh)
"""
import argparse, os, sys, zlib
import numpy as np, pandas as pd
from scipy.stats import norm, spearmanr

BASELINE = dict(N_O=4, SD_LOG_SUPPLY=0.5, Q_BROAD=0.1, M_BROAD=3.0, M_NEG=0.7, GAMMA_C=0.1, N_RARE=20, M_RARE=4.0,
                C_LOCAL_FRAC=0.02, GAMMA_LOCAL=0.5, COPY_R=0.0, FREE_FRAC=0.005, M_FREE=3.0, SD_NOISE=0.0,
                SEL_TRUNC=0, TOP_FRAC=0.1)
# NOTE (02/12/2026, Gab: truncating-like scenario): SEL_TRUNC = 1 puts the selection and the non-synonymous-specific
# supply (C, local C) on the TRUNCATING counts instead of the missense ones (missense then carries supply only; run the
# pilot with --contrasts mut_trunc). TOP_FRAC = share of genes in the top set of the S_broad feature (default 0.1, the
# top decile used so far); the S_neg top set stays the top decile.
# NOTE (02/12/2026, calibration): SD_NOISE = sd of a bin-level log-normal factor shared by ALL classes and carried by no
# feature (supply that no predictor explains: unmodelled processes, patient heterogeneity). Without it the simulated
# worlds were far easier than the real ones (background deviance on synonymous 0.44 vs 0.21 in LUAD). Drawn from its
# own random generator, so SD_NOISE = 0 leaves every world exactly as before. BASELINE values are provisional until the
# calibration grid (sim_calibrate_submit.sh) is read.
# one factor at a time from the baseline (fixed before any run)
# NOTE (02/12/2026, Gab: "make them relative"): after the calibration the baseline differs by cohort (passed with
# --base_set by the launcher), so the scenario levels are RELATIVE to it where an absolute value would change meaning:
#   ("mul", f)  value = f x the calibrated base value          ("pow", e)  value = base value ** e (an effect on the
#   log scale: x2.5 ** 0.5 = x1.58 weaker, ** 1.6 = x4.3 stronger)
# Absolute where the level is a count or a fixed effect: rare genes (5 / 30, base 10), rare effect (x2 / x6), C and
# local C, collinear copy, negative selection, no selection. toy_match stays absolute (comparison with the toy run).
MUL = lambda f: ("mul", f)
POW = lambda e: ("pow", e)
SCENARIOS = {"baseline": {},
             "rare_n5": dict(N_RARE=5), "rare_n30": dict(N_RARE=30),
             "rare_m2": dict(M_RARE=2.0), "rare_m6": dict(M_RARE=6.0),
             "broad_qlow": dict(Q_BROAD=MUL(0.5)), "broad_qhigh": dict(Q_BROAD=MUL(2.5)),
             "broad_mlow": dict(M_BROAD=POW(0.5)), "broad_mhigh": dict(M_BROAD=POW(1.6)),
             "C0": dict(GAMMA_C=0.0, GAMMA_LOCAL=0.0), "C_strong": dict(GAMMA_C=0.3),
             "Clocal_strong": dict(GAMMA_LOCAL=1.0),
             "copy_r07": dict(COPY_R=0.7), "copy_r095": dict(COPY_R=0.95),
             "neg_off": dict(M_NEG=1.0), "neg_strong": dict(M_NEG=0.5),
             "supply_weak": dict(SD_LOG_SUPPLY=MUL(0.5)), "supply_strong": dict(SD_LOG_SUPPLY=MUL(1.6)),
             # NOTE (02/12/2026, Gab): calibration run with the effect sizes of the first (toy) simulation,
             # sim_planted_roles_dataset.py, so the two can be compared: 3 O (log-supply sd 0.71 = sqrt(0.5^2 + 0.4^2 +
             # 0.3^2)), broad S x4 in 30% of the high genes, rare S 20 genes x4, free drivers 1% x4, C gamma 0.3, no
             # negative S, no local C, no synthetic copy (the real features carry their own collinearity)
             "toy_match": dict(N_O=3, SD_LOG_SUPPLY=0.71, Q_BROAD=0.3, M_BROAD=4.0, M_NEG=1.0, GAMMA_C=0.3,
                               N_RARE=20, M_RARE=4.0, GAMMA_LOCAL=0.0, COPY_R=0.0, FREE_FRAC=0.01, M_FREE=4.0,
                               SD_NOISE=0.0),   # NOTE (02/12/2026): explicit, so a cohort --base_set never leaks in
             # NOTE (02/12/2026, Gab): NO selection of any kind (broad, rare, negative, free drivers all off; their
             # features become "none (inactive ...)"): does the test call S when there is nothing? C on / C off
             "no_sel": dict(M_BROAD=1.0, M_RARE=1.0, M_NEG=1.0, M_FREE=1.0),
             "no_sel_C0": dict(M_BROAD=1.0, M_RARE=1.0, M_NEG=1.0, M_FREE=1.0, GAMMA_C=0.0, GAMMA_LOCAL=0.0),
             # NOTE (02/12/2026, Gab): copy of the one real success (haploinsufficiency on BRCA truncating, TSG obs/exp
             # 10-14): selection on TRUNCATING counts, x10, and an S_broad feature that marks the selected genes
             # SPECIFICALLY (drivers = 50% of its top 1% genes, ~40 genes, instead of 2% of its top decile); rare and
             # free drivers x10 too. Absolute values (a regime, not a level of the calibrated baseline).
             "trunc_like": dict(SEL_TRUNC=1, TOP_FRAC=0.01, Q_BROAD=0.5, M_BROAD=10.0, M_RARE=10.0, M_FREE=10.0)}
MIN_EXONIC_BP, GENE_GAP_BINS, PROXY_R = 500, 2, 0.5

p_ = argparse.ArgumentParser()
p_.add_argument("--dataset", required=True)
p_.add_argument("--exposure_file", required=True)
p_.add_argument("--scenario", required=True, choices=list(SCENARIOS))
p_.add_argument("--rep", type=int, required=True, help="replicate: seed of the roles and of the counts")
p_.add_argument("--out_dir", required=True)
p_.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                help="NOTE (02/12/2026): override a parameter on top of the scenario (calibration grid), repeatable")
p_.add_argument("--dump_truth", action="store_true",
                help="NOTE (03/12/2026): also write bin_truth.tsv (per-bin true expected count and planted multipliers, for "
                     "the oracle check sim_oracle_check.py); uses no random draw, so the world is identical")
p_.add_argument("--base_set", action="append", default=[], metavar="KEY=VALUE",
                help="NOTE (02/12/2026): calibrated cohort baseline, applied BEFORE the scenario (relative levels act on it)")
a = p_.parse_args()


def parse_kv(kv, flag):
    key, _, val = kv.partition("=")
    if key not in BASELINE:
        sys.exit(f"ERROR: {flag} {kv}: unknown parameter {key} (known: {sorted(BASELINE)})")
    return key, type(BASELINE[key])(float(val))


# order: defaults < calibrated cohort base (--base_set) < scenario (relative levels resolved on the base) < --set
P = dict(BASELINE)
for kv in a.base_set:
    k_, v_ = parse_kv(kv, "--base_set"); P[k_] = v_
for k_, v_ in SCENARIOS[a.scenario].items():
    if isinstance(v_, tuple):
        P[k_] = P[k_] * v_[1] if v_[0] == "mul" else P[k_] ** v_[1]
    else:
        P[k_] = v_
for kv in a.set:
    k_, v_ = parse_kv(kv, "--set"); P[k_] = v_
# NOTE (02/12/2026): seed = (replicate, stable hash of the scenario name), so adding scenarios never changes the worlds
# of the others (a position in a list would)
# NOTE (02/12/2026, Gab: pairing): every scenario of the study uses the SAME seed for a given replicate, so replicate r
# draws the same real features as O / S_broad / S_neg / C, the same supply coefficients and noise in every scenario,
# and a scenario differs from the baseline only in the factor it changes (the random draw of the roles alone moved the
# background deviance by ~0.06 between replicates in the calibration). toy_match keeps its own seed (its 10 worlds
# were already run and stay valid).
SEED_KEY = zlib.crc32(a.scenario.encode()) if a.scenario == "toy_match" else zlib.crc32(b"paired")
rng = np.random.default_rng([a.rep, SEED_KEY])
os.makedirs(a.out_dir, exist_ok=True)
def log(msg): print(msg, flush=True)

# ------------------------------- real matrix, prepared as in pilot_interaction_identity.py -------------------------------
D = pd.read_csv(a.dataset, sep="\t")
W = pd.read_csv(a.exposure_file, sep="\t", dtype={"binID": str})
need = ["binID", "wsites_syn", "wsites_mis", "wsites_trunc"]
if [c for c in need if c not in W.columns]:
    sys.exit(f"ERROR: {a.exposure_file} lacks {[c for c in need if c not in W.columns]}")
D = D.merge(W[need], on="binID", how="left")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
chrom_order = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
D = D.sort_values(["chr", "idx"], key=lambda s: s.map(chrom_order) if s.name == "chr" else s).reset_index(drop=True)
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
VALIDATION_ONLY = [c for c in ("dist.to.closest.OG", "dist.to.closest.TSG") if c in D.columns]
EXPOSURE = [c for c in D.columns if c.startswith(("sites_", "wsites_"))]
FEATS = [c for c in D.columns if c not in ALT + VALIDATION_ONLY + EXPOSURE + ["cds_bp", "binID", "chr", "idx"]]
gene_level = [c for c in FEATS if c in ("ess_score", "haploinsufficiency_score", "complex_density",
              "n_complex_partners_trans", "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in gene_level:
    D[c] = D[c].fillna(0)
for c in [c for c in FEATS if c.startswith("dist")]:
    D[c] = D[c].fillna(2e6)
# NOTE (02/12/2026, triple check): the NA / constant filters and the eigenvector orientation are computed on the MODEL
# bins, i.e. on exactly the rows of sim_dataset.tsv, as the pilot will recompute them on that file. Computed on all bins
# (first version) a feature could get a planted role and then be dropped by the pilot, and the pilot could re-flip an
# eigenvector on some chromosomes, reversing a planted effect there.
FEATS_full = [c for c in FEATS if D[c].isna().mean() < 0.5 and D[c].nunique() > 1]   # the set of the real runs
keep = (D["cds_bp"] >= MIN_EXONIC_BP) & (D["wsites_syn"] > 0) & (D["wsites_mis"] > 0) & (D["wsites_trunc"] > 0) \
       & D["mut_n_syn"].notna() & D["mut_n_mis"].notna() & D["mut_n_trunc"].notna()
d = D[keep].reset_index(drop=True)
n = len(d)
too_many_na = [c for c in FEATS if d[c].isna().mean() >= 0.5]
constant = [c for c in FEATS if c not in too_many_na and d[c].nunique() <= 1]
FEATS = [c for c in FEATS if c not in too_many_na + constant]
eig = [c for c in FEATS if c.startswith("eigen_")]
if eig and "GC_content" in FEATS:
    for ch, rows in d.groupby("chr").groups.items():
        for c in eig:
            r = d.loc[rows, c].corr(d.loc[rows, "GC_content"], method="spearman")
            if pd.notna(r) and r < 0:
                d.loc[rows, c] = -d.loc[rows, c]
log(f"{a.scenario} rep {a.rep}: {len(D)} bins, {n} model bins (dropped {len(D) - n}: cds_bp < {MIN_EXONIC_BP}, no "
    f"sites or NA count); {len(FEATS)} real features (dropped on the model bins: {too_many_na + constant}; vs the "
    f"full-matrix set of the real runs: only there {sorted(set(FEATS_full) - set(FEATS))}, only here "
    f"{sorted(set(FEATS) - set(FEATS_full))})")


def z_of(x):
    """Rank-normal score (robust to skewed / heavy-tailed features); NA -> 0 (the median)."""
    x = pd.Series(x)
    r = x.rank(pct=True, method="average")
    z = pd.Series(norm.ppf(np.clip(r * len(x) / (len(x) + 1), 1e-6, 1 - 1e-6)), index=x.index)
    return z.fillna(0.0).to_numpy()


# ------------------------------------------------ units ("genes") ------------------------------------------------
chroms, idx = d["chr"].to_numpy(), d["idx"].to_numpy()
gene = np.zeros(n, int)
for i in range(1, n):
    gene[i] = gene[i - 1] + int(chroms[i] != chroms[i - 1] or idx[i] - idx[i - 1] > GENE_GAP_BINS)
n_genes = gene.max() + 1
if n_genes < 200:   # roles need enough genes (top decile, rare genes, free drivers)
    sys.exit(f"ERROR: only {n_genes} gene units from {n} model bins (gap > {GENE_GAP_BINS} bins = new unit): the "
             f"matrix looks contiguous, not a coding-bin matrix; check --dataset")
gene_mean = lambda v: pd.Series(v).groupby(gene).mean().to_numpy()   # per gene


def top_decile(gm, frac=0.1):
    """NOTE (02/12/2026, triple check): exactly 10% (frac) of the genes with the highest value; ties broken at random
    (with ties, '>= 90th percentile' could select far more than 10% and inflate the planted effect)."""
    k = max(1, int(round(frac * len(gm))))
    order = np.lexsort((rng.random(len(gm)), -gm))      # by value (descending), random among ties
    tied = float(np.mean(gm == gm[order[k - 1]]))
    return np.sort(order[:k]), tied

# ------------------------------------------------ random roles ------------------------------------------------
drawn = [str(f) for f in rng.choice(FEATS, size=P["N_O"] + 3, replace=False)]
O_feats, S_broad, S_neg, C_feat = drawn[:P["N_O"]], drawn[P["N_O"]], drawn[P["N_O"] + 1], drawn[P["N_O"] + 2]
Z = {f: z_of(d[f]) for f in drawn}
beta = rng.normal(size=P["N_O"])
log_supply = sum(b * Z[f] for b, f in zip(beta, O_feats))
log_supply = P["SD_LOG_SUPPLY"] * (log_supply - log_supply.mean()) / log_supply.std()

selection = np.ones(n)
# S_broad: top decile genes (gene mean of the feature), each a driver with prob Q_BROAD
gm = gene_mean(Z[S_broad])
top_broad, tied_broad = top_decile(gm, P["TOP_FRAC"])
broad_drivers = top_broad[rng.random(len(top_broad)) < P["Q_BROAD"]]
selection[np.isin(gene, broad_drivers)] *= P["M_BROAD"]
# S_neg: every top-decile gene depleted
gm = gene_mean(Z[S_neg])
top_neg, tied_neg = top_decile(gm)
selection[np.isin(gene, top_neg)] *= P["M_NEG"]
# synthetic rare S
free_pool = np.setdiff1d(np.arange(n_genes), np.concatenate([broad_drivers, top_neg]))
rare_genes = rng.choice(free_pool, size=P["N_RARE"], replace=False)
rare_val = np.zeros(n_genes); rare_val[rare_genes] = rng.uniform(0.5, 1.0, P["N_RARE"])
syn_S_rare = rare_val[gene]
selection[np.isin(gene, rare_genes)] *= P["M_RARE"]
# free drivers (no feature)
free_pool = np.setdiff1d(free_pool, rare_genes)
free_genes = free_pool[rng.random(len(free_pool)) < P["FREE_FRAC"]]
selection[np.isin(gene, free_genes)] *= P["M_FREE"]
# synthetic local C (hotspot bins), missense only, not selection
hot = rng.random(n) < P["C_LOCAL_FRAC"]
syn_C_local = np.where(hot, rng.uniform(0.5, 1.0, n), 0.0)
local_C = np.exp(P["GAMMA_LOCAL"] * syn_C_local / 0.75)            # mean hotspot value 0.75 -> x exp(GAMMA_LOCAL)
# synthetic collinear copy of S_broad (no own effect)
synth = {"syn_S_rare": syn_S_rare, "syn_C_local": syn_C_local}
if P["COPY_R"] > 0:
    zb = Z[S_broad]
    noise_sd = np.sqrt(1 / P["COPY_R"] ** 2 - 1)
    synth["syn_S_copy"] = zb + noise_sd * rng.normal(size=n)

# ------------------------------------------------ counts ------------------------------------------------
base = d["mut_n_syn"].sum() / d["wsites_syn"].sum()
K = (d["mut_n_mis"].sum() / d["wsites_mis"].sum()) / base
K_T = (d["mut_n_trunc"].sum() / d["wsites_trunc"].sum()) / base
# the supply factor is rescaled to a site-weighted mean of 1, so the expected synonymous total equals the real one
# (exp of a centred log-supply has mean > 1); the class factors (C, selection) stay on top of it, as planted
supply = np.exp(log_supply)
supply = supply / np.average(supply, weights=d["wsites_syn"].to_numpy())
log_supply = np.log(supply)
if P["SD_NOISE"] > 0:   # NOTE (02/12/2026): unexplained bin-level supply, shared by all classes, own generator
    rng_noise = np.random.default_rng([a.rep, SEED_KEY, 99])   # paired too
    noise = rng_noise.normal(0.0, P["SD_NOISE"], n)
    noise = np.exp(noise) / np.average(np.exp(noise), weights=d["wsites_syn"].to_numpy())
    log_supply = log_supply + np.log(noise)
mu_syn = d["wsites_syn"].to_numpy() * base * np.exp(log_supply)
class_factor = np.exp(P["GAMMA_C"] * Z[C_feat]) * local_C * selection    # C, local C and selection: the selected class
if P["SEL_TRUNC"] == 1:   # NOTE (02/12/2026): truncating-like scenario, missense carries supply only
    mu_mis = d["wsites_mis"].to_numpy() * base * K * np.exp(log_supply)
    mu_trunc = d["wsites_trunc"].to_numpy() * base * K_T * np.exp(log_supply) * class_factor
else:                     # as before: selection and C on missense
    mu_mis = d["wsites_mis"].to_numpy() * base * K * np.exp(log_supply) * class_factor
    mu_trunc = d["wsites_trunc"].to_numpy() * base * K_T * np.exp(log_supply)
y_syn, y_mis, y_trunc = rng.poisson(mu_syn), rng.poisson(mu_mis), rng.poisson(mu_trunc)
y_sel, mu_sel = (y_trunc, mu_trunc) if P["SEL_TRUNC"] == 1 else (y_mis, mu_mis)   # the class carrying selection

# ------------------------------------------------ outputs ------------------------------------------------
out = pd.DataFrame({"binID": d["binID"], "cds_bp": d["cds_bp"], "mut_n_syn": y_syn, "mut_n_mis": y_mis,
                    "mut_n_trunc": y_trunc, "sites_syn": d["wsites_syn"], "sites_mis": d["wsites_mis"],
                    "sites_trunc": d["wsites_trunc"]})
for f in FEATS:
    out[f] = d[f].to_numpy()
for f, v in synth.items():
    out[f] = v
out.to_csv(f"{a.out_dir}/sim_dataset.tsv", sep="\t", index=False)
if a.dump_truth:   # NOTE (03/12/2026): per-bin truth for the oracle check; deterministic (no random draw)
    in_gene = lambda gs: np.isin(gene, gs)
    pd.DataFrame({"binID": d["binID"], "gene_unit": gene,
                  "selected_class": "truncating" if P["SEL_TRUNC"] == 1 else "missense",
                  "mu_selected": mu_sel,                                          # true expected count, selected class
                  "m_broad": np.where(in_gene(broad_drivers), P["M_BROAD"], 1.0),  # planted multipliers by component
                  "m_neg": np.where(in_gene(top_neg), P["M_NEG"], 1.0),
                  "m_rare": np.where(in_gene(rare_genes), P["M_RARE"], 1.0),
                  "m_free": np.where(in_gene(free_genes), P["M_FREE"], 1.0),
                  "c_factor": np.exp(P["GAMMA_C"] * Z[C_feat]), "local_c_factor": local_C,
                  "in_top_broad": in_gene(top_broad), "in_top_neg": in_gene(top_neg), "in_rare": in_gene(rare_genes),
                  "hotspot": hot}).to_csv(f"{a.out_dir}/bin_truth.tsv", sep="\t", index=False)

role = {f: "O" for f in O_feats}
role.update({S_broad: "S_broad", S_neg: "S_neg", C_feat: "C", "syn_S_rare": "S_rare", "syn_C_local": "C_local"})
# NOTE (02/12/2026): a role switched off in the scenario (effect 1 / gamma 0) has NO effect: truth "none (inactive ...)"
# (the feature is still drawn, so the random stream and the other roles stay the same across scenarios)
inactive = {S_neg: P["M_NEG"] == 1.0, C_feat: P["GAMMA_C"] == 0.0, "syn_C_local": P["GAMMA_LOCAL"] == 0.0,
            S_broad: P["M_BROAD"] == 1.0 or P["Q_BROAD"] == 0.0, "syn_S_rare": P["M_RARE"] == 1.0}
for f_, off in inactive.items():
    if off:
        role[f_] = f"none (inactive {role[f_]})"
if "syn_S_copy" in synth:
    role["syn_S_copy"] = "S_copy (no own effect)"
planted_z = {**Z, **{f: z_of(v) for f, v in synth.items()}}
rows = []
for f in FEATS + list(synth):
    src = "synthetic" if f in synth else "real"
    if f in role:
        rows.append(dict(feature=f, role=role[f], source=src, proxy_of=""))
        continue
    zf = z_of(out[f])
    best = ("", 0.0)
    for g, rg in role.items():
        if rg.startswith(("S_copy", "none")):
            continue
        r = abs(spearmanr(zf, planted_z[g])[0])
        if np.isfinite(r) and r > best[1]:
            best = (g, r)
    if best[1] >= PROXY_R:
        kind = {"O": "O-proxy", "S_broad": "S-proxy", "S_neg": "S-proxy", "S_rare": "S-proxy", "C": "C-proxy",
                "C_local": "C-proxy"}[role[best[0]]]
        rows.append(dict(feature=f, role=kind, source=src, proxy_of=f"{best[0]} (|r| {best[1]:.2f})"))
    else:
        rows.append(dict(feature=f, role="none", source=src, proxy_of=""))
T = pd.DataFrame(rows)
T.to_csv(f"{a.out_dir}/truth.tsv", sep="\t", index=False)

summ = dict(scenario=a.scenario, rep=a.rep, base_set=" ".join(a.base_set), overrides=" ".join(a.set), n_bins=n,
            n_genes=int(n_genes), **P,
            O_feats=",".join(O_feats), S_broad=S_broad, S_neg=S_neg, C=C_feat,
            n_broad_driver_genes=len(broad_drivers), n_neg_genes=len(top_neg), n_rare_genes=len(rare_genes),
            n_free_genes=len(free_genes), tied_share_at_cut_broad=tied_broad, tied_share_at_cut_neg=tied_neg,
            share_bins_positive_selection=float((selection > 1).mean()),
            real_syn_total=int(d["mut_n_syn"].sum()), sim_syn_total=int(y_syn.sum()),
            real_mis_total=int(d["mut_n_mis"].sum()), sim_mis_total=int(y_mis.sum()),
            real_syn_zero_share=float((d["mut_n_syn"] == 0).mean()), sim_syn_zero_share=float((y_syn == 0).mean()),
            real_syn_var_mean=float(d["mut_n_syn"].var() / d["mut_n_syn"].mean()),
            sim_syn_var_mean=float(y_syn.var() / y_syn.mean()),
            selected_class="truncating" if P["SEL_TRUNC"] == 1 else "missense",
            oe_positive_selection_bins=(float(y_sel[selection > 1].sum() / (mu_sel[selection > 1] /
                                                                          selection[selection > 1]).sum())
                                        if (selection > 1).any() else np.nan))   # no_sel: no selected bins
pd.DataFrame([summ]).to_csv(f"{a.out_dir}/world.tsv", sep="\t", index=False)
log(f"  roles: O {O_feats}, S_broad {S_broad} ({len(broad_drivers)} driver genes of {len(top_broad)} top-set genes, top {P['TOP_FRAC']:.0%}), "
    f"S_neg {S_neg} ({len(top_neg)} genes x{P['M_NEG']}; genes tied at the decile cut: broad {tied_broad:.1%}, neg "
    f"{tied_neg:.1%}), C {C_feat} (gamma {P['GAMMA_C']}), rare {len(rare_genes)} "
    f"genes x{P['M_RARE']}, free {len(free_genes)} genes x{P['M_FREE']}, local C {int(hot.sum())} bins")
log(f"  truth roles: {T['role'].value_counts().to_dict()}")
log(f"  calibration: syn total real {summ['real_syn_total']} / sim {summ['sim_syn_total']}; zero share real "
    f"{summ['real_syn_zero_share']:.3f} / sim {summ['sim_syn_zero_share']:.3f}; var/mean real "
    f"{summ['real_syn_var_mean']:.2f} / sim {summ['sim_syn_var_mean']:.2f}; positive-selection bins "
    f"{summ['share_bins_positive_selection']:.4f} (obs/exp {summ['oe_positive_selection_bins']:.2f})")
log(f"  written sim_dataset.tsv, truth.tsv, world.tsv in {a.out_dir}")
