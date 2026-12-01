"""
BURNER (30/11/2026) - do the significant predictors recapitulate the background, and do the S candidates improve the
selection picture? Feature sets chosen on one half of the genome, models evaluated on the other half (Gab, 30/11/2026).

Halves  : A = odd autosomes, B = even autosomes + X (whole chromosomes, so bins of a gene never sit in both halves).
Labels  : pilot_interaction_identity.py run on each half alone (both tests: beats shadows AND bootstrap p < alpha,
          uncorrected; column `label` of chained_identity.tsv): O / S / both / none per contrast.
Models  : two-part chained model as in the pilot (background on synonymous counts, selection on top with the background
          as offset), with different predictor sets per part.
          NOTE (01/12/2026, Gab): the 30/11 models M1 / M2 / M3 (O predictors also in the selection part) are replaced.
          The selection part is ALWAYS S only (not fitted when the half has no S: selection multiplier = 1, the chain is
          the background offset alone). Only the BACKGROUND set changes, and S is NEVER in the background:
            ALL      O + both + none   (reference: with S in the selection part, every predictor is in the chain)
            O        O
            O+both   O + both
            O+none   O + none
Training: on the labelling half. Offset of the selection part = background log-rate predicted OUT OF FOLD within the
          training half (leave one chromosome out), as in the pilot (the selection model never sees a background fitted
          on its own synonymous counts). Final background = fitted on the whole training half.
Test    : the other half (never used for labels nor training). Mean over SEEDS of the predictions.
          dev_bg_syn       deviance explained on synonymous counts by the background (vs a constant rate per site)
          dev_sel_on_top   deviance explained on the contrast counts by the selection part, over its offset
          dev_con_offset   NOTE (30/11/2026): deviance explained on the contrast (nonsynonymous) counts by the background
                           offset alone (vs a constant rate per site)
          dev_con_total    NOTE (30/11/2026): same, by the full chain (background offset + selection part)
          driver AUC / AP (over base rate) of the log selection multiplier (prediction / offset) on cohort OG / TSG
          bins (dist.to.closest.OG/TSG == 0), p by circular shift of the driver labels (N_SHIFTS) on the test bins.
          NOTE (01/12/2026): column `score` = selection_multiplier (only when S exist) or background_rate (driver AUC
          / AP of the background log-rate itself: sponge check).
Feature preprocessing: as pilot_interaction_identity.py with --gene_na_to_zero (gene-level NA -> 0, dist NA -> 2 Mb,
          eigenvectors oriented by GC per chromosome; other NA left to XGBoost); exposure = context-weighted sites.
Inputs (hardcoded, cluster): data/feature_matrix/<dataset of the cohort>,
          analyses/v4/<C>/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv,
          analyses/v4/<C>/20000bp/feature_sets_halves/labels_<A|B>/chained_identity.tsv (step 2 below).
Outputs : analyses/v4/<C>/20000bp/feature_sets_halves/{half_A.tsv, half_B.tsv} (split),
          feature_sets_eval.tsv, feature_sets_used.tsv (eval).
Usage   : 1) python feature_sets_halves.py split <BRCA|LUAD>
          2) pilot_interaction_identity.py on half_A.tsv and half_B.tsv (out_dir .../labels_A, .../labels_B)
          3) python feature_sets_halves.py eval <BRCA|LUAD> [n_jobs]
"""
import sys, os, time
import numpy as np, pandas as pd
import xgboost as xgb
from sklearn.metrics import roc_auc_score, average_precision_score

DATASETS = {
    "BRCA": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
    "LUAD": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11",
}
MIN_EXONIC_BP = 500
SEEDS = [1, 2, 3]
N_TREES = 300
XGB_PARAMS = dict(max_depth=5, eta=0.05, subsample=0.8, colsample_bytree=0.8, min_child_weight=10, tree_method="hist",
                  objective="count:poisson")   # same as pilot_interaction_identity.py
N_SHIFTS = 1000
CONTRASTS = {"mut_mis": ("mut_n_mis", "wsites_mis"), "mut_trunc": ("mut_n_trunc", "wsites_trunc")}
SYN = ("mut_n_syn", "wsites_syn")

if len(sys.argv) < 3 or sys.argv[1] not in ("split", "eval") or sys.argv[2] not in DATASETS:
    sys.exit("Usage: python feature_sets_halves.py <split|eval> <BRCA|LUAD> [n_jobs]")
mode, cohort = sys.argv[1], sys.argv[2]
n_jobs = int(sys.argv[3]) if len(sys.argv) > 3 else int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
out_dir = f"analyses/v4/{cohort}/20000bp/feature_sets_halves"
os.makedirs(out_dir, exist_ok=True)
t0 = time.time()
def log(msg): print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)
def half_of(ch): return "A" if (ch.isdigit() and int(ch) % 2 == 1) else "B"   # odd autosomes = A; even + X = B

D = pd.read_csv(DATASETS[cohort], sep="\t")
D["chr"] = D["binID"].str.split("_").str[0]
if mode == "split":
    D["half"] = D["chr"].map(half_of)
    coding = D["cds_bp"].fillna(0) >= MIN_EXONIC_BP
    drivers = (D["dist.to.closest.OG"] == 0) | (D["dist.to.closest.TSG"] == 0)
    for h in ("A", "B"):
        sub = D[D["half"] == h].drop(columns=["chr", "half"])
        sub.to_csv(f"{out_dir}/half_{h}.tsv", sep="\t", index=False)
        log(f"half {h}: chromosomes {sorted(D.loc[D['half'] == h, 'chr'].unique(), key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0))}; "
            f"{len(sub)} bins, {int((coding & (D['half'] == h)).sum())} coding, "
            f"{int((coding & drivers & (D['half'] == h)).sum())} coding driver bins -> {out_dir}/half_{h}.tsv")
    sys.exit(0)

# ============================ eval: features as in the pilot (--gene_na_to_zero) ============================
W = pd.read_csv(f"analyses/v4/{cohort}/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv", sep="\t",
                dtype={"binID": str})
D = D.merge(W[["binID", "wsites_syn", "wsites_mis", "wsites_trunc"]], on="binID", how="left")
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
chrom_order = lambda v: int(v) if str(v).isdigit() else 100 + ord(str(v)[0])
D = D.sort_values(["chr", "idx"], key=lambda s: s.map(chrom_order) if s.name == "chr" else s).reset_index(drop=True)
gene_level = [c for c in D.columns
              if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                       "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
              or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs", "total_n_paralogs"))]
for c in gene_level:
    D[c] = D[c].fillna(0)
for c in [c for c in D.columns if c.startswith("dist") and c not in ("dist.to.closest.OG", "dist.to.closest.TSG")]:
    D[c] = D[c].fillna(2e6)
eig = [c for c in D.columns if c.startswith("eigen_")]
for ch, rows in D.groupby("chr").groups.items():   # same orientation rule as the pilot
    for c in eig:
        r = D.loc[rows, c].corr(D.loc[rows, "GC_content"], method="spearman")
        if pd.notna(r) and r < 0:
            D.loc[rows, c] = -D.loc[rows, c]
D["half"] = D["chr"].map(half_of)


def fit(X, y, log_offset, seed):
    return xgb.train(dict(XGB_PARAMS, nthread=n_jobs, seed=seed), xgb.DMatrix(X, label=y, base_margin=log_offset),
                     num_boost_round=N_TREES)


def margin(booster, X, base):
    return booster.predict(xgb.DMatrix(X, base_margin=base), output_margin=True)


def deviance(y, mu):
    mu = np.clip(mu, 1e-12, None)
    return 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0.0) - (y - mu))


def driver_metrics(score, flags, rng):
    out = {}
    n = len(score)
    shifts = rng.integers(max(1, n // 20), n - max(1, n // 20), N_SHIFTS)
    for g, f in flags.items():
        y = f.astype(int)
        if y.sum() < 10:
            out[g] = dict(n_driver_bins=int(y.sum()), auc=np.nan, ap_over_base=np.nan, p_shift=np.nan)
            continue
        auc = roc_auc_score(y, score)
        null = np.array([roc_auc_score(np.roll(y, k), score) for k in shifts])
        out[g] = dict(n_driver_bins=int(y.sum()), auc=auc, ap_over_base=average_precision_score(y, score) / y.mean(),
                      p_shift=(1 + np.sum(np.abs(null - 0.5) >= abs(auc - 0.5))) / (1 + N_SHIFTS))
    return out


rows, used_rows = [], []
for train_h, test_h in (("A", "B"), ("B", "A")):
    lab_file = f"{out_dir}/labels_{train_h}/chained_identity.tsv"
    if not os.path.exists(lab_file):
        sys.exit(f"ERROR: {lab_file} missing: run pilot_interaction_identity.py on {out_dir}/half_{train_h}.tsv first")
    LAB = pd.read_csv(lab_file, sep="\t")
    LAB = LAB[~LAB["shadow"].astype(bool)]
    for contrast, (con_count, con_sites) in CONTRASTS.items():
        L = LAB[LAB["contrast"] == contrast].set_index("feature")["label"]
        if L.empty:
            sys.exit(f"ERROR: no labels for {contrast} in {lab_file}")
        missing = [f for f in L.index if f not in D.columns]
        if missing:
            sys.exit(f"ERROR: labelled features not in the dataset: {missing}")
        sets = {k: list(L.index[L == k]) for k in ("O", "S", "both", "none")}
        # NOTE (01/12/2026, Gab): M1/M2/M3 replaced. The selection part is ALWAYS S only; the sets below change the
        # BACKGROUND only, and S is NEVER in the background. Reference ALL = every predictor used somewhere in the chain
        # (background O + both + none, selection S). Without S predictors the selection part is not fitted (selection
        # multiplier = 1: background offset only).
        bg_sets = {"ALL": sets["O"] + sets["both"] + sets["none"],
                   "O": sets["O"],
                   "O+both": sets["O"] + sets["both"],
                   "O+none": sets["O"] + sets["none"]}
        MODELS = {name: (feats, sets["S"]) for name, feats in bg_sets.items()}
        log(f"train {train_h} -> test {test_h}, {contrast}: O {len(sets['O'])}, S {len(sets['S'])} {sets['S']}, "
            f"both {len(sets['both'])} {sets['both']}, none {len(sets['none'])}")
        keep = ((D["cds_bp"].fillna(0) >= MIN_EXONIC_BP) & (D[SYN[1]] > 0) & (D[con_sites] > 0)
                & D[SYN[0]].notna() & D[con_count].notna())
        tr = D[keep & (D["half"] == train_h)].reset_index(drop=True)
        te = D[keep & (D["half"] == test_h)].reset_index(drop=True)
        flags_te = {"OG": (te["dist.to.closest.OG"] == 0).to_numpy(), "TSG": (te["dist.to.closest.TSG"] == 0).to_numpy()}
        flags_te["any"] = flags_te["OG"] | flags_te["TSG"]
        y_syn_tr, s_syn_tr = tr[SYN[0]].to_numpy(float), tr[SYN[1]].to_numpy(float)
        y_con_tr, s_con_tr = tr[con_count].to_numpy(float), tr[con_sites].to_numpy(float)
        y_syn_te, s_syn_te = te[SYN[0]].to_numpy(float), te[SYN[1]].to_numpy(float)
        y_con_te, s_con_te = te[con_count].to_numpy(float), te[con_sites].to_numpy(float)
        syn_mean = np.log(y_syn_tr.sum() / s_syn_tr.sum())
        chroms_tr = tr["chr"].to_numpy()
        for model, (bg_feats, sel_feats) in MODELS.items():
            used_rows.append(dict(train=train_h, contrast=contrast, model=model, part="background",
                                  n=len(bg_feats), features=",".join(bg_feats)))
            used_rows.append(dict(train=train_h, contrast=contrast, model=model, part="selection",
                                  n=len(sel_feats), features=",".join(sel_feats)))
            # NOTE (01/12/2026): an empty selection set no longer skips the model (background-only chain); an empty
            # background set still does (e.g. the S-only background when there are no S predictors)
            if not bg_feats:
                log(f"  {model}: empty background set (selection {len(sel_feats)}): skipped")
                continue
            Xb_tr, Xb_te = tr[bg_feats].to_numpy(float), te[bg_feats].to_numpy(float)
            if sel_feats:
                Xs_tr, Xs_te = tr[sel_feats].to_numpy(float), te[sel_feats].to_numpy(float)
            bg_te_sum, logmult_te_sum, pred_con_sum, off_con_sum = 0.0, 0.0, 0.0, 0.0
            for seed in SEEDS:
                # out-of-fold background on the training half (leave one chromosome out) -> offsets of the selection part
                bg_oof = np.full(len(tr), np.nan)
                for ch in np.unique(chroms_tr):
                    m = chroms_tr == ch
                    b = fit(Xb_tr[~m], y_syn_tr[~m], np.log(s_syn_tr[~m]) + syn_mean, seed)
                    bg_oof[m] = margin(b, Xb_tr[m], np.full(m.sum(), syn_mean))
                b_all = fit(Xb_tr, y_syn_tr, np.log(s_syn_tr) + syn_mean, seed)
                bg_te = margin(b_all, Xb_te, np.full(len(te), syn_mean))         # log rate per site on the test half
                # selection part: class scale on top of the background, then the model with the offset
                scale = np.log(y_con_tr.sum() / (s_con_tr * np.exp(bg_oof)).sum())
                off_tr = np.log(s_con_tr) + bg_oof + scale
                off_te = np.log(s_con_te) + bg_te + scale
                if sel_feats:
                    sel = fit(Xs_tr, y_con_tr, off_tr, seed)
                    pred_te = sel.predict(xgb.DMatrix(Xs_te, base_margin=off_te))
                else:
                    pred_te = np.exp(off_te)    # NOTE (01/12/2026): no S predictors -> prediction = background offset
                bg_te_sum += bg_te
                logmult_te_sum += np.log(pred_te) - off_te
                pred_con_sum += pred_te
                off_con_sum += np.exp(off_te)
            k = len(SEEDS)
            bg_te, logmult_te = bg_te_sum / k, logmult_te_sum / k
            pred_con, off_con = pred_con_sum / k, off_con_sum / k
            const_syn = s_syn_te * y_syn_te.sum() / s_syn_te.sum()
            dev_bg = 1 - deviance(y_syn_te, s_syn_te * np.exp(bg_te)) / deviance(y_syn_te, const_syn)
            dev_sel = 1 - deviance(y_con_te, pred_con) / deviance(y_con_te, off_con)
            # NOTE (30/11/2026): nonsynonymous deviance explained vs a constant rate per site (Gab)
            const_con = s_con_te * y_con_te.sum() / s_con_te.sum()
            dev_con_offset = 1 - deviance(y_con_te, off_con) / deviance(y_con_te, const_con)
            dev_con_total = 1 - deviance(y_con_te, pred_con) / deviance(y_con_te, const_con)
            # NOTE (01/12/2026): driver metrics for two scores (column `score`): the selection multiplier (only when the
            # selection part is fitted; otherwise it is constant) and the background log-rate itself (is the
            # synonymous background driver-like? = sponge check)
            if not sel_feats:
                dev_sel = np.nan
            scores = {"background_rate": bg_te}
            if sel_feats:
                scores["selection_multiplier"] = logmult_te
            for score_name, score in scores.items():
                dm = driver_metrics(score, flags_te, np.random.default_rng(1))
                for g, v in dm.items():
                    rows.append(dict(cohort=cohort, train=train_h, test=test_h, contrast=contrast, model=model,
                                     n_bg=len(bg_feats), n_sel=len(sel_feats), n_test_bins=len(te),
                                     dev_bg_syn=dev_bg, dev_sel_on_top=dev_sel, dev_con_offset=dev_con_offset,
                                     dev_con_total=dev_con_total, score=score_name, group=g, **v))
                log(f"  {model} (bg {len(bg_feats)}, sel {len(sel_feats)}): test dev_bg_syn {dev_bg:.4f}, dev_sel_on_top "
                    f"{dev_sel:.4f}, dev_con_total {dev_con_total:.4f}; {score_name} driver AUC any {dm['any']['auc']:.3f} "
                    f"(p {dm['any']['p_shift']:.3f}, AP {dm['any']['ap_over_base']:.1f}x), OG {dm['OG']['auc']:.3f}, "
                    f"TSG {dm['TSG']['auc']:.3f}")
pd.DataFrame(rows).to_csv(f"{out_dir}/feature_sets_eval.tsv", sep="\t", index=False)
pd.DataFrame(used_rows).to_csv(f"{out_dir}/feature_sets_used.tsv", sep="\t", index=False)
log(f"written {out_dir}/feature_sets_eval.tsv, feature_sets_used.tsv")
