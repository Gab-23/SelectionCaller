"""
BURNER (30/11/2026) - is the first axis of variation of the feature matrix "gene-dense vs gene-desert"? (Gab, 30/11/2026)
Reasoning behind it: selection on mutations acts at genes, so every candidate selection predictor correlates with gene
presence; if PC1 of the dataset IS gene density, selection predictors collapse onto the same axis as the supply that
lives there and get lost.

Two bin sets, because the answer depends on what each model sees:
  all    : every bin of the dataset (what the CNA / ATAC models see)
  coding : bins with cds_bp >= 500 (pilot_omics_background.py --min_exonic_bp default = what the mutation models see)

Features: the pilot's agnostic features (same exclusions as pilot_omics_background.py: alteration targets, length_coding*,
length_noncoding*, mut_n_*, sites_*, cds_bp, dist.to.closest.OG/TSG), with the pilot's NA rules: gene-level NA -> 0
(--gene_na_to_zero list, Gab 20/11/2026), dist* NA -> 2 Mb, features with >= 50% NA dropped (logged). Remaining NA ->
feature median (logged per feature).
PCA on RANKS (each feature rank-transformed, then standardised = PCA of the Spearman correlation matrix): features are very
skewed (distances, counts) and a PCA on raw values would be driven by a few extreme bins. Computed separately on each bin
set (ranks and PCs recomputed inside the set). PC signs are arbitrary: each PC is oriented to correlate positively with
the 1 Mb gene density reference.

Gene-presence references (Spearman with PC1-PC5 scores). cds_bp is NOT a PCA feature, so it is an independent reference;
the others are themselves features (they also appear in the loadings):
  cds_bp                     coding bp of the bin
  n_pc_genes                 num.overlapping.genes_protein_coding
  log_dist_pc_gene           log10(1 + dist.to.closest.gene_protein_coding)
  gene_density_1Mb           sum of n_pc_genes over the bin +- 25 bins (1 Mb at 20 kb) on the same chromosome
  cds_density_1Mb            same for cds_bp  (regional "gene-dense vs desert")

Inputs (hardcoded, cluster): data/feature_matrix/<dataset of the cohort> (20 kb, v4 datasets).
Outputs: analyses/v4/<C>/20000bp/pca_gene_axis/
  variance_explained.tsv  (bin_set, pc, share)
  pc_vs_gene_presence.tsv (bin_set, pc, reference, spearman)
  loadings.tsv            (bin_set, feature, PC1..PC5)
  printed summary: variance of PC1-10, correlation table, top 12 loadings of PC1-PC3 per bin set.

NOTE (30/11/2026): driver diagnostic, coding bins only (Gab: "which axis is the sponge in the coding bins?").
  Question: which axis separates driver bins from the other coding bins? The driver list is used ONLY here, as a
  diagnostic, never in the PCA. Driver bins = bins overlapping a cohort IntOGen gene (dist.to.closest.OG == 0 or
  dist.to.closest.TSG == 0, same rule as pilot_driver_window_attribution.py); groups OG, TSG, any (OG or TSG).
  Statistic per axis (PC1-PC5 + gene-presence references): AUC = P(score of a driver bin > score of a non-driver
  coding bin); 0.5 = no separation, > 0.5 = drivers higher on the axis (PCs oriented as above: + = gene-dense).
  Null: circular shift of the driver labels along the genome-ordered coding bins (N_SHIFTS shifts, at least 5% of the
  bins away), which keeps the clustering of driver bins (one gene spans several adjacent bins); p two-sided on |AUC - 0.5|.
  Extra outputs: driver_auc_coding.tsv (group, axis, n_driver_bins, auc, p_shift), scores_coding.tsv (binID, PC1-PC5,
  driver flags) for later checks.
Usage: python pca_gene_axis.py <BRCA|LUAD>
"""
import sys, os
import numpy as np, pandas as pd

DATASETS = {
    "BRCA": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11",
    "LUAD": "data/feature_matrix/hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11",
}
MIN_CDS_BP = 500
N_PCS = 5
HALF_WINDOW_BINS = 25            # +- 25 bins of 20 kb = ~1 Mb window for the regional gene density
N_SHIFTS = 1000                  # NOTE (30/11/2026): circular shifts for the driver-AUC null
SEED = 1

if len(sys.argv) != 2 or sys.argv[1] not in DATASETS:
    sys.exit(f"Usage: python pca_gene_axis.py <{'|'.join(DATASETS)}>")
cohort = sys.argv[1]
out_dir = f"analyses/v4/{cohort}/20000bp/pca_gene_axis"
os.makedirs(out_dir, exist_ok=True)

D = pd.read_csv(DATASETS[cohort], sep="\t")
print(f"{cohort}: {len(D)} bins, {D.shape[1]} columns from {DATASETS[cohort]}")
for col in ("cds_bp", "num.overlapping.genes_protein_coding", "dist.to.closest.gene_protein_coding"):
    if col not in D.columns:
        sys.exit(f"ERROR: column {col} missing from the dataset (needed as gene-presence reference)")
D["chr"] = D["binID"].str.split("_").str[0]
D["idx"] = D["binID"].str.split("_").str[1].astype(int)
D = D.sort_values(["chr", "idx"]).reset_index(drop=True)

# ---- features: same exclusions and NA rules as pilot_omics_background.py ----
ALT = [c for c in D.columns if c in ("ampl.frequency", "del.frequency", "logFC", "FDR")
       or c.startswith(("length_coding", "length_noncoding", "mut_n_"))]
EXCLUDE = set(ALT + ["dist.to.closest.OG", "dist.to.closest.TSG", "cds_bp", "binID", "chr", "idx"]
              + [c for c in D.columns if c.startswith(("sites_", "wsites_"))])
FEATS = [c for c in D.columns if c not in EXCLUDE]
GENE_LEVEL_NA_TO_ZERO = [c for c in FEATS
                         if c in ("ess_score", "haploinsufficiency_score", "complex_density", "n_complex_partners_trans",
                                  "n_PPIs_trans", "n_ohnolog_bin", "n_paralogs_bin")
                         or c.startswith(("GTEx_", "mean_n_ohnologs", "total_n_ohnologs", "mean_n_paralogs",
                                          "total_n_paralogs"))]
X_all = D[FEATS].astype(float).copy()
for c in GENE_LEVEL_NA_TO_ZERO:
    X_all[c] = X_all[c].fillna(0.0)
for c in [c for c in FEATS if c.startswith("dist")]:
    X_all[c] = X_all[c].fillna(2e6)
dropped = [c for c in FEATS if X_all[c].isna().mean() >= 0.5]
if dropped:
    print(f"features dropped (>= 50% NA): {dropped}")
FEATS = [c for c in FEATS if c not in dropped]
print(f"{len(FEATS)} features used in the PCA")

# ---- gene-presence references (cds_bp is not a feature: independent reference) ----
REF = pd.DataFrame({
    "cds_bp": D["cds_bp"].astype(float),
    "n_pc_genes": D["num.overlapping.genes_protein_coding"].astype(float),
    "log_dist_pc_gene": np.log10(1.0 + D["dist.to.closest.gene_protein_coding"].astype(float)),
})
window = 2 * HALF_WINDOW_BINS + 1
REF["gene_density_1Mb"] = (REF.n_pc_genes.fillna(0).groupby(D["chr"])
                           .transform(lambda s: s.rolling(window, center=True, min_periods=1).sum()))
REF["cds_density_1Mb"] = (REF.cds_bp.fillna(0).groupby(D["chr"])
                          .transform(lambda s: s.rolling(window, center=True, min_periods=1).sum()))
# NB the rolling window runs over consecutive ROWS of a chromosome; bins removed by the backbone (blacklist) make the
# window slightly wider than 1 Mb there. Fine for a regional density reference.


def spearman(a, b):
    """Spearman = Pearson on ranks (no scipy needed); NA pairs dropped."""
    a, b = pd.Series(np.asarray(a, float)), pd.Series(np.asarray(b, float))
    ok = a.notna() & b.notna()
    return a[ok].rank().corr(b[ok].rank())


def auc_with_shift_null(score, is_driver, rng):
    """NOTE (30/11/2026). AUC of driver vs non-driver bins (Mann-Whitney on ranks) and two-sided circular-shift p.
    Bins must be in genome order: the shift moves the labels along the genome, keeping their clustering."""
    ranks = pd.Series(score).rank().to_numpy()
    n = len(ranks)
    n1 = int(is_driver.sum())
    n0 = n - n1

    def auc(labels):
        return (ranks[labels].mean() - (n1 + 1) / 2) / n0

    observed = auc(is_driver)
    min_shift = max(1, n // 20)
    shifts = rng.integers(min_shift, n - min_shift, N_SHIFTS)
    null = np.array([auc(np.roll(is_driver, k)) for k in shifts])
    p = (1 + np.sum(np.abs(null - 0.5) >= abs(observed - 0.5))) / (1 + N_SHIFTS)
    return observed, p


def rank_pca(X):
    """Standardised ranks -> SVD. Returns scores (n x N_PCS), loadings (features x N_PCS), variance shares."""
    R = X.rank(method="average")
    R = (R - R.mean()) / R.std(ddof=0)
    constant = R.columns[R.isna().all() | (R.std(ddof=0) == 0)]
    if len(constant):
        print(f"  constant features in this bin set, left out: {list(constant)}")
        R = R.drop(columns=constant)
    U, S, Vt = np.linalg.svd(R.to_numpy(), full_matrices=False)
    share = S ** 2 / np.sum(S ** 2)
    scores = U[:, :N_PCS] * S[:N_PCS]
    loadings = pd.DataFrame(Vt[:N_PCS].T, index=R.columns, columns=[f"PC{i + 1}" for i in range(N_PCS)])
    return scores, loadings, share


var_rows, corr_rows, load_tabs = [], [], []
auc_rows = []                    # NOTE (30/11/2026): driver diagnostic
rng = np.random.default_rng(SEED)
for col in ("dist.to.closest.OG", "dist.to.closest.TSG"):
    if col not in D.columns:
        sys.exit(f"ERROR: column {col} missing from the dataset (needed to flag driver bins)")
DRIVER_FLAGS = pd.DataFrame({"OG": (D["dist.to.closest.OG"] == 0).to_numpy(),
                             "TSG": (D["dist.to.closest.TSG"] == 0).to_numpy()})
DRIVER_FLAGS["any"] = DRIVER_FLAGS.OG | DRIVER_FLAGS.TSG
BIN_SETS = {"all": np.ones(len(D), bool),
            "coding": (D["cds_bp"].fillna(0) >= MIN_CDS_BP).to_numpy()}
for set_name, keep in BIN_SETS.items():
    X = X_all.loc[keep, FEATS].copy()
    print(f"\n=== bin set '{set_name}': {int(keep.sum())} of {len(D)} bins ===")
    n_na = X.isna().sum()
    if n_na.sum():
        print(f"  remaining NA -> median: {n_na[n_na > 0].to_dict()}")
        X = X.fillna(X.median())
    scores, loadings, share = rank_pca(X)
    ref = REF.loc[keep].reset_index(drop=True)

    for i in range(N_PCS):  # orient each PC: positive with the regional gene density
        rho = spearman(scores[:, i], ref["gene_density_1Mb"])
        if rho < 0:
            scores[:, i] *= -1
            loadings.iloc[:, i] *= -1
    print("  variance explained PC1-10: " + ", ".join(f"{s:.1%}" for s in share[:10]))
    var_rows += [dict(bin_set=set_name, pc=f"PC{i + 1}", share=share[i]) for i in range(min(10, len(share)))]

    print("  Spearman of PC scores with gene-presence references:")
    tab = pd.DataFrame(index=ref.columns, columns=[f"PC{i + 1}" for i in range(N_PCS)], dtype=float)
    for i in range(N_PCS):
        for r in ref.columns:
            tab.loc[r, f"PC{i + 1}"] = spearman(scores[:, i], ref[r])
            corr_rows.append(dict(bin_set=set_name, pc=f"PC{i + 1}", reference=r, spearman=tab.loc[r, f"PC{i + 1}"]))
    print(tab.round(2).to_string().replace("\n", "\n    "))

    for i in range(3):
        pc = f"PC{i + 1}"
        top = loadings[pc].reindex(loadings[pc].abs().sort_values(ascending=False).index)[:12]
        print(f"  top loadings {pc}: " + ", ".join(f"{f} {v:+.2f}" for f, v in top.items()))
    load_tabs.append(loadings.reset_index().rename(columns={"index": "feature"}).assign(bin_set=set_name))

    # NOTE (30/11/2026): driver diagnostic on the coding bins (rows are in genome order: D was sorted by chr, idx)
    if set_name == "coding":
        flags = DRIVER_FLAGS.loc[keep].reset_index(drop=True)
        axes = {f"PC{i + 1}": scores[:, i] for i in range(N_PCS)}
        axes.update({r: ref[r].to_numpy(float) for r in ref.columns if ref[r].nunique() > 1})
        print(f"  driver bins among coding bins: OG {int(flags.OG.sum())}, TSG {int(flags.TSG.sum())}, "
              f"any {int(flags['any'].sum())} (of {len(flags)})")
        print(f"  AUC driver vs other coding bins (p: {N_SHIFTS} circular shifts of the labels):")
        for group in ("any", "OG", "TSG"):
            is_driver = flags[group].to_numpy()
            if is_driver.sum() < 10:
                print(f"    {group}: only {int(is_driver.sum())} driver bins, skipped")
                continue
            line = []
            for axis_name, values in axes.items():
                v = pd.Series(values)
                v = v.fillna(v.median()).to_numpy()   # only the references can have NA here (none expected)
                auc_value, p_value = auc_with_shift_null(v, is_driver, rng)
                auc_rows.append(dict(group=group, axis=axis_name, n_driver_bins=int(is_driver.sum()),
                                     auc=auc_value, p_shift=p_value))
                line.append(f"{axis_name} {auc_value:.2f} (p {p_value:.3f})")
            print(f"    {group}: " + ", ".join(line))
        scores_out = pd.DataFrame(scores, columns=[f"PC{i + 1}" for i in range(N_PCS)])
        scores_out.insert(0, "binID", D.loc[keep, "binID"].to_numpy())
        scores_out = pd.concat([scores_out, flags.add_prefix("driver_")], axis=1)
        scores_out.to_csv(f"{out_dir}/scores_coding.tsv", sep="\t", index=False)

pd.DataFrame(var_rows).to_csv(f"{out_dir}/variance_explained.tsv", sep="\t", index=False)
pd.DataFrame(corr_rows).to_csv(f"{out_dir}/pc_vs_gene_presence.tsv", sep="\t", index=False)
pd.concat(load_tabs).to_csv(f"{out_dir}/loadings.tsv", sep="\t", index=False)
pd.DataFrame(auc_rows).to_csv(f"{out_dir}/driver_auc_coding.tsv", sep="\t", index=False)   # NOTE (30/11/2026)
print(f"\nwritten {out_dir}/variance_explained.tsv, pc_vs_gene_presence.tsv, loadings.tsv, "
      f"driver_auc_coding.tsv, scores_coding.tsv")
