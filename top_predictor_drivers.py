#!/usr/bin/env python
"""
BURNER (03/12/2026, Gab) - channel 2 check: bin by bin, when the TOP predictor of the selection layer is an S feature,
do we fall preferentially on known drivers? If not, where do we fall?
Choices (Gab, 03/12/2026): S features = real features with p_sel_maxT < 0.05 in the finished n2000 run, WITHOUT the
shadow bar (S and both together); top predictor of a bin = column with the largest |SHAP| of the selection model
(held-out, mean over seeds; shadows included as columns, so a bin can have a shadow as top); all model bins of the
contrast; known drivers = bin overlaps an IntOGen OG / TSG of the cohort (dist.to.closest.OG / TSG == 0, as
--driver_check).
Per cohort x contrast:
  1. top-predictor groups: S feature / other real feature / shadow; per group n bins, share of driver bins (OG, TSG,
     any); enrichment of drivers among S-top bins vs the other bins (odds ratio, Fisher exact test).
  2. per S feature: same numbers for the bins where it is the top predictor, plus the sign of its SHAP there
     (raises / lowers the predicted selection).
  3. where the S-top NON-driver bins fall: distance to the closest cohort driver (OG or TSG; bins: 0-100 kb,
     100 kb-1 Mb, 1-10 Mb, > 10 Mb) vs the same distribution in the other non-driver bins; genes overlapping them
     (gene_bin_weighted_sites.tsv: genes with coding sites in the bin), with observed counts and selection multiplier;
     the 30 genes with the most S-top non-driver bins.
  4. reference: the 10 most frequent top predictors in driver bins and in non-driver bins.
NOTE (03/12/2026, Gab: restrict to bins with high selection multiplier): --top_mult_frac q keeps only the q share of
  bins with the largest out-of-fold log selection multiplier of the contrast (log_sel_multiplier of bins_shap: features
  only, the bin's own count never enters, so the restriction is not circular); every table is computed inside that
  subset (the "all bins" row and the Fisher test included). Default: all bins (as the first run).
Inputs : <run_dir>/bins_shap_<contrast>.tsv.gz (pilot_interaction_identity.py --save_shap / --shap_only, same settings
         as the n2000 run), <labels_run_dir>/<contrast>/chained_identity.tsv (n2000 labels),
         analyses/v4/<C>/20000bp/context_weighted_sites_pooled/gene_bin_weighted_sites.tsv (bin -> genes)
Outputs: <out_dir>/groups.tsv, per_S_feature.tsv, nondriver_distance.tsv, nondriver_genes.tsv, top_in_drivers.tsv
Usage  : python top_predictor_drivers.py --cohort BRCA --shap_dir <dir> --labels_dir <n2000 dir> --gene_bins <tsv>
         --out_dir <dir>
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact

p = argparse.ArgumentParser()
p.add_argument("--cohort", required=True)
p.add_argument("--shap_dir", required=True)
p.add_argument("--labels_dir", required=True)
p.add_argument("--gene_bins", required=True)
p.add_argument("--contrasts", nargs="+", default=["mut_mis", "mut_trunc"])
p.add_argument("--alpha", type=float, default=0.05)
p.add_argument("--out_dir", required=True)
p.add_argument("--top_mult_frac", type=float, default=None,
               help="NOTE (03/12/2026): keep only this share of bins with the largest selection multiplier")
a = p.parse_args()
os.makedirs(a.out_dir, exist_ok=True)

GB = pd.read_csv(a.gene_bins, sep="\t", dtype={"binID": str})
genes_of_bin = GB.groupby("binID")["gene"].apply(lambda g: ",".join(sorted(set(g))))
groups_rows, feat_rows, dist_rows, gene_rows, top_rows = [], [], [], [], []
DIST_BREAKS = [-1, 1e5, 1e6, 1e7, np.inf]
DIST_LABELS = ["0-100 kb", "100 kb-1 Mb", "1-10 Mb", "> 10 Mb"]

for contrast in a.contrasts:
    f_shap = f"{a.shap_dir}/bins_shap_{contrast}.tsv.gz"
    f_lab = f"{a.labels_dir}/{contrast}/chained_identity.tsv"
    for f in (f_shap, f_lab):
        if not os.path.exists(f):
            sys.exit(f"ERROR: {f} not found")
    B = pd.read_csv(f_shap, sep="\t", dtype={"binID": str})
    R = pd.read_csv(f_lab, sep="\t")
    real = R[~R["shadow"].astype(bool)]
    S_feats = sorted(real.loc[real["p_sel_maxT"] < a.alpha, "feature"])
    feat_cols = list(R["feature"])
    missing = [c for c in feat_cols if c not in B.columns]
    if missing:
        sys.exit(f"ERROR: {contrast}: {len(missing)} features of the labels are not SHAP columns (different run "
                 f"settings?): {missing[:5]}")
    print(f"{a.cohort} {contrast}: {len(B)} bins; S features (max-T, no shadow bar): {S_feats}", flush=True)
    # reproducibility: the SHAP run must be the model of the labels (same imp_bg / imp_sel), else stop
    f_imp = f"{a.shap_dir}/shap_only_importance.tsv"
    if os.path.exists(f_imp):
        I = pd.read_csv(f_imp, sep="\t")
        I = I[I["contrast"] == contrast].set_index("feature").reindex(R["feature"])
        rel = np.nanmax(np.abs(I["imp_sel"].to_numpy() - R["imp_sel"].to_numpy()) / np.abs(R["imp_sel"].to_numpy()))
        n_miss = int(I["imp_sel"].isna().sum())
        print(f"  check vs labels run: max relative difference of imp_sel {rel:.2e}, features missing {n_miss}", flush=True)
        if n_miss or rel > 1e-4:
            sys.exit(f"ERROR: {contrast}: the SHAP run does not reproduce the importances of {f_lab} (max relative "
                     f"difference {rel:.2e}, missing {n_miss}): check that the settings are those of the labels run")
    else:
        print(f"  WARNING: {f_imp} not found: reproducibility vs the labels run NOT checked", flush=True)

    if a.top_mult_frac is not None:   # NOTE (03/12/2026)
        if not 0 < a.top_mult_frac <= 1:
            sys.exit(f"ERROR: --top_mult_frac {a.top_mult_frac} must be in (0, 1]")
        n_all, n_drv_all = len(B), int(((B["dist.to.closest.OG"] == 0) | (B["dist.to.closest.TSG"] == 0)).sum())
        thr = B["log_sel_multiplier"].quantile(1 - a.top_mult_frac)
        B = B[B["log_sel_multiplier"] >= thr].reset_index(drop=True)
        n_drv = int(((B["dist.to.closest.OG"] == 0) | (B["dist.to.closest.TSG"] == 0)).sum())
        print(f"  --top_mult_frac {a.top_mult_frac}: kept {len(B)} of {n_all} bins (log multiplier >= {thr:.4f}, "
              f"multiplier >= {np.exp(thr):.3f}); driver bins kept {n_drv} of {n_drv_all}", flush=True)
    shap = B[feat_cols].to_numpy(float)
    top_j = np.abs(shap).argmax(axis=1)
    top = np.array(feat_cols)[top_j]
    top_sign = np.sign(shap[np.arange(len(B)), top_j])
    is_shadow = dict(zip(R["feature"], R["shadow"].astype(bool)))
    grp = np.where(np.isin(top, S_feats), "S feature",
                   np.where([is_shadow[t] for t in top], "shadow", "other real feature"))
    og = (B["dist.to.closest.OG"] == 0).to_numpy()
    tsg = (B["dist.to.closest.TSG"] == 0).to_numpy()
    drv = og | tsg
    dist_drv = np.minimum(B["dist.to.closest.OG"].fillna(np.inf), B["dist.to.closest.TSG"].fillna(np.inf)).to_numpy()

    # 1. groups
    for g in ["S feature", "other real feature", "shadow", "all bins"]:
        m = np.ones(len(B), bool) if g == "all bins" else (grp == g)
        groups_rows.append(dict(cohort=a.cohort, contrast=contrast, top_group=g, n_bins=int(m.sum()),
                                share_bins=m.mean(), n_driver_any=int((m & drv).sum()),
                                share_OG=og[m].mean() if m.any() else np.nan,
                                share_TSG=tsg[m].mean() if m.any() else np.nan,
                                share_any=drv[m].mean() if m.any() else np.nan,
                                mean_log_sel_multiplier=B.loc[m, "log_sel_multiplier"].mean() if m.any() else np.nan))
    s_top = grp == "S feature"
    if s_top.any():
        tab = [[int((s_top & drv).sum()), int((s_top & ~drv).sum())], [int((~s_top & drv).sum()), int((~s_top & ~drv).sum())]]
        odds, pval = fisher_exact(tab)
        groups_rows.append(dict(cohort=a.cohort, contrast=contrast, top_group="S-top vs rest: Fisher", n_bins=int(s_top.sum()),
                                odds_ratio_any=odds, p_fisher_any=pval))

    # 2. per S feature
    for f in S_feats:
        m = top == f
        row = dict(cohort=a.cohort, contrast=contrast, feature=f, label_maxT=real.set_index("feature").loc[f, "label_maxT"],
                   n_top_bins=int(m.sum()))
        if m.any():
            tab = [[int((m & drv).sum()), int((m & ~drv).sum())], [int((~m & drv).sum()), int((~m & ~drv).sum())]]
            odds, pval = fisher_exact(tab)
            row.update(n_driver_any=int((m & drv).sum()), share_OG=og[m].mean(), share_TSG=tsg[m].mean(),
                       share_any=drv[m].mean(), share_any_all_bins=drv.mean(), odds_ratio_any=odds, p_fisher_any=pval,
                       share_shap_positive=(top_sign[m] > 0).mean(),
                       mean_log_sel_multiplier=B.loc[m, "log_sel_multiplier"].mean())
        feat_rows.append(row)

    # 3. where the S-top non-driver bins fall
    nd = ~drv
    cat = pd.cut(dist_drv, DIST_BREAKS, labels=DIST_LABELS)
    for g, m in (("S-top non-driver", s_top & nd), ("other non-driver", ~s_top & nd)):
        vc = pd.Series(cat[m]).value_counts(normalize=True).reindex(DIST_LABELS)
        for lab in DIST_LABELS:
            dist_rows.append(dict(cohort=a.cohort, contrast=contrast, group=g, n_bins=int(m.sum()), distance=lab,
                                  share=vc[lab]))
    m = s_top & nd
    if m.any():
        G = pd.DataFrame({"binID": B.loc[m, "binID"].to_numpy(), "top": top[m], "sign": top_sign[m],
                          "observed": B.loc[m, "observed"].to_numpy(),
                          "log_sel_multiplier": B.loc[m, "log_sel_multiplier"].to_numpy(),
                          "dist_to_driver": dist_drv[m]})
        G["genes"] = G["binID"].map(genes_of_bin)
        n_nogene = int(G["genes"].isna().sum())
        if n_nogene:
            print(f"  {contrast}: {n_nogene} S-top non-driver bins have no gene in gene_bin_weighted_sites.tsv "
                  f"(kept as 'none')", flush=True)
        G["genes"] = G["genes"].fillna("none")
        E = G.assign(gene=G["genes"].str.split(",")).explode("gene")
        GS = E.groupby("gene").agg(n_bins=("binID", "nunique"), top_features=("top", lambda t: ",".join(sorted(set(t)))),
                                   observed=("observed", "sum"), mean_log_sel_multiplier=("log_sel_multiplier", "mean"),
                                   share_shap_positive=("sign", lambda v: (v > 0).mean()),
                                   min_dist_to_driver=("dist_to_driver", "min"))
        GS = GS.sort_values(["n_bins", "observed"], ascending=False).head(30).reset_index()
        GS.insert(0, "contrast", contrast); GS.insert(0, "cohort", a.cohort)
        gene_rows.append(GS)

    # 4. most frequent top predictors in driver / non-driver bins
    for g, m in (("driver bins", drv), ("non-driver bins", nd)):
        vc = pd.Series(top[m]).value_counts()
        for f, n in vc.head(10).items():
            top_rows.append(dict(cohort=a.cohort, contrast=contrast, bins=g, n_bins_group=int(m.sum()), feature=f,
                                 is_S=f in S_feats, shadow=is_shadow[f], n_top=int(n), share=n / m.sum()))

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
out = {"groups": pd.DataFrame(groups_rows), "per_S_feature": pd.DataFrame(feat_rows),
       "nondriver_distance": pd.DataFrame(dist_rows),
       "nondriver_genes": pd.concat(gene_rows) if gene_rows else pd.DataFrame(), "top_in_drivers": pd.DataFrame(top_rows)}
for name, T in out.items():
    T.to_csv(f"{a.out_dir}/{name}.tsv", sep="\t", index=False)
    print(f"\n== {name}\n{T.round(4).to_string(index=False)}", flush=True)
