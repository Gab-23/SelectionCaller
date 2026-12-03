#!/usr/bin/env python
"""
BURNER (03/12/2026, Gab) - ORACLE check of the semi-synthetic simulation study: is the planted feature-level signal
detectable AT ALL? For every world, the ideal test of each planted feature is fitted with the TRUE expected count:
  counts of the selected class ~ Poisson, offset = log(true expected count / that feature's own planted multiplier)
  (= everything the world contains except this feature's effect: supply, unexplained noise, the other planted features),
  predictor = the feature; likelihood-ratio test against the offset-only model (both with a free intercept).
Two predictor forms (fixed before any result):
  linear     the rank-normal score of the feature (as the generator uses it), NA -> 0
  true_form  the feature's true planted form: indicator of its top set (S_broad: its top TOP_FRAC genes; S_neg: its top
             decile; S_rare / local C: the genes / bins where it is > 0); for C the linear score (its true form)
If the oracle cannot detect a planted feature, no feature-level test can (the signal is not there at that effect size);
if it can and the pilot's S test cannot, the loss is in the method.
Sanity check (false positives): 5 "none" features per world (drawn with a fixed seed), offset = log(true expected
count), both forms (true_form = top-decile indicator of the gene-unit mean): expected ~5% of p < 0.05.
The world is regenerated with sim_semisynthetic_dataset.py --dump_truth (deterministic: identical to the stored one,
checked here against the stored sim_dataset.tsv, else the world is skipped with an error line) into a temporary folder.
Inputs : <world_dir>/{world.tsv, truth.tsv, sim_dataset.tsv}; the real matrix and exposure of the cohort (as the study)
Output : <world_dir>/oracle.tsv (feature, role, form, n_par, lr_stat, p, coef, n_features_world)
Usage  : python sim_oracle_check.py --world_dirs <dir> [<dir> ...] --dataset <real matrix> --exposure_file <wsites>
"""
import argparse, os, subprocess, sys, tempfile
import numpy as np, pandas as pd
from scipy.stats import norm, chi2
import statsmodels.api as sm

p_ = argparse.ArgumentParser()
p_.add_argument("--world_dirs", nargs="+", required=True)
p_.add_argument("--dataset", required=True)
p_.add_argument("--exposure_file", required=True)
a = p_.parse_args()


def z_of(x):   # rank-normal score, as in the generator
    x = pd.Series(x)
    r = x.rank(pct=True, method="average")
    return pd.Series(norm.ppf(np.clip(r * len(x) / (len(x) + 1), 1e-6, 1 - 1e-6)), index=x.index).fillna(0.0).to_numpy()


def lrt(y, log_offset, X):
    """Poisson GLM with offset: intercept only vs intercept + X; returns LR statistic, p, first coefficient."""
    ones = np.ones((len(y), 1))
    m0 = sm.GLM(y, ones, family=sm.families.Poisson(), offset=log_offset).fit()
    X1 = np.column_stack([ones, X])
    m1 = sm.GLM(y, X1, family=sm.families.Poisson(), offset=log_offset).fit()
    stat = max(0.0, 2 * (m1.llf - m0.llf))
    return stat, chi2.sf(stat, X1.shape[1] - 1), float(m1.params[1])


for w in a.world_dirs:
    W = pd.read_csv(f"{w}/world.tsv", sep="\t").iloc[0]
    T = pd.read_csv(f"{w}/truth.tsv", sep="\t").set_index("feature")
    D = pd.read_csv(f"{w}/sim_dataset.tsv", sep="\t")
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [sys.executable, "sim_semisynthetic_dataset.py", "--dataset", a.dataset, "--exposure_file", a.exposure_file,
               "--scenario", str(W["scenario"]), "--rep", str(int(W["rep"])), "--out_dir", tmp, "--dump_truth"]
        for kv in str(W.get("base_set", "") if pd.notna(W.get("base_set", "")) else "").split():
            if kv != "--base_set":
                cmd += ["--base_set", kv]
        for kv in str(W.get("overrides", "") if pd.notna(W.get("overrides", "")) else "").split():
            cmd += ["--set", kv]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"ERROR {w}: regeneration failed:\n{res.stderr[-800:]}", flush=True); continue
        D2 = pd.read_csv(f"{tmp}/sim_dataset.tsv", sep="\t")
        if not D2.equals(D):
            print(f"ERROR {w}: regenerated world differs from the stored sim_dataset.tsv: skipped", flush=True); continue
        B = pd.read_csv(f"{tmp}/bin_truth.tsv", sep="\t")
    cls = "trunc" if B["selected_class"].iloc[0] == "truncating" else "mis"
    y = D[f"mut_n_{cls}"].to_numpy(float)
    log_mu = np.log(B["mu_selected"].to_numpy())
    gene = B["gene_unit"].to_numpy()
    n_feat = int((~T.index.str.startswith("shadow_")).sum())
    rows = []
    comp = {"S_broad": "m_broad", "S_neg": "m_neg", "S_rare": "m_rare", "C": "c_factor", "C_local": "local_c_factor"}
    form_ind = {"S_broad": "in_top_broad", "S_neg": "in_top_neg", "S_rare": "in_rare", "C_local": "hotspot"}
    for f, role in T["role"].items():
        if role not in comp:
            continue
        off = log_mu - np.log(B[comp[role]].to_numpy())
        zf = z_of(D[f])
        forms = {"linear": zf, "true_form": B[form_ind[role]].astype(float).to_numpy() if role in form_ind else zf}
        for form, x in forms.items():
            stat, pval, coef = lrt(y, off, x)
            rows.append(dict(feature=f, role=role, form=form, lr_stat=stat, p=pval, coef=coef, n_features_world=n_feat))
    rng = np.random.default_rng(int(W["rep"]))
    none_feats = [f for f in T.index[T["role"] == "none"] if f in D.columns]
    for f in rng.choice(none_feats, size=min(5, len(none_feats)), replace=False):
        zf = z_of(D[f])
        gm = pd.Series(zf).groupby(gene).transform("mean").to_numpy()
        for form, x in (("linear", zf), ("true_form", (gm >= np.quantile(gm, 0.9)).astype(float))):
            stat, pval, coef = lrt(y, log_mu, x)
            rows.append(dict(feature=f, role="none (sanity)", form=form, lr_stat=stat, p=pval, coef=coef,
                             n_features_world=n_feat))
    pd.DataFrame(rows).to_csv(f"{w}/oracle.tsv", sep="\t", index=False)
    print(f"{w}: oracle done ({len(rows)} tests)", flush=True)
