# Burner (18/12/2026): continuous version, NO statistical test (Gab): do genes with a larger fraction of over-predicted
# functional regions also have more NT nonvariable regions per kb of gene body?
# Gab's choices (18/12/2026): metric = per-gene fraction of functional regions with |prediction| > |observation|
# (functional model, out-of-fold); no minimum number of regions per gene; display = binned plot (deciles of the
# fraction) + scatter, Spearman rho as a number only (no p-value).
# NOTE (18/12/2026): minimum MIN_REGIONS functional regions per gene (Gab: 'be more stringent'; chose >= 10).
# Input : analyses/PRAD_METEOR/overpredicted_vs_nonvariable_NT_genes.tsv (overpredicted_vs_nonvariable_NT_PRAD.py)
# Output: analyses/PRAD_METEOR/overpredicted_vs_nonvariable_NT_continuous.pdf/.png, ..._continuous_deciles.tsv
# Run on the cluster from the project folder with the pilot env:  python - < overpredicted_vs_nonvariable_NT_continuous_PRAD.py
import numpy as np
import pandas as pd
import scipy.stats as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "analyses/PRAD_METEOR"
N_GROUPS = 10
MIN_REGIONS = 10
genes = pd.read_csv(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_genes.tsv", sep="\t")
n_before = len(genes)
genes = genes[genes["n_regions"] >= MIN_REGIONS].copy()
print(f"genes with >= {MIN_REGIONS} functional regions: {len(genes):,} of {n_before:,} ({n_before - len(genes):,} removed)")
rho = st.spearmanr(genes["fraction_overpredicted"], genes["NT_per_kb"]).statistic
print(f"genes: {len(genes):,}; Spearman rho (fraction over-predicted vs NT per kb) = {rho:.3f}")

# deciles on the rank (many genes share the same fraction, e.g. 0 or 1 for genes with few regions)
genes["decile"] = pd.qcut(genes["fraction_overpredicted"].rank(method="first"), N_GROUPS, labels=False) + 1
deciles = genes.groupby("decile").agg(
    n_genes=("gene_name", "size"),
    fraction_overpredicted_min=("fraction_overpredicted", "min"), fraction_overpredicted_max=("fraction_overpredicted", "max"),
    mean_NT_per_kb=("NT_per_kb", "mean"), median_NT_per_kb=("NT_per_kb", "median"),
    fraction_with_NT=("n_NT", lambda x: (x > 0).mean()), median_n_regions=("n_regions", "median")).reset_index()
deciles.to_csv(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_continuous_min{MIN_REGIONS}_deciles.tsv", sep="\t", index=False)
print(deciles.to_string(index=False, float_format=lambda x: "%.4g" % x))

fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
ax = axes[0]
ax.plot(deciles["decile"], deciles["mean_NT_per_kb"], "o-", color="#257de0", label="mean")
ax.plot(deciles["decile"], deciles["median_NT_per_kb"], "s--", color="#f47230", label="median")
ax.set_xticks(deciles["decile"], [f"{d}\n{lo:.2f}-{hi:.2f}" for d, lo, hi in
                                  zip(deciles["decile"], deciles["fraction_overpredicted_min"], deciles["fraction_overpredicted_max"])], fontsize=8)
ax.set_xlabel("decile of fraction of over-predicted functional regions (range below)")
ax.set_ylabel("NT nonvariable regions per kb of gene body")
ax.legend(frameon=False)
ax.set_title(f"(A) genes with >= {MIN_REGIONS} functional regions ({len(genes):,} genes, ~{len(genes) // N_GROUPS} per decile)", loc="left")

ax = axes[1]
ax.scatter(genes["fraction_overpredicted"], genes["NT_per_kb"], s=6, alpha=0.3, color="#257de0", linewidths=0)
ax.set_yscale("symlog", linthresh=0.01)
ax.set_ylim(bottom=0)
ax.set_xlabel("fraction of the gene's functional regions with |pred| > |obs|")
ax.set_ylabel("NT regions per kb (symlog; linear below 0.01)")
ax.set_title(f"(B) one point per gene; Spearman rho = {rho:.3f}", loc="left")
for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Functional model over-prediction vs NT nonvariable regions (gene-body overlap), PRAD METEOR", y=1.0)
fig.tight_layout()
for ext in ["pdf", "png"]:
    fig.savefig(f"{OUT_DIR}/overpredicted_vs_nonvariable_NT_continuous_min{MIN_REGIONS}.{ext}", dpi=110, bbox_inches="tight")
print("done")
