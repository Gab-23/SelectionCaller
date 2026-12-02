#!/usr/bin/env python
"""
BURNER (02/12/2026, Gab) - simulated feature matrix with PLANTED predictor roles, in the format read by
pilot_interaction_identity.py, to check whether the S test (max of shadows + parametric-bootstrap null) recovers the
true roles, and how its labels compare with the raw ranking of the selection model with all features.

Planted roles (choices fixed here before any run)
  O1, O2, O3  supply of ALL classes (smooth along the chromosome)                         truth: O
  O1b         O1 + noise, no own effect                                                    truth: O (collinear proxy)
  G           gene-class score (pLI-like, one value per gene, 0 outside genes); genes with G > 0.9 are drivers
              with probability Q_TIED (missense x M_TIED): selection, but broad (most high-G genes are not drivers)
                                                                                           truth: S (broad, proxy-like)
  L           rare specific score: > 0 only in N_L_GENES genes, ALL drivers (missense x M_L)  truth: S (rare, specific)
  C           missense-specific supply (x exp(GAMMA_C C) on missense only), NOT selection   truth: nonsyn supply
  N1..N5      smooth noise                                                                 truth: none
  free drivers: random genes (prob Q_FREE), missense x M_FREE, no feature carries them (truth: no feature)
  truncating counts: supply only (no selection, no C) - not tested here (run with --contrasts mut_mis)
Columns written (pilot format): binID (<chr>_<idx>), cds_bp, mut_n_syn, mut_n_mis, mut_n_trunc, sites_syn,
  sites_mis, sites_trunc, dist.to.closest.OG (= 1e6, no OG), dist.to.closest.TSG (= 0 in every driver bin, for
  --driver_check), the features.
Outputs: <out>/sim_dataset.tsv, <out>/truth.tsv (feature, truth), <out>/driver_bins.tsv (binID, driver type)
Usage: python sim_planted_roles_dataset.py --out_dir <dir> [--base 0.01 --seed 1]
"""
import argparse, os
import numpy as np, pandas as pd

p_ = argparse.ArgumentParser()
p_.add_argument("--out_dir", required=True)
p_.add_argument("--n_chrom", type=int, default=10)
p_.add_argument("--bins_per_chrom", type=int, default=2000)
p_.add_argument("--base", type=float, default=0.01, help="synonymous rate per site (sparsity)")
p_.add_argument("--seed", type=int, default=1)
a = p_.parse_args()
os.makedirs(a.out_dir, exist_ok=True)
rng = np.random.default_rng(a.seed)

GENE_FRAC, K_CLASS = 0.15, 2.5
B_O1, B_O2, B_O3, GAMMA_C = 0.5, 0.4, 0.3, 0.3
Q_TIED, M_TIED, N_L_GENES, M_L, Q_FREE, M_FREE = 0.3, 4.0, 20, 4.0, 0.01, 4.0
TRUTH = {"O1": "O", "O2": "O", "O3": "O", "O1b": "O (collinear proxy)", "G": "S (broad)", "L": "S (rare)",
         "C": "nonsyn supply", **{f"N{i}": "none" for i in range(1, 6)}}
n = a.n_chrom * a.bins_per_chrom
chrom = np.repeat(np.arange(1, a.n_chrom + 1), a.bins_per_chrom)
idx = np.tile(np.arange(a.bins_per_chrom), a.n_chrom)


def smooth(k=25):
    x = np.convolve(rng.normal(size=n + k), np.ones(k) / k, mode="same")[:n]
    return (x - x.mean()) / x.std()


D = pd.DataFrame({"binID": [f"{c}_{i}" for c, i in zip(chrom, idx)]})
D["O1"], D["O2"], D["O3"] = smooth(), smooth(), smooth()
D["O1b"] = D["O1"] + 0.5 * rng.normal(size=n)
D["C"] = smooth()
for i in range(1, 6):
    D[f"N{i}"] = smooth()
gene = np.full(n, -1)
gid, pos = 0, 0
while True:
    pos += rng.integers(1, int(2 / GENE_FRAC * 3))
    length = rng.integers(1, 6)
    if pos + length > n:
        break
    gene[pos:pos + length] = gid
    gid, pos = gid + 1, pos + length
n_genes = gid
genic = gene >= 0
G_gene = rng.beta(0.6, 0.6, n_genes)
D["G"] = np.where(genic, G_gene[np.clip(gene, 0, None)], 0.0)
tied_genes = np.where((G_gene > 0.9) & (rng.random(n_genes) < Q_TIED))[0]
pool = np.setdiff1d(np.arange(n_genes), tied_genes)
L_genes = rng.choice(pool, N_L_GENES, replace=False)
L_gene_val = np.zeros(n_genes); L_gene_val[L_genes] = rng.uniform(0.5, 1.0, N_L_GENES)
D["L"] = np.where(genic, L_gene_val[np.clip(gene, 0, None)], 0.0)
pool = np.setdiff1d(pool, L_genes)
free_genes = pool[rng.random(len(pool)) < Q_FREE]
in_set = lambda gs: genic & np.isin(gene, gs)
tied, Lbin, free = in_set(tied_genes), in_set(L_genes), in_set(free_genes)
selection = np.where(tied, M_TIED, np.where(Lbin, M_L, np.where(free, M_FREE, 1.0)))
log_supply = B_O1 * D["O1"] + B_O2 * D["O2"] + B_O3 * D["O3"]
s_syn = rng.uniform(30, 90, n)
s_mis = s_syn * rng.uniform(2.0, 3.0, n)
s_trunc = s_syn * rng.uniform(0.15, 0.3, n)
D["cds_bp"] = 1000
D["sites_syn"], D["sites_mis"], D["sites_trunc"] = s_syn, s_mis, s_trunc
D["mut_n_syn"] = rng.poisson(s_syn * a.base * np.exp(log_supply))
D["mut_n_mis"] = rng.poisson(s_mis * a.base * K_CLASS * np.exp(log_supply + GAMMA_C * D["C"]) * selection)
D["mut_n_trunc"] = rng.poisson(s_trunc * a.base * K_CLASS * np.exp(log_supply))
D["dist.to.closest.OG"] = 1e6
D["dist.to.closest.TSG"] = np.where(tied | Lbin | free, 0.0, 1e6)
cols = ["binID", "cds_bp", "mut_n_syn", "mut_n_mis", "mut_n_trunc", "sites_syn", "sites_mis", "sites_trunc",
        "dist.to.closest.OG", "dist.to.closest.TSG"] + list(TRUTH)
D[cols].to_csv(f"{a.out_dir}/sim_dataset.tsv", sep="\t", index=False)
pd.DataFrame({"feature": list(TRUTH), "truth": list(TRUTH.values())}).to_csv(f"{a.out_dir}/truth.tsv", sep="\t",
                                                                           index=False)
pd.DataFrame({"binID": D["binID"], "driver_type": np.where(tied, "tied_G", np.where(Lbin, "rare_L",
                                                                                  np.where(free, "free", "none")))}
             ).to_csv(f"{a.out_dir}/driver_bins.tsv", sep="\t", index=False)
print(f"{n} bins, {n_genes} genes; driver bins: tied (G) {int(tied.sum())} in {len(tied_genes)} genes, rare (L) "
      f"{int(Lbin.sum())} in {N_L_GENES} genes, free {int(free.sum())} in {len(free_genes)} genes; high-G (> 0.9) "
      f"bins that are NOT drivers {int(((D['G'] > 0.9) & ~tied).sum())}; totals syn {D['mut_n_syn'].sum()}, "
      f"mis {D['mut_n_mis'].sum()}")
