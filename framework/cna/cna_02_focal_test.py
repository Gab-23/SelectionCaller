# BURNER (14/12/2026): empirical test of focal CNA frequency per gene against the focal patient-aware null
# (core_group_test.py --patient_null 100 --fix_large_events, 20 seeds -> 2000 replicates).
# Per probed 100 kb bin and layer: p_excess = (1 + #reps >= obs) / (R + 1), p_deficit = (1 + #reps <= obs) / (R + 1).
# Genes (protein-coding, midpoint bin, step2_genes.tsv.gz) inherit their bin's p-values; BH per layer x direction.
# Outputs (in analyses/v4/BRCA/100000bp/core_group_freq_focal_test/): focal_test_genes.tsv.gz, focal_test_bins.tsv.gz
# NOTE (14/12/2026): optional 1st argument = run folder (default core_group_freq_focal_test)
import glob, sys, numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "analyses/v4/BRCA/100000bp/core_group_freq_focal_test"
seeds = sorted(glob.glob(f"{D}/seed_*/step2_patient_reps.npz"))
B = pd.read_csv(f"{D}/seed_1/step2_patient_bins.tsv.gz", sep="\t", dtype={"chr": str})
for f in seeds:   # observed must be identical across seeds
    b = pd.read_csv(f.replace("step2_patient_reps.npz", "step2_patient_bins.tsv.gz"), sep="\t", dtype={"chr": str})
    assert b.obs_focal_cna_gain.equals(B.obs_focal_cna_gain) and b.obs_focal_cna_loss.equals(B.obs_focal_cna_loss), f
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty_like(q); out[o] = np.minimum(q, 1); return out
for l in ("cna_gain", "cna_loss"):
    R = np.concatenate([np.load(f)[f"focal_{l}"].astype(np.int32) for f in seeds], axis=0)
    obs = B[f"obs_focal_{l}"].to_numpy()
    B[f"exp_{l}"] = R.mean(0); B[f"sd_{l}"] = R.std(0, ddof=1)
    B[f"p_excess_{l}"] = (1 + (R >= obs).sum(0)) / (len(R) + 1)
    B[f"p_deficit_{l}"] = (1 + (R <= obs).sum(0)) / (len(R) + 1)
    print(f"{l}: {len(seeds)} seeds, {len(R)} replicates")
B = B[B.probe_density > 0].reset_index(drop=True)
G = pd.read_csv(f"{D}/seed_1/step2_genes.tsv.gz", sep="\t", dtype={"chr": str})[["chr", "start", "end", "ensg", "gene", "cgc_A", "cgc_D", "intogen"]]
ess = set(open("resources/DepMap/essential/BRCA_Female_0.5_4").read().split())
G["essential"] = G.gene.isin(ess)
G["idx"] = (G.start + G.end) // 2 // 100_000 + 1
G = G.merge(B.drop(columns=["probe_density"]), on=["chr", "idx"], how="inner")
for l in ("cna_gain", "cna_loss"):
    G[f"obs_{l}"] = G[f"obs_focal_{l}"]
    for d in ("excess", "deficit"):
        G[f"q_{d}_{l}"] = bh(G[f"p_{d}_{l}"])
        print(f"  {l} {d}: genes with q < 0.1: {int((G[f'q_{d}_{l}'] < 0.1).sum())} of {len(G)}")
keep = ["chr", "start", "end", "idx", "ensg", "gene", "cgc_A", "cgc_D", "intogen", "essential"] + \
       [f"{c}_{l}" for l in ("cna_gain", "cna_loss") for c in ("obs", "exp", "sd", "p_excess", "q_excess", "p_deficit", "q_deficit")]
G[keep].to_csv(f"{D}/focal_test_genes.tsv.gz", sep="\t", index=False)
B.drop(columns=[c for c in B.columns if c.startswith(("exp_focal", "sd_focal", "obs_all", "exp_all", "sd_all"))]).to_csv(
    f"{D}/focal_test_bins.tsv.gz", sep="\t", index=False)
print("written", f"{D}/focal_test_genes.tsv.gz", f"{D}/focal_test_bins.tsv.gz")
