# Burner (17/12/2026): gene-set enrichment of the "functional excess" hit genes with a background MATCHED on the
# number of functional regions per gene (genes with more regions have more power in the per-gene binomial test,
# which biases the plain hypergeometric enrichment towards long, CpG-rich genes).
# Method: stratified permutation. Genes are binned by number of regions (quantile bins); the hit labels are
# shuffled only within each bin (N_PERMUTATIONS times), so every permuted hit list has exactly the same
# distribution of regions per gene as the real one. Per gene set: empirical one-sided p = (1 + #perm overlap >=
# observed) / (1 + N_PERMUTATIONS); matched expected overlap = mean permuted overlap; BH within each collection.
# Hit genes, background (all genes with functional regions) and set-size filter (10-500) are the same as in
# functional_excess_enrichment_PRAD.py.
# Inputs : analyses/PRAD_METEOR/functional_excess_gene_tests.tsv, resources/MSigDB/*.gmt, IntOGen compendium,
#          analyses/PRAD_METEOR/functional_excess_enrichment.tsv (unmatched results, for the comparison)
# Outputs: analyses/PRAD_METEOR/functional_excess_enrichment_matched.tsv, functional_excess_enrichment_matched.pdf
# Run on the cluster from the project folder with the pilot env:  python - < functional_excess_enrichment_matched_PRAD.py
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
import numpy as np
import pandas as pd
import scipy.sparse as sp
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

OUT_DIR = "analyses/PRAD_METEOR"
N_PERMUTATIONS = 100000  # NOTE (17/12/2026): 10,000 capped p at 1e-4, which limited q for GO_BP (about 3,900 sets)
BATCH = 1000
N_BINS = 20
MIN_SET, MAX_SET = 10, 500
SEED = 1
GMT_FILES = {
    "Hallmark": "resources/MSigDB/h.all.v2024.1.Hs.symbols.gmt",
    "KEGG": "resources/MSigDB/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
    "Reactome": "resources/MSigDB/c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "GO_BP": "resources/MSigDB/c5.go.bp.v2024.1.Hs.symbols.gmt",
}
SIDES = ["any", "below", "above"]
SIDE_LABELS = {"any": "outside (either side)", "below": "observed delta below predicted",
               "above": "observed delta above predicted"}
COLORS = {"any": "#555555", "below": "#257de0", "above": "#f47230"}

genes = pd.read_csv(f"{OUT_DIR}/functional_excess_gene_tests.tsv", sep="\t").reset_index(drop=True)
gene_index = {name: i for i, name in enumerate(genes["gene_name"])}
n_genes = len(genes)

# bins of number of regions per gene (quantiles; ties merged)
genes["regions_bin"] = pd.qcut(genes["n_regions"], q=N_BINS, labels=False, duplicates="drop")
bins_table = genes.groupby("regions_bin")["n_regions"].agg(["min", "max", "size"])
print(f"{len(bins_table)} bins of regions per gene:")
print(bins_table.to_string())
bin_members = [np.where(genes["regions_bin"].to_numpy() == b)[0] for b in sorted(genes["regions_bin"].unique())]

# gene sets as a sparse membership matrix (sets x genes), same filter as the unmatched analysis
intogen = pd.read_csv("resources/IntOGen/IntOGen-Drivers-20240920/Compendium_Cancer_Genes.tsv", sep="\t")
set_names, rows, cols = [], [], []
def add_set(collection, name, members):
    indexes = sorted(gene_index[g] for g in members if g in gene_index)
    if collection != "IntOGen" and not (MIN_SET <= len(indexes) <= MAX_SET):
        return
    for i in indexes:
        rows.append(len(set_names))
        cols.append(i)
    set_names.append((collection, name, len(indexes)))
for collection, path in GMT_FILES.items():
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            add_set(collection, fields[0], set(fields[2:]))
add_set("IntOGen", "PRAD_drivers", set(intogen.loc[intogen["CANCER_TYPE"] == "PRAD", "SYMBOL"]))
add_set("IntOGen", "drivers_any_cancer", set(intogen["SYMBOL"]))
membership = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(set_names), n_genes))
print(f"gene sets tested: {len(set_names):,}")

rng = np.random.default_rng(SEED)
results = []
for side in SIDES:
    hit_vector = genes[f"hit_{side}"].to_numpy()
    observed = membership @ hit_vector.astype(np.float32)
    n_greater_or_equal = np.zeros(len(set_names))
    permuted_sum = np.zeros(len(set_names))
    for start in range(0, N_PERMUTATIONS, BATCH):
        n_batch = min(BATCH, N_PERMUTATIONS - start)
        permuted_hits = np.zeros((n_genes, n_batch), dtype=np.float32)
        # shuffle the hit labels within each bin of regions per gene
        for members in bin_members:
            labels = hit_vector[members]
            for j in range(n_batch):
                permuted_hits[members, j] = rng.permutation(labels)
        permuted_overlap = membership @ permuted_hits
        n_greater_or_equal += (permuted_overlap >= observed[:, None] - 1e-9).sum(axis=1)
        permuted_sum += permuted_overlap.sum(axis=1)
    expected = permuted_sum / N_PERMUTATIONS
    p_values = (1 + n_greater_or_equal) / (1 + N_PERMUTATIONS)
    for k, (collection, name, size) in enumerate(set_names):
        results.append({"side": side, "collection": collection, "gene_set": name, "set_size_in_background": size,
                        "n_hits": int(hit_vector.sum()), "overlap": int(observed[k]), "expected_matched": expected[k],
                        "fold_enrichment_matched": observed[k] / expected[k] if expected[k] > 0 else np.nan,
                        "p_value_matched": p_values[k]})
    print(f"{side}: done")

matched = pd.DataFrame(results)
matched["q_value_matched"] = np.nan
for _, index in matched.groupby(["side", "collection"]).groups.items():
    matched.loc[index, "q_value_matched"] = multipletests(matched.loc[index, "p_value_matched"], method="fdr_bh")[1]

# side-by-side with the unmatched (hypergeometric) results
unmatched = pd.read_csv(f"{OUT_DIR}/functional_excess_enrichment.tsv", sep="\t")
unmatched = unmatched.rename(columns={"fold_enrichment": "fold_enrichment_unmatched", "p_value": "p_value_unmatched",
                                      "q_value": "q_value_unmatched", "expected": "expected_unmatched"})
matched = matched.merge(unmatched[["side", "collection", "gene_set", "expected_unmatched", "fold_enrichment_unmatched",
                                   "p_value_unmatched", "q_value_unmatched", "overlap_genes"]],
                        on=["side", "collection", "gene_set"], how="left", validate="one_to_one")
matched = matched.sort_values(["side", "collection", "p_value_matched", "p_value_unmatched"])
matched.to_csv(f"{OUT_DIR}/functional_excess_enrichment_matched.tsv", sep="\t", index=False)

print(f"minimum attainable p with {N_PERMUTATIONS} permutations: {1 / (1 + N_PERMUTATIONS):.1e}")
count = lambda column: matched[matched[column] < 0.05].groupby(["side", "collection"]).size()
summary = pd.concat([count("q_value_unmatched").rename("q<0.05 unmatched"),
                     count("q_value_matched").rename("q<0.05 matched")], axis=1).fillna(0).astype(int)
print(summary.to_string())

# figure: one page per side; per collection, the top 12 sets by matched p, with matched and unmatched fold enrichment
with PdfPages(f"{OUT_DIR}/functional_excess_enrichment_matched.pdf") as pdf:
    for side in SIDES:
        side_table = matched[matched["side"] == side]
        n_hits = int(side_table["n_hits"].iloc[0])
        collections = list(GMT_FILES) + ["IntOGen"]
        fig, axes = plt.subplots(len(collections), 1, figsize=(10, 3.2 * len(collections)))
        for ax, collection in zip(axes, collections):
            top = side_table[side_table["collection"] == collection].sort_values(
                ["p_value_matched", "p_value_unmatched"]).head(12).iloc[::-1]
            y = np.arange(len(top))
            significant = top["q_value_matched"] < 0.05
            ax.barh(y + 0.2, top["fold_enrichment_matched"], 0.38, color=np.where(significant, COLORS[side], "#c8c8c8"),
                    label="matched on regions per gene (coloured: matched q < 0.05)")
            ax.barh(y - 0.2, top["fold_enrichment_unmatched"], 0.38, color="none", edgecolor="#555555", linewidth=0.8,
                    label="unmatched (hypergeometric)")
            ax.axvline(1, color="#9c9c9c", linewidth=0.8, linestyle="--")
            labels = [f"{name[:55]}  ({o}/{s}, q matched {qm:.1g}, unmatched {qu:.1g})" for name, o, s, qm, qu in
                      zip(top["gene_set"], top["overlap"], top["set_size_in_background"], top["q_value_matched"], top["q_value_unmatched"])]
            ax.set_yticks(y, labels, fontsize=7)
            ax.set_xlabel("fold enrichment (observed / expected overlap)", fontsize=8)
            ax.set_title(f"{collection}: top sets by matched p", fontsize=9, loc="left")
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].legend(frameon=False, fontsize=7, loc="lower right")
        fig.suptitle(f"Enrichment of hit genes '{SIDE_LABELS[side]}' (n = {n_hits:,}; background {n_genes:,} genes)\n"
                     f"matched: hit labels shuffled within {len(bin_members)} bins of regions per gene, "
                     f"{N_PERMUTATIONS:,} permutations (min p {1 / (1 + N_PERMUTATIONS):.0e})", fontsize=10)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
print(f"written {OUT_DIR}/functional_excess_enrichment_matched.tsv and .pdf")
