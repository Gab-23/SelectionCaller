# BURNER (22/12/2026, Gab): v2 of the pseudobulk matrix build.
# NOTE (22/12/2026): changes over v1, on Gab's instruction:
#   1) MIN_CELLS = 50 is now applied per sample AND per group. v1 applied no cell-count filter at
#      all, so 14 of 30 epithelial columns came from <50 cells (four from a single cell), and CPM
#      scaled those 1-cell profiles to the same column total as a 2,000-cell one.
#   2) added the control split-half that reuses the SAME normal in both halves, to separate the
#      normal-swap effect from everything else.
# Everything else is unchanged: counts = fragments (col 2), CPM per column, contrast =
# log2((tumour+1)/(normal+1)), bins = those of the masked/filtered backbone.
#
# NOTE (23/12/2026, Gab: "direct to 100 kb, drop 20 kb"): BIN is now 100000 and atac_03 writes its
# per-sample bins.tsv at that size, so nothing is aggregated here any more. Two consequences worth
# knowing: (1) no fragment is double-counted at an internal 20 kb boundary; (2) the bin set is now
# exactly the 28,402 of the 100 kb backbone. Summing 20 kb bins used to yield 28,534 100 kb bins,
# 132 of which are absent from the 100 kb backbone because blacklisting differs between resolutions.
# The .filtered.sorted and .mask.filtered.sorted variants are byte-identical at 100 kb (checked
# 23/12/2026); .mask. is kept for continuity with the 20 kb run.
import os, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")

PB  = "/hpcnfs/scratch/MS/ieo7429/pseudobulk"
BIN = 100000
BB  = (f"/hpcnfs/scratch/MS/ieo7429/SelectionCaller/resources/backbone/"
       f"hg38_binned_{BIN}_0.mask.filtered.sorted.bed")
OUT = os.path.join(PB, "matrices"); os.makedirs(OUT, exist_ok=True)
MIN_CELLS = 50
NORMALS   = ["HT110B1-M1", "HT384B1-M1"]

bb  = pd.read_csv(BB, sep="\t", header=None, usecols=[0,1,2,3], names=["chrom","start","end","binID"])
idx = pd.Index(bb.binID.values)
print(f"backbone bins: {len(idx):,}   MIN_CELLS = {MIN_CELLS}\n", flush=True)

def n_cells(sample, group):
    f = f"{PB}/barcodes/{sample}.{group}.barcodes.txt"
    return sum(1 for _ in open(f)) if os.path.exists(f) else 0

def load(group):
    cols, dropped = {}, []
    for f in sorted(os.listdir(PB)):
        if not f.endswith(f".{group}.bins.tsv"): continue
        s = f[:-len(f".{group}.bins.tsv")]
        n = n_cells(s, group)
        if n < MIN_CELLS: dropped.append((s, n)); continue
        d = pd.read_csv(f"{PB}/{f}", sep="\t", header=None, names=["binID","frag","rp"])
        cols[s] = pd.Series(d.frag.values, index=d.binID.values).reindex(idx, fill_value=0).values
    M = pd.DataFrame(cols, index=idx)
    print(f"{group}: kept {M.shape[1]} columns, dropped {len(dropped)} below {MIN_CELLS} cells")
    for s,n in sorted(dropped, key=lambda x:x[1]): print(f"    dropped  {s:<16}{n} cells")
    print(f"    total fragments kept: {M.values.sum():,}\n", flush=True)
    return M

E, T = load("epithelial"), load("tumor")
E.to_csv(f"{OUT}/epithelial_counts_{BIN//1000}kb_min{MIN_CELLS}.tsv.gz", sep="\t")
T.to_csv(f"{OUT}/tumor_counts_{BIN//1000}kb_min{MIN_CELLS}.tsv.gz", sep="\t")

tum_cols = [c for c in T.columns if c not in NORMALS]
nor_cols = [c for c in E.columns if c in NORMALS]
print(f"tumour columns: {len(tum_cols)}   normal columns: {len(nor_cols)}  {nor_cols}\n")

def cpm(M, cols):
    a = M[cols].values.astype(float); t = a.sum(0, keepdims=True)
    return a / np.where(t==0,1,t) * 1e6
Tc, Ec = cpm(T, tum_cols), cpm(E, nor_cols)
rng = np.random.RandomState(0)

def halves():
    p = rng.permutation(len(tum_cols)); h = len(p)//2
    return Tc[:,p[:h]].mean(1), Tc[:,p[h:]].mean(1)

print("="*72); print("SPLIT-HALF 1 - tumour profile only (no normal)"); print("="*72)
r = [np.corrcoef(np.log2(a+1), np.log2(b+1))[0,1] for a,b in (halves() for _ in range(100))]
print(f"  log2(CPM+1) Pearson: median {np.median(r):.4f}  [{np.percentile(r,2.5):.4f}, {np.percentile(r,97.5):.4f}]\n")

print("="*72); print("SPLIT-HALF 2 - contrast, a DIFFERENT normal in each half"); print("="*72)
n0, n1 = Ec[:,0], Ec[:,1]
r2 = []
for i in range(100):
    a,b = halves(); na,nb = (n0,n1) if i%2==0 else (n1,n0)
    r2.append(np.corrcoef(np.log2((a+1)/(na+1)), np.log2((b+1)/(nb+1)))[0,1])
print(f"  median {np.median(r2):.4f}  [{np.percentile(r2,2.5):.4f}, {np.percentile(r2,97.5):.4f}]\n")

print("="*72); print("CONTROL - contrast, the SAME normal in both halves"); print("="*72)
for j,name in enumerate(nor_cols):
    nn = Ec[:,j]
    rc = []
    for _ in range(100):
        a,b = halves()
        rc.append(np.corrcoef(np.log2((a+1)/(nn+1)), np.log2((b+1)/(nn+1)))[0,1])
    print(f"  normal = {name:<14} median {np.median(rc):.4f}  "
          f"[{np.percentile(rc,2.5):.4f}, {np.percentile(rc,97.5):.4f}]")
print("\n  (if this jumps near the split-half-1 value, the drop in split-half 2 is the normal swap)")

print("\n" + "="*72); print("SPLIT-HALF 2, by bin coverage decile"); print("="*72)
depth = Tc.mean(1) + Ec.mean(1)
dec = pd.qcut(pd.Series(depth), 10, labels=False, duplicates="drop").values
rows=[]
for d in range(int(dec.max())+1):
    m = dec==d; cs=[]
    for i in range(30):
        a,b = halves(); na,nb = (n0[m],n1[m]) if i%2==0 else (n1[m],n0[m])
        cs.append(np.corrcoef(np.log2((a[m]+1)/(na+1)), np.log2((b[m]+1)/(nb+1)))[0,1])
    rows.append({"decile":d+1,"n_bins":int(m.sum()),"median_CPM":round(float(np.median(depth[m])),2),
                 "contrast_r":round(float(np.median(cs)),4)})
df=pd.DataFrame(rows); print(df.to_string(index=False))
df.to_csv(f"{OUT}/splithalf_by_decile_min{MIN_CELLS}.tsv", sep="\t", index=False)
print(f"\nwritten to {OUT}")
