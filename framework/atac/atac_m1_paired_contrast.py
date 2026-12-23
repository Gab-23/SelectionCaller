# BURNER (22/12/2026, Gab): paired within-sample tumour-vs-benign-epithelial contrast.
# Design: the 14 samples that carry BOTH >=50 tumour cells and >=50 benign epithelial cells in the
# SAME library. Within such a sample every technical factor (nuclei prep, Tn5, depth, lane) acts on
# both populations identically, so it cancels in the difference - no batch term is fitted.
# Per bin: d_s = log2((tumour_CPM_s + 1) / (epithelial_CPM_s + 1)) for each sample s, then a
# one-sample t-test on the 14 paired differences. BH across the 141,861 bins.
# Also computed: split-half reproducibility of the paired contrast (7 vs 7), and its agreement with
# the between-sample contrast built on the two -M1 normals (the independent check).
import os, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
from scipy import stats

PB="/hpcnfs/scratch/MS/ieo7429/pseudobulk"; OUT=f"{PB}/matrices"
MIN=50; NORMALS=["HT110B1-M1","HT384B1-M1"]
E=pd.read_csv(f"{OUT}/epithelial_counts_20kb_min{MIN}.tsv.gz",sep="\t",index_col=0)
T=pd.read_csv(f"{OUT}/tumor_counts_20kb_min{MIN}.tsv.gz",sep="\t",index_col=0)
paired=[s for s in E.columns if s in T.columns and s not in NORMALS]
print(f"paired samples: {len(paired)}\n  " + "\n  ".join(paired), flush=True)

def cpm(df, cols):
    a=df[cols].values.astype(float); t=a.sum(0,keepdims=True)
    return a/np.where(t==0,1,t)*1e6
Tp, Ep = cpm(T,paired), cpm(E,paired)
D = np.log2((Tp+1)/(Ep+1))                      # bins x 14 paired differences
print(f"\ndifference matrix: {D.shape[0]:,} bins x {D.shape[1]} samples")

mean_lfc = D.mean(1); sd = D.std(1, ddof=1)
t_stat, p = stats.ttest_1samp(D, 0.0, axis=1)
order = np.argsort(p); q = np.empty_like(p)
q[order] = np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
res = pd.DataFrame({"binID":E.index,"mean_log2FC":mean_lfc,"sd_log2FC":sd,
                    "t":t_stat,"p":p,"q_BH":q}).set_index("binID")
res.to_csv(f"{OUT}/paired_contrast_14.tsv.gz",sep="\t")
print(f"\n{'threshold':<14}{'n_bins':>10}{'pct':>9}")
for a in (0.05,0.01,0.001):
    n=int((res.q_BH<a).sum()); print(f"q < {a:<10}{n:>10,}{100*n/len(res):>8.1f}%")
up=int(((res.q_BH<0.05)&(res.mean_log2FC>0)).sum()); dn=int(((res.q_BH<0.05)&(res.mean_log2FC<0)).sum())
print(f"\nat q<0.05:  more open in tumour {up:,}   more open in benign {dn:,}")
print(f"mean |log2FC| of significant bins: {res.loc[res.q_BH<0.05,'mean_log2FC'].abs().mean():.3f}")

print("\n"+"="*72); print("SPLIT-HALF of the PAIRED contrast (7 vs 7 samples)"); print("="*72)
rng=np.random.RandomState(0); rr=[]
for _ in range(200):
    pm=rng.permutation(len(paired)); h=len(pm)//2
    rr.append(np.corrcoef(D[:,pm[:h]].mean(1), D[:,pm[h:]].mean(1))[0,1])
print(f"  Pearson: median {np.median(rr):.4f}  [{np.percentile(rr,2.5):.4f}, {np.percentile(rr,97.5):.4f}]")
print(f"  (compare: between-sample contrast with a different normal per half = 0.5522)")

print("\n"+"="*72); print("AGREEMENT with the between-sample contrast built on the -M1 normals"); print("="*72)
nor=[c for c in E.columns if c in NORMALS]
En=cpm(E,nor); tum_all=[c for c in T.columns if c not in NORMALS]
Ta=cpm(T,tum_all).mean(1)
for j,nm in enumerate(nor):
    bet=np.log2((Ta+1)/(En[:,j]+1))
    r=np.corrcoef(mean_lfc,bet)[0,1]; rs=stats.spearmanr(mean_lfc,bet).statistic
    print(f"  vs normal {nm:<14} Pearson {r:.4f}   Spearman {rs:.4f}")
bet_both=np.log2((Ta+1)/(En.mean(1)+1))
print(f"  vs both normals pooled      Pearson {np.corrcoef(mean_lfc,bet_both)[0,1]:.4f}   "
      f"Spearman {stats.spearmanr(mean_lfc,bet_both).statistic:.4f}")
print(f"\nwritten to {OUT}/paired_contrast_14.tsv.gz")
