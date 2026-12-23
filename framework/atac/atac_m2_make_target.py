# BURNER (22/12/2026, Gab): build the single-cell ATAC target at 100 kb, in the format the dataset
# pipeline already expects for DARs: two columns, binID and logFC, tab-separated, with header.
# logFC = the paired within-sample contrast: mean over the 14 samples that carry both >=50 tumour
# and >=50 benign epithelial nuclei in the SAME library, of log2((tumour_CPM+1)/(epithelial_CPM+1)).
# Counts are n_fragments (each fragment once, Signac convention), NOT the read-pair weighted column.
# 100 kb bins are formed by summing the 20 kb bins (counts are additive); see the caveat about the
# pipeline's own 100 kb backbone in the report.
import os, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
from scipy import stats
OUT="/hpcnfs/scratch/MS/ieo7429/pseudobulk/matrices"; MIN=50; NORMALS=["HT110B1-M1","HT384B1-M1"]; K=5
E=pd.read_csv(f"{OUT}/epithelial_counts_20kb_min{MIN}.tsv.gz",sep="\t",index_col=0)
T=pd.read_csv(f"{OUT}/tumor_counts_20kb_min{MIN}.tsv.gz",sep="\t",index_col=0)
paired=[s for s in E.columns if s in T.columns and s not in NORMALS]
chrom=[b.rsplit("_",1)[0] for b in E.index]; fine=[int(b.rsplit("_",1)[1]) for b in E.index]
key=pd.Index([f"{c}_{(i-1)//K+1}" for c,i in zip(chrom,fine)])
Tk=T[paired].groupby(key).sum(); Ek=E[paired].groupby(key).sum()
a=Tk.values.astype(float); b=Ek.values.astype(float)
a=a/a.sum(0,keepdims=True)*1e6; b=b/b.sum(0,keepdims=True)*1e6
D=np.log2((a+1)/(b+1))
t,p=stats.ttest_1samp(D,0.0,axis=1)
ok=~np.isnan(p); pv=p[ok]; m=len(pv); o=np.argsort(pv); q=np.empty(m)
q[o]=np.clip(np.minimum.accumulate((pv[o]*m/np.arange(1,m+1))[::-1])[::-1],0,1)
Q=np.full(len(p),np.nan); Q[ok]=q
tgt=pd.DataFrame({"binID":Tk.index,"logFC":D.mean(1)})
tgt.to_csv(f"{OUT}/atac_target_single_cell_100kb.tsv",sep="\t",index=False)
full=pd.DataFrame({"binID":Tk.index,"logFC":D.mean(1),"sd":D.std(1,ddof=1),"t":t,"p":p,"q_BH":Q,
                   "n_samples":len(paired)})
full.to_csv(f"{OUT}/atac_target_single_cell_100kb_full.tsv.gz",sep="\t",index=False)
print(f"bins {len(tgt):,}   samples {len(paired)}")
print(f"logFC: mean {tgt.logFC.mean():+.4f}  median {tgt.logFC.median():+.4f}  "
      f"sd {tgt.logFC.std():.4f}  range [{tgt.logFC.min():.2f}, {tgt.logFC.max():.2f}]")
print(f"NA logFC: {int(tgt.logFC.isna().sum())}")
print(f"significant q<0.05: {int((full.q_BH<0.05).sum()):,}  "
      f"(up {int(((full.q_BH<0.05)&(full.logFC>0)).sum()):,} / down {int(((full.q_BH<0.05)&(full.logFC<0)).sum()):,})")
print(f"\nchromosomes: {len(set(x.rsplit('_',1)[0] for x in tgt.binID))}  "
      f"chrX present: {'X' in set(x.rsplit('_',1)[0] for x in tgt.binID)}")
print("\nhead of the target file:")
print(tgt.head(4).to_string(index=False))
print(f"\nwritten: {OUT}/atac_target_single_cell_100kb.tsv")
