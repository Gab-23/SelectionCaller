# BURNER (22/12/2026, Gab): write the single-cell pseudobulk counts at 100 kb in the shape
# atac_pair_events.R expects, so the SAME edgeR procedure can be run on them.
# Columns: <sample>_T (tumour nuclei) and <sample>_E (benign epithelial nuclei) for the 14 samples
# that carry >=50 of both in the SAME library. Rows: the 100 kb backbone bins that the feature
# matrix also has (27,165), so the ATAC layer lines up with the other layers.
#
# NOTE (23/12/2026, Gab: "direct to 100 kb, drop 20 kb"): atac_03/atac_04 now produce 100 kb counts,
# so the 20 kb -> 100 kb groupby that used to live here is gone. The reindex onto the feature
# matrix's binIDs stays: it is what makes the ATAC layer share the other layers' bin set, and it is
# where the 27,165 comes from (the 100 kb backbone has 28,402; the feature matrix keeps fewer).
import os, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
PB="/hpcnfs/scratch/MS/ieo7429/pseudobulk"; MAT=f"{PB}/matrices"
FM=("/hpcnfs/scratch/MS/ieo7429/SelectionCaller/data/feature_matrix/"
    "hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_bulk_BRCA_female_50_0.2"
    "_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
NORMALS=["HT110B1-M1","HT384B1-M1"]
E=pd.read_csv(f"{MAT}/epithelial_counts_100kb_min50.tsv.gz",sep="\t",index_col=0)
T=pd.read_csv(f"{MAT}/tumor_counts_100kb_min50.tsv.gz",sep="\t",index_col=0)
paired=[s for s in E.columns if s in T.columns and s not in NORMALS]
T100=T[paired]; E100=E[paired]            # already 100 kb: no aggregation
keep=pd.read_csv(FM,sep="\t",usecols=["binID","ampl.frequency","del.frequency"])
T100=T100.reindex(keep.binID).fillna(0).astype(int)
E100=E100.reindex(keep.binID).fillna(0).astype(int)
cnt=pd.concat([T100.add_suffix("_T"), E100.add_suffix("_E")],axis=1)
cnt.index.name="binID"; cnt=cnt.reset_index()
os.makedirs(f"{PB}/edger",exist_ok=True)
cnt.to_csv(f"{PB}/edger/counts_100kb.tsv",sep="\t",index=False)
libs=pd.DataFrame({"sample":[c for c in cnt.columns if c!="binID"],
                   "library_size":[int(cnt[c].sum()) for c in cnt.columns if c!="binID"]})
libs.to_csv(f"{PB}/edger/library_sizes.tsv",sep="\t",index=False)
meta=pd.DataFrame({"sample":libs["sample"],
                   "donor":[c.rsplit("_",1)[0] for c in libs["sample"]],
                   "condition":["tumor" if c.endswith("_T") else "NAT" for c in libs["sample"]]})
meta.to_csv(f"{PB}/edger/samples.tsv",sep="\t",index=False)
keep.to_csv(f"{PB}/edger/cna_freq.tsv",sep="\t",index=False)
print(f"bins {len(cnt):,}  columns {cnt.shape[1]-1}  pairs {len(paired)}")
print(f"tumour total {T100.values.sum():,}   epithelial total {E100.values.sum():,}")
print(libs.to_string(index=False))
