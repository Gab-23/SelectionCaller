# BURNER (22/12/2026, Gab): regress the TCGA CNA frequencies out of the single-cell ATAC target,
# then write a feature-matrix copy carrying the corrected logFC.
#   corrected_logFC = residual of  logFC ~ ampl.frequency + del.frequency   (ordinary least squares)
# The corrected target is what the background is then fit on. The real matrix is not touched.
import os, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
BASE="/hpcnfs/scratch/MS/ieo7429/SelectionCaller/data/feature_matrix"
NAME=("hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_bulk_BRCA_female_50_0.2"
      "_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11")
fm=pd.read_csv(f"{BASE}/{NAME}", sep="\t")
sc=pd.read_csv("/hpcnfs/scratch/MS/ieo7429/pseudobulk/matrices/atac_target_single_cell_100kb.tsv", sep="\t")
fm["sc_logFC"]=fm.binID.map(dict(zip(sc.binID, sc.logFC)))
m=fm.sc_logFC.notna() & fm["ampl.frequency"].notna() & fm["del.frequency"].notna()
X=np.column_stack([np.ones(m.sum()), fm.loc[m,"ampl.frequency"], fm.loc[m,"del.frequency"]])
y=fm.loc[m,"sc_logFC"].values
beta,_,_,_=np.linalg.lstsq(X, y, rcond=None)
fit=X@beta; res=y-fit
ss_tot=((y-y.mean())**2).sum(); ss_res=(res**2).sum()
print(f"bins fitted: {m.sum():,}")
print(f"coefficients:  intercept {beta[0]:+.4f}   ampl.frequency {beta[1]:+.4f}   del.frequency {beta[2]:+.4f}")
print(f"R2 of the CNA model: {1-ss_res/ss_tot:.4f}   (variance removed)")
print(f"target before: mean {y.mean():+.4f} sd {y.std():.4f}")
print(f"target after : mean {res.mean():+.4f} sd {res.std():.4f}")
out=pd.DataFrame({"binID": fm.loc[m,"binID"].values, "logFC": res})
out.to_csv("/hpcnfs/scratch/MS/ieo7429/pseudobulk/matrices/atac_target_single_cell_100kb_cnacorr.tsv",
           sep="\t", index=False)
# residual correlation with the CNA layer: must be ~0 by construction, printed as a check
from scipy import stats
net=(fm.loc[m,"ampl.frequency"]-fm.loc[m,"del.frequency"]).values
print(f"\ncheck - corrected target vs net copy number: r = {stats.pearsonr(res,net)[0]:+.6f} "
      f"(was +0.3758)")
# write the matrix copy with the corrected target in the logFC column
cols=list(fm.columns); cols.remove("sc_logFC")
fm2=fm[m].copy(); fm2["logFC"]=res; fm2=fm2[cols]
DST="/hpcnfs/scratch/MS/ieo7429/pseudobulk/fm_sc_corr"
os.makedirs(DST, exist_ok=True)
fm2.to_csv(f"{DST}/{NAME}", sep="\t", index=False, na_rep="NA")
print(f"\nwritten matrix: {DST}/{NAME}   rows {len(fm2):,}")
