#!/bin/bash
# BURNER (22/12/2026, Gab: "the new core + per-layer modules"). CNA step 2 rerun.
# EVERY setting is copied from the 18/12 run (core_group_freq_focal_short_test/seed_1/log_step2.txt).
# The ONLY change is the predictor set of the null:
#   was  --step2_null GC_content eigen_1 25_Quies GTEx_all_int_trans total_n_paralogs_trans 21_Het dist_to_centromere
#        --step2_null_gain_extra eigen_5   --step2_null_loss_extra num.overlapping.FGS
#   now  core-5 of the single-cell corrected run, + that run's cna_loss modules (cna_gain took no module).
# Runs in the single-cell shadow root (core_group_test.py hardcodes the pre-{atacseq_mode} dataset name).
set -e
SEED=$1
PROJ=/hpcnfs/scratch/MS/ieo7429/SelectionCaller
FW=/hpcnfs/scratch/MS/ieo7429/SelectionCaller/framework      # NOTE (23/12/2026): framework/ is canonical; the repo-root copies are gone
ROOT=/hpcnfs/scratch/MS/ieo7429/pseudobulk/root_corrected
OUT=/hpcnfs/scratch/MS/ieo7429/pseudobulk/cna_sc/seed_$SEED
P=$PROJ/.snakemake/conda/56a4e7b4dc24521ebcee3d03f716b893_/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $OUT
cd $ROOT
$P $FW/shared/shared_03_core_group_test.py \
  --cohort BRCA --bin_size 100000 --root . \
  --step2_null GTEx_all_int_trans total_n_paralogs_trans n_PPIs_trans 25_Quies eigen_1 \
  --step2_null_loss_extra dist_to_centromere eigen_2 GC_content eigen_5 \
  --one_per_group --thr 0.01 --rep_seed 1 \
  --merge_gap 1000000 --length_weight inverse \
  --censor_gap 1000000 --censor_union --probed_arms --terminal_anchor \
  --drop_driver_segments \
  --patient_null 100 --fix_large_events --short_max_bp 3000000 \
  --n_shifts 100 --seed $SEED --workers 8 --out_dir $OUT
