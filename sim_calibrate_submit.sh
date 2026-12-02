#!/usr/bin/env bash
# BURNER (02/12/2026, Gab) - calibration grid of the semi-synthetic simulation, run ON THE CLUSTER LOGIN NODE from the
# repository root. One job per cohort x grid point x replicate: generate a world (sim_semisynthetic_dataset.py, scenario
# baseline + --set overrides) and fit its background only (sim_calibrate_fit.py, 1 seed, no nulls) -> calibration_fit.tsv.
# Grid: SD_LOG_SUPPLY (supply explained by the planted O features) x SD_NOISE (bin-level supply no feature explains).
# Selection set to the real numbers of missense driver bins (cohort IntOGen, n2000 runs): LUAD 93 bins (0.40%) obs/exp
# 2.2, BRCA 108 bins (0.47%) obs/exp 3.8 -> about 35 driver genes (broad 2% of the top-decile genes, 10 rare genes,
# free drivers 0.1% of the genes) at x2.5-3 (LUAD) / x4 (BRCA).
# Outputs: analyses/v4/sim_calibration/<C>/sd<A>_noise<B>/rep<R>/{sim_dataset.tsv, truth.tsv, world.tsv,
#   calibration_fit.tsv, calib.out}. Dry run unless CONFIRM=1. Grid points already fitted are skipped.
# Usage: bash sim_calibrate_submit.sh ; CONFIRM=1 bash sim_calibrate_submit.sh
set -euo pipefail
COHORTS=${COHORTS:-"LUAD BRCA"}
SD_SUPPLY=${SD_SUPPLY:-"0.15 0.3 0.45 0.6"}
SD_NOISE=${SD_NOISE:-"0 0.3 0.5 0.7"}
REPS=${REPS:-"1 2"}
CONFIRM=${CONFIRM:-0}
ROOT=/hpcnfs/scratch/MS/ieo7429/SelectionCaller
ENV="source ~/miniforge3/etc/profile.d/conda.sh && conda activate ${ROOT}/.snakemake/conda/56a4e7b4dc24521ebcee3d03f716b893_ && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1"
declare -A DS=([BRCA]=hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11 \
               [LUAD]=hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11)
declare -A SEL=([LUAD]="--set Q_BROAD=0.02 --set M_BROAD=2.5 --set N_RARE=10 --set M_RARE=3 --set FREE_FRAC=0.001 --set M_FREE=2.5" \
                [BRCA]="--set Q_BROAD=0.02 --set M_BROAD=4 --set N_RARE=10 --set M_RARE=4 --set FREE_FRAC=0.001 --set M_FREE=4")
[[ "$(pwd -P)" == "${ROOT}" ]] || { echo "ERROR: run from ${ROOT}" >&2; exit 1; }
n=0; skipped=0
for C in ${COHORTS}; do
  for A in ${SD_SUPPLY}; do
    for B in ${SD_NOISE}; do
      for R in ${REPS}; do
        OUT=analyses/v4/sim_calibration/${C}/sd${A}_noise${B}/rep${R}
        if [[ -f "${OUT}/calibration_fit.tsv" ]]; then skipped=$(( skipped + 1 )); continue; fi
        CMD="${ENV} && python sim_semisynthetic_dataset.py --dataset data/feature_matrix/${DS[$C]} --exposure_file analyses/v4/${C}/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv --scenario baseline --rep ${R} ${SEL[$C]} --set SD_LOG_SUPPLY=${A} --set SD_NOISE=${B} --out_dir ${OUT} && python sim_calibrate_fit.py --world_dir ${OUT} --n_jobs 30"
        if [[ "${CONFIRM}" == "1" ]]; then
          mkdir -p "${OUT}"
          sbatch --parsable -p medium -c 30 --mem=16G --time=02:00:00 -J "cal_${C}_${A}_${B}_r${R}" -o "${OUT}/calib.out" --wrap "${CMD}"
        else
          echo "[dry run] sbatch -p medium -c 30 --mem=16G --time=02:00:00 -J cal_${C}_${A}_${B}_r${R} -o ${OUT}/calib.out --wrap \"${CMD:0:160}...\""
        fi
        n=$(( n + 1 ))
      done
    done
  done
done
echo "calibration jobs: ${n} (${skipped} already fitted, skipped)"
[[ "${CONFIRM}" == "1" ]] || echo "dry run only (CONFIRM=1 to submit)"
