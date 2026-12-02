#!/usr/bin/env bash
# BURNER (02/12/2026, Gab) - launcher of the semi-synthetic simulation study of the O/S labelling.
# Runs ON THE CLUSTER LOGIN NODE, from the root of the repository. For every cohort x scenario x replicate ("world"):
#   job 1  generate the world   (sim_semisynthetic_dataset.py: real 20 kb matrix, simulated counts, planted roles)
#   jobs 2 the null reruns of pilot_interaction_identity.py split in N_PARTS parts (--null_range), in parallel
#   job 3  merge: observed fit + reads the parts (--null_parts_dir) -> chained_identity.tsv
# with SLURM dependencies (afterok). Pilot settings = the real n2000 runs (3 seeds, 1 null seed, interleaved blocks of
# 100 bins, 300 trees, --gene_na_to_zero, --rng_per_contrast), missense only (the simulated selection is on missense).
# Outputs: analyses/v4/sim_study/<COHORT>/<scenario>/rep<r>/ {sim_dataset.tsv, truth.tsv, world.tsv, pilot/, logs/}
# NOTE (02/12/2026): time limits set to ~10x the measured runtimes (generate ~10 s -> 10 min; unchained ~1.5 min,
#   null part ~4.6 min, merge ~3.5-6 min -> 1 h each) and partition short: with 12 h requests the jobs could not be
#   backfilled and waited on "Priority" with most of the partition idle.
# Safety: by default it only PRINTS the sbatch commands (dry run) and the number of jobs; set CONFIRM=1 to submit.
#   Worlds whose pilot/chained_identity.tsv already exists are skipped (FORCE=1 to redo them).
# Usage:
#   bash sim_study_submit.sh                          # dry run, all worlds
#   CONFIRM=1 bash sim_study_submit.sh                # submit
#   CONFIRM=1 COHORTS="LUAD" SCENARIOS="baseline" REPS="1 2" N_PARTS=2 bash sim_study_submit.sh   # subset
# Variables (defaults): COHORTS="LUAD BRCA", SCENARIOS (per cohort, see below), REPS="1..10", N_NULL=200, N_PARTS=4,
#   PARTITION=medium.
set -euo pipefail

COHORTS=${COHORTS:-"LUAD BRCA"}
REPS=${REPS:-"$(seq -s ' ' 1 10)"}
N_NULL=${N_NULL:-200}
N_PARTS=${N_PARTS:-4}
PARTITION=${PARTITION:-short}   # NOTE (02/12/2026): short (8 h limit, served before medium on the same nodes)
CONFIRM=${CONFIRM:-0}
FORCE=${FORCE:-0}
UNCHAINED_ONLY=${UNCHAINED_ONLY:-0}
# NOTE (02/12/2026, Gab: local statistics): OUT_ROOT = folder under analyses/v4 (default sim_study; use another one so
# the existing worlds are never touched); LOCAL_STATS=1 adds --local_stats to the pilot (chained_identity_local.tsv);
# NO_UNCHAINED=1 skips the unchained fit
OUT_ROOT=${OUT_ROOT:-sim_study}
LOCAL_STATS=${LOCAL_STATS:-0}
NO_UNCHAINED=${NO_UNCHAINED:-0}   # NOTE (02/12/2026): 1 = only the unchained fit, for worlds generated before it existed
# LUAD-like baseline: every scenario; BRCA-like (sparse): the 6 scenarios agreed as most informative (rarity, C size,
# collinear copy, weak supply) - override with SCENARIOS="..." (applies to every cohort)
# NOTE (02/12/2026): scenario levels RELATIVE to the calibrated cohort base (see sim_semisynthetic_dataset.py), and the
# no-selection worlds; toy_match (absolute, comparison with the toy run) is run only when named in SCENARIOS
SCEN_LUAD="baseline rare_n5 rare_n30 rare_m2 rare_m6 broad_qlow broad_qhigh broad_mlow broad_mhigh C0 C_strong Clocal_strong copy_r07 copy_r095 neg_off neg_strong supply_weak supply_strong no_sel no_sel_C0"
SCEN_BRCA="baseline rare_n5 rare_m2 C_strong copy_r095 supply_weak no_sel"
# NOTE (02/12/2026): calibrated cohort baselines (calibration grid, analyses/v4/sim_calibration, rule fixed before
# reading it: background deviance on synonymous closest to the real one, variance / mean as tie-break):
#   LUAD SD_LOG_SUPPLY 0.45, SD_NOISE 0.5 (real 0.213 -> sim 0.213); BRCA 0.15, 0.3 (real 0.032 -> sim 0.013, between
#   grid rows); selection from the real missense driver bins (LUAD 0.40% obs/exp 2.2, BRCA 0.47% obs/exp 3.8)
declare -A BASE=([LUAD]="--base_set SD_LOG_SUPPLY=0.45 --base_set SD_NOISE=0.5 --base_set Q_BROAD=0.02 --base_set M_BROAD=2.5 --base_set N_RARE=10 --base_set M_RARE=3 --base_set FREE_FRAC=0.001 --base_set M_FREE=2.5" \
                 [BRCA]="--base_set SD_LOG_SUPPLY=0.15 --base_set SD_NOISE=0.3 --base_set Q_BROAD=0.02 --base_set M_BROAD=4 --base_set N_RARE=10 --base_set M_RARE=4 --base_set FREE_FRAC=0.001 --base_set M_FREE=4")

ROOT=/hpcnfs/scratch/MS/ieo7429/SelectionCaller
ENV="source ~/miniforge3/etc/profile.d/conda.sh && conda activate ${ROOT}/.snakemake/conda/56a4e7b4dc24521ebcee3d03f716b893_ && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1"
declare -A DS=([BRCA]=hg38_binned_20000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11 \
               [LUAD]=hg38_binned_20000_0_20_50_500000_T2P_LUNG_15_200_1_6_LUAD_ALL_50_0.2_ALL_lung_carcinoma_adenocarcinoma_LUAD_ALL_0.5_4_v45_LUNG_PrimaryTissue_hg38lift_mnemonics_LUAD_0.2_LUAD_v11)
PILOT_ARGS_BASE="--gene_na_to_zero --block_bins 100 --rng_per_contrast --n_null ${N_NULL} --null_seeds 1 --seeds 1 2 3"

if [[ "$(pwd -P)" != "${ROOT}" ]]; then
    echo "ERROR: run from ${ROOT} (now in $(pwd -P))" >&2; exit 1
fi
if (( N_NULL % N_PARTS != 0 )); then
    echo "ERROR: N_NULL (${N_NULL}) must be a multiple of N_PARTS (${N_PARTS})" >&2; exit 1
fi
PART_SIZE=$(( N_NULL / N_PARTS ))

submit() {   # prints the command; submits only with CONFIRM=1 and echoes the job id (or a placeholder in dry run)
    if [[ "${CONFIRM}" == "1" ]]; then
        sbatch --parsable --kill-on-invalid-dep=yes "$@"   # a failed parent cancels its children (never pending forever)
    else
        echo "[dry run] sbatch $*" >&2
        echo "DRYRUN"
    fi
}

n_worlds=0; n_jobs=0; n_skipped=0
for C in ${COHORTS}; do
    [[ -n "${DS[$C]:-}" ]] || { echo "ERROR: unknown cohort ${C}" >&2; exit 1; }
    if [[ -n "${SCENARIOS:-}" ]]; then scen="${SCENARIOS}"; elif [[ "${C}" == "LUAD" ]]; then scen="${SCEN_LUAD}"; else scen="${SCEN_BRCA}"; fi
    for S in ${scen}; do
        for R in ${REPS}; do
            OUT=analyses/v4/${OUT_ROOT}/${C}/${S}/rep${R}
            # NOTE (02/12/2026): the truncating-like scenario has its selection on truncating counts (set before the
            # UNCHAINED_ONLY branch, which uses it too)
            if [[ "${S}" == trunc_like* ]]; then CONTRAST=mut_trunc; else CONTRAST=mut_mis; fi
            PILOT_ARGS="${PILOT_ARGS_BASE} --contrasts ${CONTRAST}"
            [[ "${LOCAL_STATS}" == "1" ]] && PILOT_ARGS="${PILOT_ARGS} --local_stats"
            if [[ "${UNCHAINED_ONLY}" == "1" ]]; then   # existing worlds only, no generation / test jobs
                if [[ -f "${OUT}/sim_dataset.tsv" && ! -f "${OUT}/unchained_importance.tsv" ]]; then
                    submit -p "${PARTITION}" -c 30 --mem=16G --time=01:00:00 -J "sim_${C}_${S}_r${R}_unch" \
                        -o "${OUT}/logs/unchained.out" --wrap "${ENV} && python sim_unchained_fit.py --world_dir ${OUT} --n_jobs 30 --contrast ${CONTRAST}" >/dev/null
                    n_worlds=$(( n_worlds + 1 )); n_jobs=$(( n_jobs + 1 ))
                else
                    n_skipped=$(( n_skipped + 1 ))
                fi
                continue
            fi
            if [[ -f "${OUT}/pilot/chained_identity.tsv" && "${FORCE}" != "1" ]]; then
                n_skipped=$(( n_skipped + 1 )); continue
            fi
            # NOTE (02/12/2026, triple check): a world already submitted (jobs maybe still pending / running) is skipped
            # too, so a second launch never puts two job chains on the same folder (FORCE=1 to resubmit on purpose)
            if [[ -f "${OUT}/logs/submitted.txt" && "${FORCE}" != "1" ]]; then
                n_skipped=$(( n_skipped + 1 )); continue
            fi
            [[ "${CONFIRM}" == "1" ]] && mkdir -p "${OUT}/logs" "${OUT}/pilot"   # folders only on a real submission
            TAG=sim_${C}_${S}_r${R}
            gen=$(submit -p "${PARTITION}" -c 4 --mem=16G --time=00:10:00 -J "${TAG}_gen" -o "${OUT}/logs/gen.out" --wrap \
                "${ENV} && python sim_semisynthetic_dataset.py --dataset data/feature_matrix/${DS[$C]} --exposure_file analyses/v4/${C}/20000bp/context_weighted_sites_pooled/bin_weighted_sites.tsv --scenario ${S} --rep ${R} ${BASE[$C]} --out_dir ${OUT}")
            # NOTE (02/12/2026, Gab): unchained reference model (one model on missense, no synonymous background)
            if [[ "${NO_UNCHAINED}" != "1" ]]; then
                submit -p "${PARTITION}" -c 30 --mem=16G --time=01:00:00 --dependency=afterok:${gen} -J "${TAG}_unch" \
                    -o "${OUT}/logs/unchained.out" --wrap "${ENV} && python sim_unchained_fit.py --world_dir ${OUT} --n_jobs 30 --contrast ${CONTRAST}" >/dev/null
            fi
            parts=""
            for (( k = 0; k < N_PARTS; k++ )); do
                s0=$(( k * PART_SIZE )); s1=$(( s0 + PART_SIZE ))
                pid=$(submit -p "${PARTITION}" -c 30 --mem=16G --time=01:00:00 --dependency=afterok:${gen} -J "${TAG}_p${k}" \
                    -o "${OUT}/logs/part_${s0}_${s1}.out" --wrap \
                    "${ENV} && python pilot_interaction_identity.py --dataset ${OUT}/sim_dataset.tsv ${PILOT_ARGS} --null_range ${s0} ${s1} --null_workers 15 --n_jobs 30 --out_dir ${OUT}/pilot")
                parts="${parts}:${pid}"
            done
            submit -p "${PARTITION}" -c 60 --mem=32G --time=01:00:00 --dependency=afterok${parts} -J "${TAG}_merge" \
                -o "${OUT}/logs/merge.out" --wrap \
                "${ENV} && python pilot_interaction_identity.py --dataset ${OUT}/sim_dataset.tsv ${PILOT_ARGS} --null_parts_dir ${OUT}/pilot --n_jobs 60 --out_dir ${OUT}/pilot" > /tmp/sim_merge_id.$$
            [[ "${CONFIRM}" == "1" ]] && echo "gen ${gen} parts ${parts#:} merge $(cat /tmp/sim_merge_id.$$) $(date)" > "${OUT}/logs/submitted.txt"
            rm -f /tmp/sim_merge_id.$$
            n_worlds=$(( n_worlds + 1 )); n_jobs=$(( n_jobs + N_PARTS + 2 + (NO_UNCHAINED == 1 ? 0 : 1) ))
        done
    done
done
echo "worlds: ${n_worlds} to run (${n_skipped} already done or already submitted, skipped); jobs: ${n_jobs} (1 generate + 1 unchained + ${N_PARTS} null parts + 1 merge per world)"
[[ "${CONFIRM}" == "1" ]] || echo "dry run only: nothing submitted (CONFIRM=1 to submit)"
