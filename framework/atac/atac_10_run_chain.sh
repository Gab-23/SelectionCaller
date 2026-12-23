#!/bin/bash
# BURNER (22/12/2026, Gab): run the ATAC framework chain on the SINGLE-CELL events.
# Shadow root: inputs symlinked to the real project except our ATAC events and the outputs.
# NOTE (22/12/2026): the framework scripts predate the {atacseq_mode} token added to the dataset
# name this morning, so they ask for the matrix WITHOUT "bulk". data/feature_matrix is therefore a
# real directory here holding a symlink under the old name; the rest of data/ is symlinked as is.
set -e
TAG=$1
PROJ=/hpcnfs/scratch/MS/ieo7429/SelectionCaller
PB=/hpcnfs/scratch/MS/ieo7429/pseudobulk
ROOT=$PB/root_$TAG
B=/hpcnfs/scratch/MS/ieo7429/SelectionCaller/framework/atac      # NOTE (23/12/2026): framework/ is canonical, not burners/
P=$PROJ/.snakemake/conda/56a4e7b4dc24521ebcee3d03f716b893_/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

rm -rf $ROOT/data
mkdir -p $ROOT/data/feature_matrix
for e in $PROJ/data/*; do
  [ "$(basename $e)" = "feature_matrix" ] && continue
  ln -sfn "$e" "$ROOT/data/$(basename $e)"
done
NEW=hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_bulk_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11
OLD=hg38_binned_100000_0_20_50_500000_MCF10A_MCF10A_15_200_1_6_BRCA_female_50_0.2_f_breast_carcinoma_BRCA_Female_0.5_4_v45_BREAST_PrimaryCulture_hg38lift_mnemonics_BRCA_0.2_BRCA_v11
ln -sfn $PROJ/data/feature_matrix/$NEW $ROOT/data/feature_matrix/$OLD
ln -sfn $PROJ/data/feature_matrix/$NEW $ROOT/data/feature_matrix/$NEW
ln -sfn $PROJ/resources $ROOT/resources
ln -sfn $PROJ/config    $ROOT/config
A=$ROOT/analyses/v4/BRCA/100000bp
mkdir -p $A
for d in core_group_threshold copy_neutral_syn core_group_freq_focal_short_test; do
  ln -sfn $PROJ/analyses/v4/BRCA/100000bp/$d $A/$d
done
echo "=== root $ROOT ready; events $(wc -l < $A/atac_pair_events/bin_events.tsv) rows; matrix $(readlink -f $ROOT/data/feature_matrix/$OLD | xargs basename | cut -c1-60)... ==="

echo "=== STEP 2: atac_layers_signal.py (signal + core) ==="
cd $ROOT && $P $B/atac_07_layers_signal.py --root . --window 100000 --atac_source patients --workers 8
echo "=== STEP 3: atac_forward_modules.py (modules) ==="
cd $ROOT && $P $B/atac_08_forward_modules.py --root . --workers 8
echo "=== STEP 4: atac_selection_test.py (background core+modules -> gene drivers) ==="
cd $ROOT && $P $B/atac_09_selection_test.py --root . --workers 8
echo "=== STEP 5: atac_11_pair_null.py (re-placement null + Poisson-binomial tail) ==="
cd $ROOT && $P $B/atac_11_pair_null.py --root . --replicates 2000 --workers 8
echo "=== DONE $TAG ==="
