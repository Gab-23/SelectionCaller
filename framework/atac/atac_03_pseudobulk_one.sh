#!/bin/bash
# Pseudobulk one HTAN breast sample directly onto the analysis backbone.
#
# For each group (epithelial / tumor) it streams the fragments file, keeps the fragments whose barcode
# is in the group, and assigns each fragment to its bin. The backbone is 1-based (chr1 0-BIN = bin 1_1),
# so bin index = int(start/BIN)+1. A fragment that crosses a bin boundary is counted in BOTH bins, which
# is what bedtools coverage -counts does for the bulk ATAC rule.
# Two values per bin: n_fragments (each fragment once) and n_readpairs (weighted by column 5).
#
# NOTE (23/12/2026, Gab: "direct to 100 kb, drop 20 kb"): the bin size is now an argument and the
# default is 100000. Before, fragments were counted at 20 kb and summed to 100 kb downstream, which
# double-counted every fragment crossing an internal 20 kb boundary; counting at 100 kb directly leaves
# only the 100 kb boundaries, so boundary_spill drops by roughly a factor of five. The 20 kb stage is
# gone: going finer again means re-streaming the fragments files.
#
# Usage: atac_03_pseudobulk_one.sh <sample> <data_dir> <backbone> <out_dir> [bin_size]
#   backbone = BED with >=4 columns, column 4 = binID, e.g.
#              resources/backbone/hg38_binned_100000_0.filtered.sorted.bed (28402 bins, blacklisted removed)
# Barcodes are read from <out_dir>/barcodes/<sample>.<group>.barcodes.txt (written by atac_02).
set -euo pipefail
SAMPLE=$1; DATA=$2; BACKBONE=$3; OUT=$4; BIN=${5:-100000}

case "$BIN" in (*[!0-9]*|'') echo "ERROR: bin_size must be a positive integer, got '$BIN'" >&2; exit 1;; esac
[ "$BIN" -gt 0 ] || { echo "ERROR: bin_size must be > 0, got $BIN" >&2; exit 1; }
[ -s "$BACKBONE" ] || { echo "ERROR: backbone not found or empty: $BACKBONE" >&2; exit 1; }

FRAG=$(ls "$DATA/$SAMPLE"/*ragments.tsv.gz 2>/dev/null | head -1)
[ -n "$FRAG" ] || { echo "ERROR: no fragments file for $SAMPLE in $DATA/$SAMPLE" >&2; exit 1; }
mkdir -p "$OUT"

for GRP in epithelial tumor; do
  BC="$OUT/barcodes/$SAMPLE.$GRP.barcodes.txt"
  [ -s "$BC" ] || { echo "$SAMPLE $GRP: 0 barcodes, skipped" ; continue; }
  zcat "$FRAG" | awk -v OFS='\t' -v S="$SAMPLE" -v G="$GRP" -v BCF="$BC" -v BBF="$BACKBONE" -v BIN="$BIN" '
    BEGIN{
      while ((getline l < BCF) > 0) if (l != "") bc[l]
      while ((getline l < BBF) > 0) { n=split(l,f,"\t"); if (n>=4) ok[f[4]] }
    }
    /^#/ { next }
    {
      total++
      if (!($4 in bc)) { next }
      kept++
      chrom = $1; sub(/^chr/, "", chrom)
      b1 = chrom "_" (int($2/BIN)+1)
      b2 = chrom "_" (int(($3-1)/BIN)+1)      # BED end is exclusive, so -1 before binning
      w  = ($5 == "" ? 1 : $5)
      if (b1 in ok) { frag[b1]++; rp[b1]+=w; placed++ } else { off++ }
      if (b2 != b1) { if (b2 in ok) { frag[b2]++; rp[b2]+=w; spill++ } else { off++ } }
    }
    END{
      for (k in frag) print k, frag[k], rp[k] > ("'"$OUT"'/" S "." G ".bins.tsv")
      printf "%s\t%s\tbin=%d\ttotal_fragments=%d\tin_group=%d\tplaced=%d\tboundary_spill=%d\toutside_backbone=%d\tbins=%d\n",
             S, G, BIN, total, kept, placed, spill, off, length(frag) > "/dev/stderr"
    }'
done
