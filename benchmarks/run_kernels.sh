#!/usr/bin/env bash
# Kernel evaluation (0.4.0): 5 datasets × 5 variants with the subsample
# protocol of reports/RESULTS.md, then a paired bootstrap per dataset.
# Resumable: a (dataset, variant) whose report exists is skipped.
#
# Inputs (see reports/RESULTS.md for where each comes from):
#   LONG   directory with PXD058852.csv, PXD043599_masked.csv, PXD043370.csv
#   P293   MaxQuant "Phospho (STY)Sites.txt" of PXD000293 (link it to a
#          path without spaces: the arguments are split on whitespace)
#   P441   FragPipe STY_79.9663.tsv of PXD054441
#   OUT    directory for reports (default: ./kernel-eval)
set -u
here=$(cd "$(dirname "$0")" && pwd)
B=$here/harness/target/release/subsample
C=$here/harness/target/release/compare
D=$here/designs
E=${OUT:-kernel-eval}; mkdir -p "$E"
declare -A ARGS
ARGS[PXD058852]="$LONG/PXD058852.csv --long log2_fc --id PXD058852 --k 2,3 --anchor 0"
ARGS[PXD043599_masked]="$LONG/PXD043599_masked.csv --long log2_fc --id PXD043599_masked --k 2,3,4 --anchor 0"
ARGS[PXD054441_logwarp]="$P441 --design $D/PXD054441_phospho.csv --id PXD054441 --k 2,3 --log-warp 10"
ARGS[PXD043370]="$LONG/PXD043370.csv --long log2_intensity --time-unit h --id PXD043370 --k 2,3 --exclude-condition CTRL --exclude-condition CTRL_400nM"
ARGS[PXD000293_centered]="$P293 --design $D/PXD000293.csv --id PXD000293 --k 2,3,4 --center-samples"
VARIANTS=("matern52 ml" "matern32 ml" "matern72 ml" "se ml" "matern52 closed_form")
for ds in PXD058852 PXD043599_masked PXD054441_logwarp PXD043370 PXD000293_centered; do
  reps=()
  for v in "${VARIANTS[@]}"; do
    set -- $v; o=$E/${ds}__$1_$2; reps+=("$o.json")
    [ -f "$o.json" ] && continue
    # shellcheck disable=SC2086
    $B ${ARGS[$ds]} --kernel "$1" --scale "$2" --series-out "$o.tsv" --out "$o.json" 2> "$o.log" \
      || { echo "$ds $v failed (see $o.log)"; exit 1; }
  done
  $C "${reps[@]}" --out "$E/${ds}_compare.json" --markdown "$E/${ds}.md"
done
