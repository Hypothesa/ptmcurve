#!/usr/bin/env bash
# Statistics gate, real-data part (RELEASING.md): for each of the five
# benchmark datasets and EVERY kernel (taken from KernelKind::ALL), the
# default smoothing run and its statistics, timed; summaries in $OUT, and
# the gate fixture (design patterns + pooled fits) in tests/fixtures/stats_gate/.
# Resumable: a (dataset, kernel) whose summary exists is skipped.
#
# Inputs (see reports/RESULTS.md for where each comes from):
#   LONG   directory with PXD058852.csv, PXD043599_masked.csv, PXD043370.csv
#   P293   MaxQuant "Phospho (STY)Sites.txt" of PXD000293 (link it to a
#          path without spaces: the arguments are split on whitespace)
#   P441   FragPipe STY_79.9663.tsv of PXD054441
#   OUT    directory for summaries (default: results/stats)
set -u
here=$(cd "$(dirname "$0")" && pwd)
B=$here/harness/target/release/stats_real
D=$here/designs
E=${OUT:-$here/results/stats}; mkdir -p "$E"
FX=$here/../tests/fixtures/stats_gate; mkdir -p "$FX"
declare -A ARGS
ARGS[PXD058852]="$LONG/PXD058852.csv --long log2_fc --id PXD058852"
ARGS[PXD043599_masked]="$LONG/PXD043599_masked.csv --long log2_fc --id PXD043599_masked"
ARGS[PXD054441_logwarp]="$P441 --design $D/PXD054441_phospho.csv --id PXD054441 --log-warp 10"
ARGS[PXD043370]="$LONG/PXD043370.csv --long log2_intensity --time-unit h --id PXD043370 --exclude-condition CTRL --exclude-condition CTRL_400nM"
ARGS[PXD000293_centered]="$P293 --design $D/PXD000293.csv --id PXD000293 --center-samples"
mapfile -t KERNELS < <("$B" --list-kernels)
for ds in PXD000293_centered PXD043599_masked PXD058852 PXD054441_logwarp PXD043370; do
  for k in "${KERNELS[@]}"; do
    o=$E/${ds}__$k.json
    [ -f "$o" ] && continue
    # shellcheck disable=SC2086
    "$B" ${ARGS[$ds]} --kernel "$k" --out "$o" --fixture "$FX/$ds.json" 2> "$E/${ds}__$k.log" \
      || { echo "$ds $k failed (see $E/${ds}__$k.log)"; exit 1; }
    tail -1 "$E/${ds}__$k.log"
  done
done
