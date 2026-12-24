#!/usr/bin/env bash
# Experiment B (#18): pooled vs per-series noise (--noise per_series), with the
# subsample protocol of reports/RESULTS.md and the arguments of run_kernels.sh,
# on the three datasets with replicate spread; then a paired bootstrap per dataset.
# Report: reports/NOISE.md. Resumable: a (dataset, variant) whose report exists is skipped.
#
# Inputs (see reports/RESULTS.md for where each comes from):
#   LONG   directory with PXD043370.csv
#   P293   MaxQuant "Phospho (STY)Sites.txt" of PXD000293 (link it to a path without spaces)
#   P441   FragPipe STY_79.9663.tsv of PXD054441
#   OUT    directory for reports (default: ./noise-eval)
set -u
here=$(cd "$(dirname "$0")" && pwd)
B=$here/harness/target/release/subsample
C=$here/harness/target/release/compare
D=$here/designs
E=${OUT:-noise-eval}; mkdir -p "$E"
declare -A ARGS
ARGS[PXD000293_centered]="$P293 --design $D/PXD000293.csv --id PXD000293 --k 2,3,4 --center-samples"
ARGS[PXD043370]="$LONG/PXD043370.csv --long log2_intensity --time-unit h --id PXD043370 --k 2,3 --exclude-condition CTRL --exclude-condition CTRL_400nM"
ARGS[PXD054441_logwarp]="$P441 --design $D/PXD054441_phospho.csv --id PXD054441 --k 2,3 --log-warp 10"
for ds in PXD000293_centered PXD043370 PXD054441_logwarp; do
  reps=()
  for n in pooled per_series; do
    o=$E/${ds}__$n; reps+=("$o.json")
    [ -f "$o.json" ] && continue
    # shellcheck disable=SC2086
    $B ${ARGS[$ds]} --noise $n --series-out "$o.tsv" --out "$o.json" 2> "$o.log" \
      || { echo "$ds $n failed (see $o.log)"; exit 1; }
  done
  $C "${reps[@]}" --out "$E/${ds}_compare.json" --markdown "$E/${ds}.md"
done
