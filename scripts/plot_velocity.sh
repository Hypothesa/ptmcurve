#!/usr/bin/env bash
set -euo pipefail

# Input and output
VELOCITY="results/velocity.csv"
OUTDIR="plots_time_velocity_heatmap"

# Optional flags (same interface style as before)
NO_HEATMAP=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -v|--velocity) VELOCITY="$2"; shift 2 ;;
    -o|--output)   OUTDIR="$2";   shift 2 ;;
    --no-heatmap)  NO_HEATMAP=1;  shift 1 ;;
    -h|--help)
      echo "Usage: $0 [-v velocity.csv] [-o outdir] [--no-heatmap]" >&2
      exit 0
      ;;
    *)
      echo "Unknown arg: $1" >&2
      exit 1
      ;;
  esac
done

if [ ! -f "$VELOCITY" ]; then
  echo "Error: velocity file '$VELOCITY' not found" >&2
  exit 1
fi

mkdir -p "$OUTDIR"

if [ "$NO_HEATMAP" -eq 0 ]; then
  echo "[heatmap] Using velocity file: $VELOCITY"
  tmp_dat="$OUTDIR/time_velocity.dat"

  # Extract time_min (col 3) and velocity (col 4) with both non-empty
  awk -F',' 'NR>1 && $3 != "" && $4 != "" {print $3, $4}' "$VELOCITY" > "$tmp_dat"

  echo "  head of $tmp_dat:"
  head -n 5 "$tmp_dat" || true

  if [ ! -s "$tmp_dat" ]; then
    echo "  [warn] no (time, velocity) data; nothing to plot." >&2
    exit 0
  fi

  png="$OUTDIR/global_time_velocity_heatmap.png"
  echo "  plotting → $png"

  gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,10"
set output "$png"

set title "time_min vs velocity heatmap"
set xlabel "time_min"
set ylabel "velocity"
set key off
set pm3d map
set palette rgbformulae 33,13,10
set colorbox

set dgrid3d 50,50
splot "$tmp_dat" using 1:2:(1.0) with image
EOF

  echo "  [ok] saved $png"
fi

echo "Done."