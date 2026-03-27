#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 -v velocity.csv -r raw.csv -o outdir [--no-heatmap] [--sites id1,id2,...]" >&2
  exit 1
}

VELOCITY=""
RAW=""
OUTDIR=""
NO_HEATMAP=0
SITES_ARG=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -v|--velocity) VELOCITY="$2"; shift 2 ;;
    -r|--raw)      RAW="$2";      shift 2 ;;
    -o|--output)   OUTDIR="$2";   shift 2 ;;
    --no-heatmap)  NO_HEATMAP=1;  shift 1 ;;
    --sites)       SITES_ARG="$2"; shift 2 ;;
    -h|--help)     usage ;;
    *) echo "Unknown arg: $1" >&2; usage ;;
  esac
done

[ -z "$VELOCITY" ] && usage
[ -z "$RAW" ]      && usage
[ -z "$OUTDIR" ]   && usage

if [ ! -f "$VELOCITY" ]; then
  echo "Error: velocity file '$VELOCITY' not found" >&2
  exit 1
fi
if [ ! -f "$RAW" ]; then
  echo "Error: raw file '$RAW' not found" >&2
  exit 1
fi

mkdir -p "$OUTDIR"

# ---------------------------------------------------------------------------
# 1. Global heatmap: site index (y) x time_min (x) → velocity_mean (z)
# ---------------------------------------------------------------------------

if [ "$NO_HEATMAP" -eq 0 ]; then
  echo "Preparing data for global heatmap..."

  tmp_map="$OUTDIR/heatmap_data.dat"
  tmp_sites="$OUTDIR/site_index.txt"

  # Extract unique site_id order
  awk -F',' 'NR>1 {print $1}' "$VELOCITY" | sort -u | nl -v1 > "$tmp_sites"

  # Join each row with its site index
  # Output: time_min  site_index  velocity_mean
  awk -F',' 'NR==1 {next} NR>1 {print $1","$2","$3}' "$VELOCITY" | \
  awk -F',' 'NR==FNR{idx[$2]=$1; next} {s=$1; t=$2; v=$3; print t,idx[s],v}' \
      FS=',' OFS=' ' "$tmp_sites" - \
      | sort -k2,2n -k1,1n > "$tmp_map"

  gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,10"
set output "$OUTDIR/global_velocity_heatmap.png"

set title "Phosphosite velocity heatmap"
set xlabel "time_min"
set ylabel "site index"
set key off
set pm3d map
set palette rgbformulae 33,13,10
set colorbox

splot "$tmp_map" using 1:2:3 with image
EOF

  echo "Saved: $OUTDIR/global_velocity_heatmap.png"
fi

# ---------------------------------------------------------------------------
# 2. Per-site trajectory plots
# ---------------------------------------------------------------------------

echo "Preparing per-site trajectory plots..."

tmp_all_sites="$OUTDIR/all_sites.txt"
awk -F',' 'NR>1 {print $1}' "$VELOCITY" | sort -u > "$tmp_all_sites"

if [ -n "$SITES_ARG" ]; then
  # use only requested sites
  echo "$SITES_ARG" | tr ',' '\n' > "$OUTDIR/selected_sites.txt"
  SITES_FILE="$OUTDIR/selected_sites.txt"
else
  SITES_FILE="$tmp_all_sites"
fi

total_sites=$(wc -l < "$SITES_FILE" | tr -d ' ')
count=0

while IFS= read -r SITE; do
  [ -z "$SITE" ] && continue
  count=$((count + 1))
  printf "\rPlotting [%d/%d] %s" "$count" "$total_sites" "$SITE" >&2

  # Extract data for this site from velocity and raw CSVs
  # Velocity: time_min, trajectory_mean, velocity_mean
  vdat="$OUTDIR/${SITE}_vel.dat"
  awk -F',' -v s="$SITE" 'NR>1 && $1==s {print $2, $4, $3}' "$VELOCITY" \
      | sort -k1,1n > "$vdat"
  # Raw: time_min, log2_intensity_norm
  rdat="$OUTDIR/${SITE}_raw.dat"
  awk -F',' -v s="$SITE" 'NR>1 && $1==s {print $2, $3}' "$RAW" \
      | sort -k1,1n > "$rdat"

  if [ ! -s "$vdat" ] || [ ! -s "$rdat" ]; then
    # nothing to plot
    continue
  fi

  clean_name=$(echo "$SITE" | sed 's/[:;]/_/g')
  out_png="$OUTDIR/site_${clean_name}.png"

  gnuplot <<EOF
set terminal pngcairo size 1200,600 enhanced font "Arial,10"
set output "$out_png"
set title "Site: $SITE"
set xlabel "time_min"
set ylabel "log2 intensity / velocity"
set grid
set key left top

# raw intensity: rdat (time, intensity)
# traj/velocity: vdat (time, traj_mean, vel_mean)
plot \
  "$rdat" using 1:2 with linespoints lt rgb "#1f77b4" title "log2_intensity_norm", \
  "$vdat" using 1:2 with lines lt rgb "#2ca02c" lw 2 title "trajectory_mean", \
  "$vdat" using 1:3 with lines lt rgb "#d62728" lw 2 title "velocity_mean"
EOF

  # clean up intermediates for this site (optional)
  rm -f "$vdat" "$rdat"

done < "$SITES_FILE"

printf "\nDone. All plots in: %s\n" "$OUTDIR" >&2
