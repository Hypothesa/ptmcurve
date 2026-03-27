#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 -v velocity.csv -r raw.csv -o outdir [--no-heatmap] [--sites id1,id2,...]" >&2
  exit 1
}

log() {
  # simple verbose logger
  # usage: log "message"
  echo "[plot_velocity.sh] $*" >&2
}

VELOCITY=""
RAW=""
OUTDIR=""
NO_HEATMAP=0
SITES_ARG=""

log "Args: $*"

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

log "Velocity file : $VELOCITY"
log "Raw file      : $RAW"
log "Output dir    : $OUTDIR"
log "No heatmap    : $NO_HEATMAP"
log "Sites arg     : ${SITES_ARG:-<none>}"

if [ ! -f "$VELOCITY" ]; then
  echo "Error: velocity file '$VELOCITY' not found" >&2
  exit 1
fi

if [ ! -f "$RAW" ]; then
  echo "Error: raw file '$RAW' not found" >&2
  exit 1
fi

mkdir -p "$OUTDIR"
log "Created output directory (if not exists)."

# Drop rows where any of velocity, velocity_std, trajectory_mean, trajectory_std are empty
VEL_CLEAN="$OUTDIR/velocity_clean.csv"
log "Filtering velocity rows with missing values → $VEL_CLEAN"
awk -F',' 'NR==1 || ($4 != "" && $5 != "" && $6 != "" && $7 != "")' "$VELOCITY" > "$VEL_CLEAN"
VELOCITY="$VEL_CLEAN"
log "Filtered velocity file now: $VELOCITY"

# ---------------------------------------------------------------------------
# 1. Global heatmap: site index (y) x time_min (x) → value (trajectory_mean now)
# ---------------------------------------------------------------------------

if [ "$NO_HEATMAP" -eq 0 ]; then
  log "Preparing data for global heatmap..."

  tmp_map="$OUTDIR/heatmap_data.dat"
  tmp_sites="$OUTDIR/site_index.txt"

  # Extract unique site_id order
  log "Building site index from $VELOCITY → $tmp_sites"
  awk -F',' 'NR>1 {print $1}' "$VELOCITY" | sort -u | nl -v1 > "$tmp_sites"
  log "site_index head:"
  head "$tmp_sites" >&2 || true

  # Join to get: time_min  site_index  value
  # velocity.csv header:
  # site_id,cell_line,time_min,velocity,velocity_std,trajectory_mean,trajectory_std
  log "Building heatmap data (time_min, site_index, trajectory_mean) → $tmp_map"
  awk -F',' 'NR==FNR {idx[$2]=$1; next} {site=$1; t=$2; v=$3; if (site in idx && t != "" && v != "") print t,idx[site],v}' \
      "$tmp_sites" <(awk -F',' 'NR>1 {print $1","$3","$6}' "$VELOCITY") \
      | sort -k2,2n -k1,1n > "$tmp_map"

  log "heatmap_data.dat head:"
  head "$tmp_map" >&2 || true
  log "heatmap_data.dat line count: $(wc -l < "$tmp_map" 2>/dev/null || echo 0)"

  if [ ! -s "$tmp_map" ]; then
    log "WARNING: $tmp_map is empty; global heatmap will be blank or gnuplot will warn."
  fi

  log "Running gnuplot for global heatmap..."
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

  log "Saved heatmap: $OUTDIR/global_velocity_heatmap.png"
else
  log "Skipping global heatmap (--no-heatmap set)."
fi

# ---------------------------------------------------------------------------
# 2. Per-site trajectory plots
# ---------------------------------------------------------------------------

log "Preparing per-site trajectory plots..."

tmp_all_sites="$OUTDIR/all_sites.txt"
log "Extracting all site_ids from $VELOCITY → $tmp_all_sites"
awk -F',' 'NR>1 {print $1}' "$VELOCITY" | sort -u > "$tmp_all_sites"
log "all_sites head:"
head "$tmp_all_sites" >&2 || true
log "Total unique sites in velocity file: $(wc -l < "$tmp_all_sites" 2>/dev/null || echo 0)"

if [ -n "$SITES_ARG" ]; then
  log "Using requested sites: $SITES_ARG"
  echo "$SITES_ARG" | tr ',' '\n' > "$OUTDIR/selected_sites.txt"
  SITES_FILE="$OUTDIR/selected_sites.txt"
else
  log "No --sites specified; using all sites."
  SITES_FILE="$tmp_all_sites"
fi

total_sites=$(wc -l < "$SITES_FILE" | tr -d ' ')
log "Sites to plot: $total_sites"

count=0

while IFS= read -r SITE; do
  [ -z "$SITE" ] && continue
  count=$((count + 1))
  log "[$count/$total_sites] Processing site: $SITE"

  # Extract data for this site from velocity and raw CSVs
  # NOTE: according to current header, we have:
  # site_id,cell_line,time_min,velocity,velocity_std,trajectory_mean,trajectory_std
  vdat="$OUTDIR/${SITE}_vel.dat"
  awk -F',' -v s="$SITE" 'NR>1 && $1==s {print $3, $6, $4}' "$VELOCITY" \
      | sort -k1,1n > "$vdat"
  log "vel dat head for $SITE:"
  head "$vdat" >&2 || true

  # Raw: time_min, log2_intensity_norm
  rdat="$OUTDIR/${SITE}_raw.dat"
  awk -F',' -v s="$SITE" 'NR>1 && $1==s {print $2, $3}' "$RAW" \
      | sort -k1,1n > "$rdat"
  log "raw dat head for $SITE:"
  head "$rdat" >&2 || true

  if [ ! -s "$vdat" ] || [ ! -s "$rdat" ]; then
    log "No data for $SITE (vdat or rdat empty); skipping."
    rm -f "$vdat" "$rdat"
    continue
  fi

  clean_name=$(echo "$SITE" | sed 's/[:;]/_/g')
  out_png="$OUTDIR/site_${clean_name}.png"

  log "Running gnuplot for site: $SITE → $out_png"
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
  "$vdat" using 1:3 with lines lt rgb "#d62728" lw 2 title "velocity"
EOF

  # clean up intermediates for this site (optional)
  rm -f "$vdat" "$rdat"

done < "$SITES_FILE"

log "Done. All plots in: $OUTDIR"