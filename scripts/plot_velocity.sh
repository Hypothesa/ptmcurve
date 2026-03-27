#!/usr/bin/env bash
set -euo pipefail

IN="results/velocity_formatted.csv"
OUTDIR="plots_per_cell_line"
mkdir -p "$OUTDIR"

# Which column index is which (1-based, CSV)
SITE_COL=7        # phosphosite
CELL_COL=9        # cell_line
TIME_COL=10       # time_min
VALUE_COL=11      # velocity

# Get unique cell lines
cell_lines=$(awk -F',' 'NR>1 {print $'"$CELL_COL"'}' "$IN" | sort -u)

for CL in $cell_lines; do
  echo "[heatmap] cell_line=$CL"

  tmp_sites="$OUTDIR/site_index_${CL}.txt"
  tmp_map="$OUTDIR/heatmap_${CL}.dat"
  png="$OUTDIR/heatmap_${CL}.png"

  # Extract unique phosphosite IDs for this cell line and assign indices
  awk -F',' -v cl="$CL" 'NR>1 && $'"$CELL_COL"'==cl {print $'"$SITE_COL"'}' "$IN" \
    | sort -u | nl -v1 > "$tmp_sites"

  # Join to get: time_min  site_index  value
  awk -F',' -v cl="$CL" 'NR>1 && $'"$CELL_COL"'==cl {print $'"$SITE_COL"","$'"$TIME_COL"","$'"$VALUE_COL"'}' "$IN" \
    | awk -F',' 'NR==FNR {idx[$2]=$1; next} {site=$1; t=$2; v=$3; if (site in idx && t != "" && v != "") print t,idx[site],v}' \
        "$tmp_sites" - \
    | sort -k2,2n -k1,1n > "$tmp_map"

  if [ ! -s "$tmp_map" ]; then
    echo "  [warn] no data for $CL, skipping."
    continue
  fi

  gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,10"
set output "$png"

set title "Velocity heatmap - cell line: $CL"
set xlabel "time_min"
set ylabel "site index"
set key off
set pm3d map
set palette rgbformulae 33,13,10
set colorbox

splot "$tmp_map" using 1:2:3 with image
EOF

  echo "  [ok] saved $png"
done

echo "Done. Heatmaps in: $OUTDIR"