#!/usr/bin/env bash
set -euo pipefail

IN="results/velocity.csv"
OUT="results/velocity_formatted.csv"

awk -F',' 'NR==1 {
  # Header: prepend annotation columns
  print "protein_id,genomic_mapping,aa_substitution,nucleotide_change,sift_prediction,polyphen_score,phosphosite," $0
  next
}
{
  site = $1

  # Parse site_id into annotation fields
  protein_id = ""
  genomic_mapping = ""
  aa_substitution = ""
  nucleotide_change = ""
  sift_prediction = ""
  polyphen_score = ""
  phosphosite = ""

  # Split off phosphosite after last underscore
  n = split(site, arr, "_")
  if (n > 1) {
    main = arr[1]
    for (i = 2; i < n; i++) main = main "_" arr[i]
    phosphosite = arr[n]
  } else {
    main = site
  }

  # Split main on colon
  m = split(main, p, ":")
  if (m >= 1) protein_id = p[1]

  for (i = 2; i <= m; i++) {
    s = p[i]
    if (s ~ /^map\./) {
      genomic_mapping = s
    } else if (s ~ /^p\./) {
      aa_substitution = s
    } else if (s ~ /^n\./ || s ~ /^c\./) {
      if (nucleotide_change == "") nucleotide_change = s
      else nucleotide_change = nucleotide_change ";" s
    } else if (s ~ /^SIFTprediction/) {
      sift_prediction = s
    } else if (s ~ /^PolyPhenScore/) {
      polyphen_score = s
    }
  }

  # Numeric columns: velocity ($4), velocity_std ($5), trajectory_mean ($6), trajectory_std ($7)
  v  = ($4 == "" ? 0 : $4) + 0
  vs = ($5 == "" ? 0 : $5) + 0
  tm = ($6 == "" ? 0 : $6) + 0
  ts = ($7 == "" ? 0 : $7) + 0

  # Drop rows where all four numeric cols are zero or empty
  if ($4 == "" && $5 == "" && $6 == "" && $7 == "") next
  if (v == 0 && vs == 0 && tm == 0 && ts == 0) next

  # Reconstruct original line (preserve as-is) and prepend parsed fields
  print protein_id "," genomic_mapping "," aa_substitution "," nucleotide_change "," sift_prediction "," polyphen_score "," phosphosite "," $0
}' "$IN" > "$OUT"

echo "Wrote formatted file to: $OUT"