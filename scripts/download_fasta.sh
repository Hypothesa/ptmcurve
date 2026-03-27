#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 -i 'Phospho (STY)Sites.txt' -o all_proteins.fasta" >&2
  exit 1
}

INPUT=""
OUTPUT=""

while getopts "i:o:h" opt; do
  case "$opt" in
    i) INPUT="$OPTARG" ;;
    o) OUTPUT="$OPTARG" ;;
    h|*) usage ;;
  esac
done

[ -z "$INPUT" ]  && usage
[ -z "$OUTPUT" ] && usage

if [ ! -f "$INPUT" ]; then
  echo "Error: input file '$INPUT' not found" >&2
  exit 1
fi

OUT_DIR=$(dirname "$OUTPUT")
mkdir -p "$OUT_DIR"

FAILED_FILE="${OUTPUT%.fasta}.failed.txt"
: > "$FAILED_FILE"   # truncate

# ── 1. extract unique ENSP IDs from Proteins column ──────────────────────────
# - find column index of "Proteins"
# - then from that column extract all ENSPxxxxx tokens, sort unique

echo "Scanning ENSP IDs from Proteins column..."

ENSP_IDS=$(awk -F'\t' '
NR == 1 {
  for (i=1; i<=NF; i++) {
    if ($i == "Proteins") {
      col = i
      break
    }
  }
  if (!col) {
    print "Error: no Proteins column in header" > "/dev/stderr"
    exit 1
  }
  next
}
{
  if ($col == "" || $col == "NA") next
  n = split($col, parts, /[; ]+/)
  for (i=1; i<=n; i++) {
    if (parts[i] ~ /ENSP[0-9]+/) {
      match(parts[i], /(ENSP[0-9]+)/, m)
      print m[1]
    }
  }
}' "$INPUT" | grep -v '^ENSBTAP' | sort -u)

TOTAL=$(printf "%s\n" "$ENSP_IDS" | sed '/^$/d' | wc -l | tr -d ' ')
echo "Found $TOTAL ENSP IDs (non-bovine)."

# ── 2. download each ENSP via Ensembl REST ───────────────────────────────────
BASE_URL="https://rest.ensembl.org/sequence/id"
TMP_RESP=$(mktemp)

count=0
echo "Downloading FASTA sequences from Ensembl..."
> "$OUTPUT"

while IFS= read -r ENSP; do
  [ -z "$ENSP" ] && continue
  count=$((count + 1))
  printf "\r[%d/%d] %s" "$count" "$TOTAL" "$ENSP" >&2

  curl -sS "${BASE_URL}/${ENSP}?type=protein" \
       -H "Content-type:text/x-fasta" \
       -o "$TMP_RESP"

  if grep -q "^>" "$TMP_RESP"; then
    cat "$TMP_RESP" >> "$OUTPUT"
  else
    echo "$ENSP" >> "$FAILED_FILE"
  fi

  # polite pause to avoid hammering the API
  sleep 0.35
done <<< "$ENSP_IDS"

rm -f "$TMP_RESP"
printf "\nDone.\n" >&2

echo "Combined FASTA: $OUTPUT"
if [ -s "$FAILED_FILE" ]; then
  echo "Failed IDs written to: $FAILED_FILE"
else
  rm -f "$FAILED_FILE"
fi
