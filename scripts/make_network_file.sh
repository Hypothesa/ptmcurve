#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 2 ]; then
  echo "Usage: $0 INPUT.tsv OUTPUT.tsv [MIN_SCORE]" >&2
  exit 1
fi

IN="$1"
OUT="$2"
MIN_SCORE="${3:-0.5}"

awk -v min="$MIN_SCORE" '
BEGIN {
  FS = OFS = "\t"
}

NR == 1 {
  # Normalize header names: "# Name" -> "Name"
  for (i = 1; i <= NF; i++) {
    hdr = $i
    gsub(/^# */,"",hdr)
    gsub(/^ +| +$/,"",hdr)
    col[hdr] = i
  }
  # Ensure required columns exist
  req[0] = "Name"
  req[1] = "Position"
  req[2] = "Residue"
  req[3] = "Posterior"
  req[4] = "Classifier"
  for (i in req) {
    if (!(req[i] in col)) {
      printf "Missing required column: %s\n", req[i] > "/dev/stderr"
      exit 1
    }
  }
  print "kinase","substrate","site","score"
  next
}

{
  name      = $(col["Name"])
  pos       = $(col["Position"])
  res       = $(col["Residue"])
  klass     = $(col["Classifier"])
  score_str = $(col["Posterior"])

  # convert score to numeric
  score = score_str + 0
  if (score < min) next

  # strip ENSP version suffix: ENSP00000000412.3 -> ENSP00000000412
  sub(/\..*$/,"",name)

  # site = Residue + Position, e.g. Y5
  site = res pos

  # extract kinase symbol from Classifier
  # 1) take last path token if it contains "/"
  nklass = klass
  if (index(nklass, "/") > 0) {
    n = split(nklass, parts, "/")
    nklass = parts[n]
  }

  # 2) strip _group suffix: Abl_group -> Abl
  sub(/_group$/,"",nklass)

  # 3) upper-case (simple ASCII)
  up = ""
  for (i = 1; i <= length(nklass); i++) {
    c = substr(nklass, i, 1)
    if (c >= "a" && c <= "z") {
      up = up sprintf("%c", ord(c) - 32)
    } else {
      up = up c
    }
  }

  # deduplicate by (kinase, substrate, site)
  key = up OFS name OFS site
  if (seen[key]++) next

  print up, name, site, score
}

# simple ord() for ASCII
function ord(ch,    n) {
  n = index(" !\"#$%&'\''()*+,-./0123456789:;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\\]^_`abcdefghijklmnopqrstuvwxyz{|}~", ch)
  return n ? 31 + n : 0
}
' "$IN" > "$OUT"