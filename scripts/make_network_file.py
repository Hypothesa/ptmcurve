"""
Convert NetPhorest TSV output to phospho-velocity kinase–substrate network file.

Usage:
    python make_network_file.py -i netphorest_output.tsv -o kinase_substrate_network.tsv
    python make_network_file.py -i netphorest_output.tsv -o network.tsv --min-score 0.5
"""

import argparse
import sys
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert NetPhorest output to phospho-velocity kinase–substrate network TSV."
    )
    parser.add_argument("-i", "--input",      required=True,  help="NetPhorest output TSV file")
    parser.add_argument("-o", "--output",     required=True,  help="Output network TSV file used for phospho-velocity")
    parser.add_argument("--min-score",        type=float, default=0.5,
                        help="Minimum posterior score to keep (default: 0.5)")
    parser.add_argument("--kinase-col",       default="Classifier",
                        choices=["Classifier", "Tree"],
                        help="NetPhorest column to use as kinase name (default: Classifier)")
    return parser.parse_args()


def extract_kinase_symbol(value: str) -> str:
    """Return the last path token if tree-style (e.g. KIN/AGC/PKA → PKA), else return as-is."""
    return value.split("/")[-1] if "/" in str(value) else str(value)


def main() -> None:
    args = parse_args()

    try:
        nf = pd.read_csv(args.input, sep="\t")
    except FileNotFoundError:
        print(f"Error: input file '{args.input}' not found.", file=sys.stderr)
        sys.exit(1)

    required = {"Name", "Position", "Residue", "Posterior", args.kinase_col}
    missing  = required - set(nf.columns)
    if missing:
        print(f"Error: missing columns in input: {missing}", file=sys.stderr)
        sys.exit(1)

    # ── transform ─────────────────────────────────────────────────────────────
    nf["substrate"] = nf["Name"]
    nf["site"]      = nf["Residue"] + nf["Position"].astype(str)
    nf["kinase"]    = nf[args.kinase_col].apply(extract_kinase_symbol)
    nf["score"]     = nf["Posterior"]

    before = len(nf)
    nf = nf[nf["score"] >= args.min_score]
    print(f"Kept {len(nf):,} / {before:,} predictions (score >= {args.min_score})")

    network_df = (
        nf[["kinase", "substrate", "site", "score"]]
        .drop_duplicates()
        .sort_values(["substrate", "site", "score"], ascending=[True, True, False])
    )

    network_df.to_csv(args.output, sep="\t", index=False)
    print(f"Written {len(network_df):,} edges → {args.output}")


if __name__ == "__main__":
    main()
