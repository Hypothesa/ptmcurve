"""
Dask-based converter from NetPhorest TSV to kinase–substrate network TSV.

Usage:
    python make_network_file.py -i kinase_substrate.tsv -o kinase_substrate_network.tsv
"""

import argparse
import sys
from pathlib import Path

import dask.dataframe as dd
from dask.diagnostics import ProgressBar


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Convert NetPhorest output (millions of rows) "
        "to phospho-velocity kinase–substrate network using Dask."
    )
    p.add_argument("-i", "--input", required=True, help="NetPhorest TSV file")
    p.add_argument("-o", "--output", required=True, help="Output network TSV file")
    p.add_argument(
        "--min-score",
        type=float,
        default=0.5,
        help="Minimum Posterior score to keep (default: 0.5)",
    )
    p.add_argument(
        "--kinase-col",
        default="Classifier",
        choices=["Classifier", "Tree"],
        help="NetPhorest column to use as kinase name (default: Classifier)",
    )
    return p.parse_args()


def extract_kinase_symbol(x: str) -> str:
    """
    Map NetPhorest Tree/Classifier-style labels to a kinase symbol.

    Rules:
    - None/NaN or empty → ""
    - Drop generic labels: 'human', 'KIN'
    - If value contains '/', take last token (e.g. 'KIN/AGC/PKA' → 'PKA')
    - If endswith '_group', strip that suffix ('Abl_group' → 'Abl')
    - Return uppercased symbol (ABL, PKA, etc.)
    """
    if x is None:
        return ""
    s = str(x).strip()
    if not s or s.lower() in {"human", "kin"}:
        return ""

    # Take last path element if we ever see tree paths
    if "/" in s:
        s = s.split("/")[-1].strip()

    # Strip NetPhorest group suffix
    if s.endswith("_group"):
        s = s[: -len("_group")]

    return s.upper()


def main() -> None:
    args = parse_args()
    in_path = Path(args.input)
    out_path = Path(args.output)

    if not in_path.exists():
        print(f"Error: input file '{in_path}' not found.", file=sys.stderr)
        sys.exit(1)

    out_path.parent.mkdir(parents=True, exist_ok=True)

    # 1. Lazily read only needed columns
    usecols = ["# Name", "Position", "Residue", "Posterior", args.kinase_col]
    ddf = dd.read_csv(
        in_path,
        sep="\t",
        usecols=usecols,
        blocksize="512MB",  # tune for your machine
        dtype=str,  # keep as strings; cast later if needed
        assume_missing=True,
    )

    # 2. Normalize column names (# Name → Name)
    ddf = ddf.rename(columns={c: c.lstrip("# ").strip() for c in ddf.columns})

    # 3. Build substrate / site / kinase / score columns in parallel
    ddf = ddf.assign(
        substrate=ddf["Name"]
        .astype(str)
        .str.split(".")
        .str[0],  # ENSP000... → ENSP000...
        site=ddf["Residue"].astype(str)
        + ddf["Position"].astype(str),  # S473, Y694, ...
        kinase=ddf[args.kinase_col].map_partitions(
            lambda s: s.apply(extract_kinase_symbol),
            meta=("kinase", "str"),
        ),
        score=ddf["Posterior"].astype(float),
    )

    # 4. Filter by score and drop duplicates distributedly
    ddf = ddf[ddf["score"] >= args.min_score][["kinase", "substrate", "site", "score"]]
    ddf = ddf.drop_duplicates(subset=["kinase", "substrate", "site"])

    print("Computing network dataframe (Dask)...")
    with ProgressBar():
        df_out = ddf.compute()

    # 5. Option 1: write single TSV (requires a shuffle; can be heavy but fine for ~few M rows)
    #    If too slow, comment this and use "multi-part" option below.
    ddf = ddf.repartition(npartitions=96)  # small number for single-file write
    df_out = ddf.compute()
    df_out.to_csv(out_path, sep="\t", index=False)
    print(f"Wrote {len(df_out):,} unique edges → {out_path}")

    # 5b. (Alternative) Multi-part, no big gather:
    # out_dir = out_path.with_suffix("")  # e.g. kinase_substrate_network/
    # with ProgressBar():
    #     ddf.to_csv(str(out_dir / "part-*.tsv"), sep="\t", index=False)
    # ddf.to_csv(str(out_dir / "part-*.tsv"), sep="\t", index=False)
    # print(f"Wrote partitioned network files → {out_dir}")


if __name__ == "__main__":
    main()
