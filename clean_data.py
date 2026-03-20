#!/usr/bin/env python

import argparse
import re
import pandas as pd


def make_site_id(row):
    """
    Build a site_id similar to your gene_dynamics.tsv:
    e.g. ENSP00000001146_S460;460;385;269

    site_id = <first leading_protein> + "_" + <Amino acid> + <Positions within proteins>
    """
    leading = str(row.get("Leading proteins", "")).split(";")[0].strip()
    positions = str(row.get("Positions within proteins", "")).strip()
    aa = str(row.get("Amino acid", "")).strip()

    if not leading or not positions or not aa:
        return None

    return f"{leading}_{aa}{positions}"


def find_intensity_columns(cols):
    """
    From the giant MaxQuant header, pick columns like:
      'Intensity ES2_1', 'Intensity KOC7C_2', ..., 'Intensity TOV21_3'

    and ignore generic 'Intensity', 'Intensity L', 'Intensity H'.
    """
    pattern = re.compile(r"^Intensity ([A-Za-z0-9]+)_(\d+)$")
    selected = []
    for c in cols:
        m = pattern.match(c)
        if m:
            selected.append(c)
    return selected


def parse_cell_line_and_rep(colname):
    """
    From 'Intensity ES2_1' → ('ES2', 1)
    """
    m = re.match(r"^Intensity ([A-Za-z0-9]+)_(\d+)$", colname)
    if not m:
        return None, None
    cell_line = m.group(1)
    replicate = int(m.group(2))
    return cell_line, replicate


def main():
    parser = argparse.ArgumentParser(
        description="Convert MaxQuant Phospho (STY)Sites.txt to long format (site_id, cell_line, replicate, intensity)."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Phospho (STY)Sites.txt from MaxQuant.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV with columns: site_id, cell_line, replicate, intensity + some metadata.",
    )
    parser.add_argument(
        "--sep",
        default="\t",
        help="Separator for input file (default: tab).",
    )

    args = parser.parse_args()

    print(f"[INFO] Reading MaxQuant phospho file: {args.input}")
    df = pd.read_csv(args.input, sep=args.sep, low_memory=False)

    # --- site_id ---
    print("[INFO] Constructing site_id from Leading proteins, Positions within proteins, Amino acid...")
    df["site_id"] = df.apply(make_site_id, axis=1)
    n_na = df["site_id"].isna().sum()
    if n_na > 0:
        print(f"[WARN] {n_na} rows have incomplete site_id and will be dropped.")
        df = df.dropna(subset=["site_id"])

    # --- find intensity columns for each cell line / replicate ---
    intensity_cols = find_intensity_columns(df.columns)
    print(f"[INFO] Found {len(intensity_cols)} per-cell-line intensity columns:")
    for c in intensity_cols:
        print(f"  - {c}")

    if not intensity_cols:
        raise RuntimeError("No per-cell-line intensity columns found (e.g. 'Intensity ES2_1'). Check header.")

    # --- pick a few useful metadata columns to carry along ---
    meta_cols = [
        "site_id",
        "Leading proteins",
        "Proteins",
        "Positions within proteins",
        "Amino acid",
        "Sequence window",
        "Localization prob",
    ]
    meta_cols = [c for c in meta_cols if c in df.columns]

    # --- melt wide → long ---
    print("[INFO] Melting wide table to long format...")
    long_df = df[meta_cols + intensity_cols].melt(
        id_vars=meta_cols,
        value_vars=intensity_cols,
        var_name="intensity_col",
        value_name="intensity",
    )

    # parse cell_line and replicate from intensity_col
    cell_lines = []
    reps = []
    for col in long_df["intensity_col"]:
        cl, rep = parse_cell_line_and_rep(col)
        cell_lines.append(cl)
        reps.append(rep)
    long_df["cell_line"] = cell_lines
    long_df["replicate"] = reps

    # drop rows where we failed to parse (just in case)
    long_df = long_df.dropna(subset=["cell_line", "replicate"])

    # drop rows with missing or zero intensity if desired
    # (comment this out if you want to keep zeros)
    long_df = long_df[long_df["intensity"].notna()]

    # reorder columns
    ordered_cols = (
            ["site_id", "cell_line", "replicate", "intensity"]
            + [c for c in meta_cols if c != "site_id"]
    )
    ordered_cols = [c for c in ordered_cols if c in long_df.columns]
    long_df = long_df[ordered_cols]

    print(f"[INFO] Final long table shape: {long_df.shape[0]} rows × {long_df.shape[1]} cols")
    print(f"[INFO] Writing long-format TSV → {args.output}")

    time_map = {
        "ES2_1": 0, "ES2_2": 15, "ES2_3": 60,
        "KOC7C_1": 0, "KOC7C_2": 15, "KOC7C_3": 60,
        "OVAS_1": 0, "OVAS_2": 15, "OVAS_3": 60,
        "OVISE_1": 0, "OVISE_2": 15, "OVISE_3": 60,
        "OVSAYO_1": 0, "OVSAYO_2": 15, "OVSAYO_3": 60,
        "TOV21_1": 0, "TOV21_2": 15, "TOV21_3": 60
    }
    long_df["sample_id"] = long_df["cell_line"] + "_" + long_df["replicate"].astype(str)
    long_df["time_min"] = long_df["sample_id"].map(time_map)
    long_df = long_df.dropna(subset=["time_min"])

    long_df.to_csv(args.output, sep="\t", index=False)

    print("[INFO] Done.")


if __name__ == "__main__":
    main()
