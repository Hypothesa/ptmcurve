#!/usr/bin/env python
import argparse
import numpy as np
import pandas as pd
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel


# ------------------
# 1. Helpers
# ------------------

def infer_site_id(row):
    """
    Build a stable site ID from MaxQuant columns.
    Example: 'ENSP00000216129_S39;39;39;39;39'
    """
    prot = str(row["Leading proteins"])
    pos = str(row["Positions within proteins"])
    aa = str(row["Amino acid"])
    return f"{prot}_{aa}{pos}"


def fit_gp_timecourse(times, values, grid_times):
    """
    Fit a Gaussian Process on log2 intensities and predict on a finer time grid.

    times: array-like of shape (n_obs,) – measured times (e.g. [0, 15, 60])
    values: array-like of shape (n_obs,) – measured intensities (linear scale)
    grid_times: array-like – time points where to predict (e.g. 14 points)
    """
    # Filter non-finite / non-positive
    times = np.array(times, dtype=float)
    vals = np.array(values, dtype=float)
    mask = np.isfinite(times) & np.isfinite(vals) & (vals > 0)
    times = times[mask]
    vals = vals[mask]

    if len(times) < 2:
        # Too few points to fit anything; return NaNs
        return np.full_like(grid_times, np.nan, dtype=float)

    # Log2-transform
    y = np.log2(vals)

    # Reshape for sklearn
    X = times.reshape(-1, 1)
    X_grid = np.array(grid_times, dtype=float).reshape(-1, 1)

    # Simple GP kernel: RBF + white noise
    kernel = 1.0 * RBF(length_scale=30.0) + WhiteKernel(noise_level=0.1)
    gp = GaussianProcessRegressor(kernel=kernel, alpha=0.0, normalize_y=True)

    gp.fit(X, y)
    y_pred, y_std = gp.predict(X_grid, return_std=True)

    return y_pred  # log2 intensities


def build_time_mapping():
    """
    Map (cell_line, replicate_label) -> time in minutes.
    You MUST adapt this to the actual experimental design from the paper.
    """
    # Example guess – edit as needed:
    # For ES2: 3 SILAC channels representing 0, 15, 60 min
    mapping = {
        ("ES2", "ES2_1"): 0.0,
        ("ES2", "ES2_2"): 15.0,
        ("ES2", "ES2_3"): 60.0,
        ("KOC7C", "KOC7C_1"): 0.0,
        ("KOC7C", "KOC7C_2"): 15.0,
        ("KOC7C", "KOC7C_3"): 60.0,
        ("OVAS", "OVAS_1"): 0.0,
        ("OVAS", "OVAS_2"): 15.0,
        ("OVAS", "OVAS_3"): 60.0,
        ("OVISE", "OVISE_1"): 0.0,
        ("OVISE", "OVISE_2"): 15.0,
        ("OVISE", "OVISE_3"): 60.0,
        ("OVSAYO", "OVSAYO_1"): 0.0,
        ("OVSAYO", "OVSAYO_2"): 15.0,
        ("OVSAYO", "OVSAYO_3"): 60.0,
        ("TOV21", "TOV21_1"): 0.0,
        ("TOV21", "TOV21_2"): 15.0,
        ("TOV21", "TOV21_3"): 60.0,
    }
    return mapping


def get_intensity_columns(df):
    """
    Identify per-sample intensity columns in the Phospho (STY)Sites table.

    We’ll assume they are named like:
        'Intensity ES2_1', 'Intensity ES2_2', ...
    """
    return [c for c in df.columns if c.startswith("Intensity ")]


def parse_sample_meta(colname):
    """
    From a column like 'Intensity ES2_1' return (cell_line, sample_label).

    cell_line: ES2
    sample_label: ES2_1
    """
    # remove 'Intensity ' prefix
    label = colname.replace("Intensity ", "").strip()
    # In your file, sample_label is already the cell-line-coded label
    # e.g. 'ES2_1'
    # We can split by '_' to get the base cell line
    parts = label.split("_")
    cell_line = parts[0]
    sample_label = label  # keep full
    return cell_line, sample_label


# ------------------
# 2. Main
# ------------------

def main():
    parser = argparse.ArgumentParser(
        description="Reconstruct phosphosite time courses from MaxQuant phospho output."
    )
    parser.add_argument(
        "--phospho-file",
        required=True,
        help="Phospho (STY)Sites.txt from MaxQuant",
    )
    parser.add_argument(
        "--cell-line",
        required=True,
        help="Cell line to process (e.g. ES2, KOC7C, OVISE, ...)",
    )
    parser.add_argument(
        "--output-tsv",
        required=True,
        help="Output TSV with reconstructed log2FC time courses",
    )
    parser.add_argument(
        "--times",
        nargs="+",
        type=float,
        default=[0, 0.5, 2, 5, 10, 20, 40, 60, 120, 240, 480, 720, 960],
        help="Target time grid in minutes (default: 14 points from 0 to 960)",
    )

    args = parser.parse_args()

    print(f"[INFO] Reading phospho table from {args.phospho_file}")
    df = pd.read_csv(args.phospho_file, sep="\t")

    # Build site IDs
    print("[INFO] Building site IDs...")
    df["site_id"] = df.apply(infer_site_id, axis=1)

    mapping = build_time_mapping()
    intensity_cols = get_intensity_columns(df)

    # For the requested cell line, pick relevant intensity columns
    print(f"[INFO] Selecting intensity columns for cell line {args.cell_line}")
    cell_cols = []
    sample_times = []
    for col in intensity_cols:
        cl, sample_label = parse_sample_meta(col)
        if cl == args.cell_line:
            if (cl, sample_label) not in mapping:
                print(f"[WARN] No time mapping for sample {sample_label}, skipping.")
                continue
            cell_cols.append(col)
            sample_times.append(mapping[(cl, sample_label)])

    if len(cell_cols) < 2:
        raise RuntimeError(
            f"Found fewer than 2 intensity columns for cell line {args.cell_line}. "
            "Cannot fit time courses."
        )

    print(f"[INFO] Using columns: {cell_cols}")
    print(f"[INFO] Times (min): {sample_times}")
    grid_times = np.array(args.times, dtype=float)

    # Prepare output: site_id + log2FC at each grid time
    out_rows = []
    for idx, row in df.iterrows():
        site_id = row["site_id"]
        values = row[cell_cols].values.astype(float)

        # Fit GP-based smooth log2 intensities on the chosen grid
        log2_int = fit_gp_timecourse(sample_times, values, grid_times)

        # Convert to log2 fold change relative to t=0 (grid_time[0])
        if np.isnan(log2_int).all():
            log2_fc = log2_int  # all NaNs
        else:
            ref = log2_int[0]
            log2_fc = log2_int - ref

        row_out = {"site_id": site_id}
        for t, v in zip(grid_times, log2_fc):
            row_out[f"log2FC_t{t}min"] = v
        out_rows.append(row_out)

    out_df = pd.DataFrame(out_rows)
    print(f"[INFO] Writing reconstructed time courses to {args.output_tsv}")
    out_df.to_csv(args.output_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
