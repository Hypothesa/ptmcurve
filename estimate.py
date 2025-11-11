#!/usr/bin/env python

import argparse
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

# ---------- 1. Kinetic model and velocity ----------

def phospho_model(t, alpha, gamma, t0, P0):
    """
    Simple activation–deactivation model:

    dP/dt = alpha - gamma * P  for t >= t0
    dP/dt = 0                  for t <  t0

    For t >= t0 and P(t0) = P0, solution:
        P(t) = P_ss + (P0 - P_ss) * exp(-gamma * (t - t0))
        P_ss = alpha / gamma

    For t < t0, we assume flat baseline: P(t) = P0.
    """
    t = np.asarray(t)
    P = np.empty_like(t, dtype=float)

    mask_pre = t < t0
    mask_post = ~mask_pre

    # pre-activation: flat at P0
    P[mask_pre] = P0

    # post-activation: exponential relaxation to steady state
    if np.any(mask_post):
        P_ss = alpha / gamma
        dt = t[mask_post] - t0
        P[mask_post] = P_ss + (P0 - P_ss) * np.exp(-gamma * dt)

    return P


def phospho_velocity(t, alpha, gamma, t0, P0):
    """
    Velocity v(t) = dP/dt.

    For t < t0: 0
    For t >= t0: alpha - gamma * P(t)
    """
    t = np.asarray(t)
    v = np.zeros_like(t, dtype=float)

    mask_post = t >= t0
    if np.any(mask_post):
        P_post = phospho_model(t[mask_post], alpha, gamma, t0, P0)
        v[mask_post] = alpha - gamma * P_post

    return v


# ---------- 2. Fitting helpers ----------

def initial_guess(t, y):
    """Generate a reasonable initial guess for parameters."""
    t = np.asarray(t)
    y = np.asarray(y)

    y_min, y_max = np.nanmin(y), np.nanmax(y)
    amp = max(y_max - y_min, 1e-3)

    alpha0 = amp            # effective activation rate
    gamma0 = 0.01           # slow-ish decay by default
    t0_0   = np.median(t)   # activation onset somewhere in the middle
    P0_0   = y[t.argmin()]  # baseline at earliest time

    return alpha0, gamma0, t0_0, P0_0


def fit_one_site(times, values):
    """
    Fit kinetic model for a single phosphosite trajectory.

    Parameters
    ----------
    times : array-like
        Timepoints for this site (1D).
    values : array-like
        Log2-normalized intensities for this site (1D).

    Returns
    -------
    params : dict or None
        {'alpha', 'gamma', 't0', 'P0', 'r2', 'n_points'} or None if fit fails.
    """
    times = np.asarray(times, dtype=float)
    values = np.asarray(values, dtype=float)

    # Need enough unique timepoints
    if len(np.unique(times)) < 3:
        return None

    # Remove NaNs
    mask = np.isfinite(times) & np.isfinite(values)
    times = times[mask]
    values = values[mask]

    if len(times) < 3:
        return None

    # Initial guess and bounds
    p0 = initial_guess(times, values)
    min_t, max_t = float(np.min(times)), float(np.max(times))

    bounds_lower = [0.0, 1e-6, min_t, -np.inf]  # alpha, gamma, t0, P0
    bounds_upper = [np.inf, 10.0,  max_t, np.inf]

    try:
        popt, _ = curve_fit(
            phospho_model,
            times,
            values,
            p0=p0,
            bounds=(bounds_lower, bounds_upper),
            maxfev=10000
        )
        alpha, gamma, t0, P0 = popt
    except Exception:
        return None

    # Compute R^2
    y_pred = phospho_model(times, alpha, gamma, t0, P0)
    ss_res = np.sum((values - y_pred) ** 2)
    ss_tot = np.sum((values - np.mean(values)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan

    return {
        "alpha": alpha,
        "gamma": gamma,
        "t0": t0,
        "P0": P0,
        "r2": r2,
        "n_points": len(times),
    }


# ---------- 3. Main analysis pipeline ----------

def log_normalize(df, intensity_col="intensity"):
    """
    Log2-transform and per-sample median normalize intensities.
    Adds a column 'log_intensity_norm'.
    """
    df = df.copy()
    eps = 1e-3
    df["log_intensity"] = np.log2(df[intensity_col] + eps)

    # Per-sample median normalization by cell_line + time (or sample_id if you have it)
    df["group_id"] = df["cell_line"].astype(str) + "|" + df["time_min"].astype(str)
    medians = df.groupby("group_id")["log_intensity"].transform("median")
    df["log_intensity_norm"] = df["log_intensity"] - medians

    return df


def fit_ensemble(df):
    """
    Fit kinetic model per site across all cell lines (ensemble fit).

    Returns:
      params_df: DataFrame with one row per site_id
      vel_df:    DataFrame with velocities per (site_id, cell_line, time_min)
    """
    params_records = []
    vel_records = []

    for site_id, sub in df.groupby("site_id"):
        times = sub["time_min"].values
        vals = sub["log_intensity_norm"].values

        fit = fit_one_site(times, vals)
        if fit is None:
            continue

        # Store parameters
        params_records.append({
            "site_id": site_id,
            "alpha": fit["alpha"],
            "gamma": fit["gamma"],
            "t0": fit["t0"],
            "P0": fit["P0"],
            "r2": fit["r2"],
            "n_points": fit["n_points"],
        })

        # Compute velocities for each row in this site
        v = phospho_velocity(times, fit["alpha"], fit["gamma"], fit["t0"], fit["P0"])
        for (idx, row), vel_val in zip(sub.iterrows(), v):
            vel_records.append({
                "site_id": site_id,
                "cell_line": row["cell_line"],
                "time_min": row["time_min"],
                "velocity": vel_val,
                "log_intensity_norm": row["log_intensity_norm"],
            })

    params_df = pd.DataFrame(params_records)
    vel_df = pd.DataFrame(vel_records)

    return params_df, vel_df


def fit_per_cell_line(df):
    """
    Fit kinetic model per site × cell_line.

    Returns:
      params_df: DataFrame with one row per (site_id, cell_line)
      vel_df:    DataFrame with velocities per row.
    """
    params_records = []
    vel_records = []

    for (cell_line, site_id), sub in df.groupby(["cell_line", "site_id"]):
        times = sub["time_min"].values
        vals = sub["log_intensity_norm"].values

        fit = fit_one_site(times, vals)
        if fit is None:
            continue

        params_records.append({
            "cell_line": cell_line,
            "site_id": site_id,
            "alpha": fit["alpha"],
            "gamma": fit["gamma"],
            "t0": fit["t0"],
            "P0": fit["P0"],
            "r2": fit["r2"],
            "n_points": fit["n_points"],
        })

        v = phospho_velocity(times, fit["alpha"], fit["gamma"], fit["t0"], fit["P0"])
        for (idx, row), vel_val in zip(sub.iterrows(), v):
            vel_records.append({
                "cell_line": cell_line,
                "site_id": site_id,
                "time_min": row["time_min"],
                "velocity": vel_val,
                "log_intensity_norm": row["log_intensity_norm"],
            })

    params_df = pd.DataFrame(params_records)
    vel_df = pd.DataFrame(vel_records)

    return params_df, vel_df


# ---------- 4. CLI ----------

def main():
    parser = argparse.ArgumentParser(
        description="Estimate phosphosite / gene velocity from phosphoproteomics time series."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Input TSV/CSV with columns: site_id, cell_line, time, intensity.",
    )
    parser.add_argument(
        "--sep",
        default="\t",
        help="Field separator for input (default: tab). Use ',' for CSV.",
    )
    parser.add_argument(
        "--output-prefix",
        required=True,
        help="Prefix for output files.",
    )
    parser.add_argument(
        "--intensity-col",
        default="intensity",
        help="Name of the intensity column (default: 'intensity').",
    )

    args = parser.parse_args()

    print(f"[INFO] Reading input from {args.input}")
    df = pd.read_csv(args.input, sep=args.sep)

    required_cols = {"site_id", "cell_line", "time_min", args.intensity_col}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns in input: {missing}")

    # Ensure numeric time_min
    df["time_min"] = pd.to_numeric(df["time_min"], errors="coerce")
    df = df.dropna(subset=["time_min"])

    print("[INFO] Log-transforming and normalizing intensities...")
    df = log_normalize(df, intensity_col=args.intensity_col)

    # --- Ensemble fit ---
    print("[INFO] Fitting ensemble model (all cell lines pooled per site)...")
    ens_params, ens_vel = fit_ensemble(df)
    ens_params_file = f"{args.output_prefix}_ensemble_params.tsv"
    ens_vel_file = f"{args.output_prefix}_ensemble_velocity.tsv"
    ens_params.to_csv(ens_params_file, sep="\t", index=False)
    ens_vel.to_csv(ens_vel_file, sep="\t", index=False)
    print(f"[INFO] Wrote ensemble parameters to {ens_params_file}")
    print(f"[INFO] Wrote ensemble velocities to {ens_vel_file}")

    # --- Per-cell-line fit ---
    print("[INFO] Fitting per–cell-line models (site × cell_line)...")
    cl_params, cl_vel = fit_per_cell_line(df)
    cl_params_file = f"{args.output_prefix}_per_cell_line_params.tsv"
    cl_vel_file = f"{args.output_prefix}_per_cell_line_velocity.tsv"
    cl_params.to_csv(cl_params_file, sep="\t", index=False)
    cl_vel.to_csv(cl_vel_file, sep="\t", index=False)
    print(f"[INFO] Wrote per–cell-line parameters to {cl_params_file}")
    print(f"[INFO] Wrote per–cell-line velocities to {cl_vel_file}")

    print("[INFO] Done.")


if __name__ == "__main__":
    main()
