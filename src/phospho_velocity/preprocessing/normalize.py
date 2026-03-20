"""
Preprocessing and normalization utilities.

Implements log2 transformation, per-sample median normalization, log-fold-change
computation, and missingness handling for phosphoproteomics time-course data.
"""
import logging
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# Default time map: (cell_line, replicate) → time in minutes
DEFAULT_TIME_MAP: Dict[Tuple[str, int], float] = {
    ("ES2", 1): 0.0,
    ("ES2", 2): 15.0,
    ("ES2", 3): 60.0,
    ("KOC7C", 1): 0.0,
    ("KOC7C", 2): 15.0,
    ("KOC7C", 3): 60.0,
    ("OVAS", 1): 0.0,
    ("OVAS", 2): 15.0,
    ("OVAS", 3): 60.0,
    ("OVISE", 1): 0.0,
    ("OVISE", 2): 15.0,
    ("OVISE", 3): 60.0,
    ("OVSAYO", 1): 0.0,
    ("OVSAYO", 2): 15.0,
    ("OVSAYO", 3): 60.0,
    ("TOV21", 1): 0.0,
    ("TOV21", 2): 15.0,
    ("TOV21", 3): 60.0,
}


def assign_time(
        df: pd.DataFrame,
        time_map: Optional[Dict[Tuple[str, int], float]] = None,
) -> pd.DataFrame:
    """Add ``time_min`` column from cell_line + replicate mapping.

    Parameters
    ----------
    df : pd.DataFrame
        Long-format DataFrame with ``cell_line`` and ``replicate`` columns.
    time_map : dict, optional
        Mapping ``(cell_line, replicate) → time_min``. Defaults to
        :data:`DEFAULT_TIME_MAP`.

    Returns
    -------
    pd.DataFrame
        Copy of *df* with added ``time_min`` column.
    """
    if time_map is None:
        time_map = DEFAULT_TIME_MAP
    out = df.copy()
    out["time_min"] = out.apply(
        lambda r: time_map.get((r["cell_line"], int(r["replicate"])), np.nan),
        axis=1,
    )
    n_missing = out["time_min"].isna().sum()
    if n_missing:
        logger.warning("%d rows could not be mapped to a time point", n_missing)
    return out


def log2_transform(
        df: pd.DataFrame,
        intensity_col: str = "intensity",
        pseudocount: float = 1.0,
) -> pd.DataFrame:
    out = df.copy()
    intensity = pd.to_numeric(out[intensity_col], errors="coerce")
    out["log2_intensity"] = np.where(
        intensity.notna(),
        np.log2(intensity + pseudocount),
        np.nan,
    )
    return out


def median_normalize(
        df: pd.DataFrame,
        value_col: str = "log2_intensity",
        group_cols: Optional[list[str]] = None,
) -> pd.DataFrame:
    """
    Median-center per cell_line (default), preserving global scale.
    """

    out = df.copy()

    if group_cols is None:
        group_cols = ["cell_line"]

    x = pd.to_numeric(out[value_col], errors="coerce")

    # Global median
    global_median = float(x.median(skipna=True))

    # Per-group median
    group_medians = (
        x.groupby(out[group_cols].apply(tuple, axis=1))
        .transform("median")
    )

    norm_col = f"{value_col}_norm"

    out[norm_col] = np.where(
        x.notna(),
        x - group_medians + global_median,
        np.nan,
    )

    return out


def compute_log_fold_change(
        df: pd.DataFrame,
        value_col: str = "log2_intensity",
        baseline_time: float = 0.0,
) -> pd.DataFrame:
    """Compute log2 fold-change vs. baseline time per (site_id, cell_line).

    Parameters
    ----------
    df : pd.DataFrame
        Long-format DataFrame with ``time_min``, ``site_id``, and ``cell_line``
        columns.
    value_col : str
        Column with log2 intensity values.
    baseline_time : float
        Time point to use as baseline (default 0.0).

    Returns
    -------
    pd.DataFrame
        Copy of *df* with ``log2FC`` column added.
    """
    out = df.copy()

    baseline = (
        out[out["time_min"] == baseline_time]
        .groupby(["site_id", "cell_line"])[value_col]
        .mean()
        .rename("baseline_val")
    )

    out = out.join(baseline, on=["site_id", "cell_line"])
    out["log2FC"] = np.where(
        out[value_col].notna() & out["baseline_val"].notna(),
        out[value_col] - out["baseline_val"],
        np.nan,
    )
    out = out.drop(columns=["baseline_val"])
    return out


def handle_missingness(
        df: pd.DataFrame,
        value_col: str = "log2_intensity",
        strategy: str = "keep",
) -> pd.DataFrame:
    valid = {"keep", "zero", "interpolate"}
    if strategy not in valid:
        raise ValueError(f"strategy must be one of {valid}, got {strategy!r}")

    out = df.copy()

    if strategy == "keep":
        return out

    if strategy == "zero":
        out[value_col] = pd.to_numeric(out[value_col], errors="coerce").fillna(0.0)
        return out

    if strategy == "interpolate":
        if "time_min" not in out.columns:
            raise ValueError("'time_min' column required for interpolation strategy.")

        out = out.sort_values(["site_id", "cell_line", "time_min"]).copy()
        x = pd.to_numeric(out[value_col], errors="coerce")

        def interp_group(s: pd.Series) -> pd.Series:
            # Only interpolate when at least 2 observed points exist
            if s.notna().sum() < 2:
                return s
            return s.interpolate(method="linear", limit_direction="both")

        out[value_col] = (
            x.groupby([out["site_id"], out["cell_line"]], dropna=False)
            .transform(interp_group)
        )
        return out
