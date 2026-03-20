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
    out = df.copy()

    if group_cols is None:
        group_cols = ["cell_line"]

    x = pd.to_numeric(out[value_col], errors="coerce")
    global_median = float(x.median(skipna=True))

    group_medians = (
        out.assign(_x=x)
           .groupby(group_cols, dropna=False)["_x"]
           .transform("median")
           .astype(float)
    )

    print("DEBUG value_col:", value_col)
    print("DEBUG dtype before numeric:", out[value_col].dtype)

    tmp = out[[value_col]].copy()
    print("DEBUG raw sample values:")
    print(tmp.head(10).to_dict(orient="records"))

    x = pd.to_numeric(out[value_col], errors="coerce")

    print("DEBUG dtype after numeric:", x.dtype)
    print("DEBUG x head:", x.head(10).tolist())
    print("DEBUG x.isna sum:", int(x.isna().sum()))

    group_medians = (
        out.assign(_x=x)
        .groupby(group_cols, dropna=False)["_x"]
        .transform("median")
        .astype(float)
    )

    print("DEBUG group_medians head:", group_medians.head(10).tolist())

    norm_col = f"{value_col}_norm"
    out[norm_col] = np.where(
        x.notna(),
        x - group_medians + float(x.median(skipna=True)),
        np.nan,
    )

    bad = out[x.isna() & out[norm_col].notna()]
    print("DEBUG bad rows after normalize:", len(bad))
    if len(bad):
        print(bad[[value_col, norm_col, "intensity", "cell_line", "replicate", "time_min"]].head(20).to_string())
        raise RuntimeError("Normalization leak detected")

    norm_col = f"{value_col}_norm"
    out[norm_col] = np.where(
        x.notna(),
        x - group_medians + global_median,
        np.nan,
    )

    bad = out[x.isna() & out[norm_col].notna()]
    if len(bad):
        raise RuntimeError(
            f"{len(bad)} rows have {norm_col} despite missing {value_col}"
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
    """Handle missing values in *value_col*.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing *value_col*.
    value_col : str
        Column with possibly missing values.
    strategy : str
        One of:

        * ``"keep"`` – do nothing (default).
        * ``"zero"`` – fill NaN with 0.
        * ``"interpolate"`` – linear interpolation within each
          (site_id, cell_line) group ordered by ``time_min``.

    Returns
    -------
    pd.DataFrame
        Processed copy of *df*.

    Raises
    ------
    ValueError
        If *strategy* is not one of the supported options.
    """
    valid = {"keep", "zero", "interpolate"}
    if strategy not in valid:
        raise ValueError(f"strategy must be one of {valid}, got {strategy!r}")

    out = df.copy()

    if strategy == "keep":
        pass

    elif strategy == "zero":
        out[value_col] = out[value_col].fillna(0.0)

    elif strategy == "interpolate":
        if "time_min" not in out.columns:
            raise ValueError("'time_min' column required for interpolation strategy.")
        out = out.sort_values(["site_id", "cell_line", "time_min"])
        out[value_col] = (
            out.groupby(["site_id", "cell_line"])[value_col]
            .transform(lambda s: s.interpolate(method="linear", limit_direction="both"))
        )

    return out
