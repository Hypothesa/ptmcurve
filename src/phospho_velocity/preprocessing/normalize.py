"""
Preprocessing and normalization utilities.

Implements log2 transformation, per-sample median normalization, log-fold-change
computation, and missingness handling for phosphoproteomics time-course data.
"""

import logging
import warnings
from typing import Dict, Optional, Tuple, Union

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
    time_map: Union[
        None,
        Dict[Tuple[str, int], float],
        "TimeMap",  # noqa: F821 – forward reference
    ] = None,
    allow_missing: bool = False,
) -> pd.DataFrame:
    """Add ``time_min`` column from cell_line + replicate mapping.

    Parameters
    ----------
    df : pd.DataFrame
        Long-format DataFrame with ``cell_line`` and ``replicate`` columns.
    time_map : dict or :class:`~phospho_velocity.config.TimeMap`, optional
        Mapping ``(cell_line, replicate) → time_min``.

        * If a plain :class:`dict` is passed (legacy behaviour), it is used
          directly.
        * If a :class:`~phospho_velocity.config.TimeMap` is passed, its
          ``mapping`` attribute is used and the object's :meth:`validate`
          method is called to detect uncovered pairs.
        * If ``None``, :data:`DEFAULT_TIME_MAP` is used with a deprecation
          warning (PXD000901 hardcoded mapping).
    allow_missing : bool
        When ``True``, rows with no matching time point are kept with
        ``time_min = NaN`` and a warning is issued.  When ``False``
        (default), the same behaviour applies but a ``ValueError`` is raised
        if the *time_map* is a :class:`~phospho_velocity.config.TimeMap` and
        uncovered pairs exist.

    Returns
    -------
    pd.DataFrame
        Copy of *df* with added ``time_min`` column.
    """
    # Resolve the actual dict to use for lookup
    from ..config import TimeMap as TimeMapClass  # local import to avoid circular

    if time_map is None:
        warnings.warn(
            "assign_time: no time_map provided; falling back to the PXD000901 "
            "hardcoded mapping.  Pass a TimeMap object or a dict for portability.",
            DeprecationWarning,
            stacklevel=2,
        )
        mapping: Dict[Tuple[str, int], float] = DEFAULT_TIME_MAP
    elif isinstance(time_map, TimeMapClass):
        # Validate coverage
        uncovered = time_map.validate(df)
        if uncovered:
            msg = (
                f"TimeMap does not cover {len(uncovered)} (cell_line, replicate) "
                f"pair(s): {uncovered[:5]}{'...' if len(uncovered) > 5 else ''}"
            )
            if allow_missing:
                logger.warning("%s — those rows will have time_min=NaN.", msg)
            else:
                raise ValueError(msg)
        mapping = time_map.mapping
    else:
        mapping = time_map  # plain dict (legacy)

    out = df.copy()
    out["time_min"] = out.apply(
        lambda r: (
            np.nan
            if pd.isna(r["replicate"])
            else mapping.get((r["cell_line"], int(r["replicate"])), np.nan)
        ),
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
    group_medians = x.groupby(out[group_cols].apply(tuple, axis=1)).transform("median")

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

        out[value_col] = x.groupby(
            [out["site_id"], out["cell_line"]], dropna=False
        ).transform(interp_group)
        return out
