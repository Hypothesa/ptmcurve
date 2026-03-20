"""Tests for phospho_velocity.preprocessing.normalize."""

import pytest
import numpy as np
import pandas as pd

from phospho_velocity.preprocessing.normalize import (
    assign_time,
    log2_transform,
    median_normalize,
    compute_log_fold_change,
    handle_missingness,
)


def _make_df():
    """Minimal long-format DataFrame."""
    rows = []
    for cl in ["ES2", "KOC7C"]:
        for rep in [1, 2, 3]:
            rows.append(
                {
                    "site_id": "PROT1_S100",
                    "cell_line": cl,
                    "replicate": rep,
                    "intensity": float((rep + 1) * 1000),
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
def test_assign_time_default():
    df = _make_df()
    out = assign_time(df)
    assert "time_min" in out.columns
    assert set(out["time_min"].dropna().unique()) == {0.0, 15.0, 60.0}


def test_assign_time_custom():
    df = _make_df()
    custom_map = {
        ("ES2", 1): 5.0,
        ("ES2", 2): 10.0,
        ("ES2", 3): 20.0,
        ("KOC7C", 1): 5.0,
        ("KOC7C", 2): 10.0,
        ("KOC7C", 3): 20.0,
    }
    out = assign_time(df, custom_map)
    assert out["time_min"].dropna().max() == 20.0


# ---------------------------------------------------------------------------
def test_log2_transform_basic():
    df = _make_df()
    out = log2_transform(df, "intensity", pseudocount=1.0)
    assert "log2_intensity" in out.columns
    expected = np.log2(df["intensity"] + 1.0)
    np.testing.assert_allclose(out["log2_intensity"].values, expected.values)


def test_log2_transform_nan_passthrough():
    df = _make_df()
    df.loc[0, "intensity"] = np.nan
    out = log2_transform(df, "intensity", pseudocount=1.0)
    assert np.isnan(out.loc[0, "log2_intensity"])


# ---------------------------------------------------------------------------
def test_median_normalize_shape():
    df = _make_df()
    df = log2_transform(df)
    out = median_normalize(df, "log2_intensity")
    assert "log2_intensity_norm" in out.columns
    assert len(out) == len(df)


def test_median_normalize_preserves_global_median():
    df = _make_df()
    df = log2_transform(df)
    out = median_normalize(df, "log2_intensity")
    global_med_before = df["log2_intensity"].median()
    global_med_after = out["log2_intensity_norm"].median()
    assert abs(global_med_after - global_med_before) < 1e-6


# ---------------------------------------------------------------------------
def test_compute_log_fold_change():
    df = _make_df()
    df = log2_transform(df)
    df = assign_time(df)
    out = compute_log_fold_change(df, "log2_intensity", baseline_time=0.0)
    assert "log2FC" in out.columns
    # Baseline rows should have log2FC == 0
    baseline = out[out["time_min"] == 0.0]
    np.testing.assert_allclose(baseline["log2FC"].values, 0.0, atol=1e-10)


# ---------------------------------------------------------------------------
def test_handle_missingness_keep():
    df = _make_df()
    df.loc[0, "intensity"] = np.nan
    df = log2_transform(df)
    out = handle_missingness(df, "log2_intensity", "keep")
    assert out["log2_intensity"].isna().any()


def test_handle_missingness_zero():
    df = _make_df()
    df.loc[0, "intensity"] = np.nan
    df = log2_transform(df)
    out = handle_missingness(df, "log2_intensity", "zero")
    assert not out["log2_intensity"].isna().any()
    assert out.loc[0, "log2_intensity"] == 0.0


def test_handle_missingness_interpolate():
    df = _make_df()
    df = log2_transform(df)
    df = assign_time(df)
    # Set the middle value to NaN (index 1 = 15 min)
    v_before = df.loc[0, "log2_intensity"]
    v_after = df.loc[2, "log2_intensity"]
    df.loc[1, "log2_intensity"] = np.nan
    out = handle_missingness(df, "log2_intensity", "interpolate")
    assert not out["log2_intensity"].isna().any()
    # Interpolated value should be between (or at) surrounding values
    interpolated = out.loc[1, "log2_intensity"]
    lo, hi = min(v_before, v_after), max(v_before, v_after)
    assert lo <= interpolated <= hi


def test_handle_missingness_invalid():
    df = _make_df()
    df = log2_transform(df)
    with pytest.raises(ValueError):
        handle_missingness(df, "log2_intensity", "bogus_strategy")
