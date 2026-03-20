"""Tests for phospho_velocity.velocity.compute."""

import numpy as np
import pandas as pd
import pytest

from phospho_velocity.velocity.compute import VelocityEstimator


def _three_point_df(site_id="PROT1_S100", cell_line="ES2"):
    return pd.DataFrame(
        {
            "site_id": [site_id] * 3,
            "cell_line": [cell_line] * 3,
            "time_min": [0.0, 15.0, 60.0],
            "log2_intensity_norm": [10.0, 11.5, 12.0],
        }
    )


# ---------------------------------------------------------------------------
def test_estimator_gp_derivative_shape():
    est = VelocityEstimator(method="gp_derivative", grid_times=np.linspace(0, 60, 20))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([10.0, 11.5, 12.0]),
    )
    assert result["velocity"].shape == (20,)
    assert result["trajectory_mean"].shape == (20,)
    assert result["times"].shape == (20,)


def test_estimator_finite_difference_shape():
    est = VelocityEstimator(
        method="finite_difference", grid_times=np.linspace(0, 60, 20)
    )
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([10.0, 11.5, 12.0]),
    )
    assert result["velocity"].shape == (20,)


def test_estimator_invalid_method():
    with pytest.raises(ValueError):
        VelocityEstimator(method="not_a_method")


def test_estimate_all_sites_returns_dataframe():
    df = _three_point_df()
    est = VelocityEstimator(
        method="finite_difference", grid_times=np.linspace(0, 60, 5)
    )
    vel_df = est.estimate_all_sites(df)
    assert isinstance(vel_df, pd.DataFrame)
    assert "velocity" in vel_df.columns
    assert "site_id" in vel_df.columns
    assert "cell_line" in vel_df.columns
    assert "time_min" in vel_df.columns


def test_estimate_all_sites_multi_group():
    df = pd.concat(
        [
            _three_point_df("PROT1_S100", "ES2"),
            _three_point_df("PROT2_T200", "ES2"),
            _three_point_df("PROT1_S100", "KOC7C"),
        ]
    )
    est = VelocityEstimator(
        method="finite_difference", grid_times=np.linspace(0, 60, 5)
    )
    vel_df = est.estimate_all_sites(df)
    groups = vel_df.groupby(["site_id", "cell_line"]).ngroups
    assert groups == 3


def test_estimate_site_velocity_with_nans():
    est = VelocityEstimator(method="gp_derivative", grid_times=np.linspace(0, 60, 10))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([np.nan, 11.5, 12.0]),
    )
    # With 2 valid points GP should still fit
    assert result["velocity"].shape == (10,)


def test_estimate_site_all_nan_values():
    est = VelocityEstimator(method="gp_derivative", grid_times=np.linspace(0, 60, 10))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([np.nan, np.nan, np.nan]),
    )
    assert np.all(np.isnan(result["velocity"]))
