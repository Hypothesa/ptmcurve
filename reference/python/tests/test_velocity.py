"""Tests for phospho_velocity.velocity.compute."""

import numpy as np
import pandas as pd

from phospho_velocity.velocity.compute import VelocityEstimator
from phospho_velocity.network.kinase_substrate import KinaseSubstrateNetwork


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
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 20))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([10.0, 11.5, 12.0]),
    )
    assert result["velocity"].shape == (20,)
    assert result["trajectory_mean"].shape == (20,)
    assert result["times"].shape == (20,)


def test_estimate_all_sites_returns_dataframe():
    df = _three_point_df()
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 5))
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
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 5))
    vel_df = est.estimate_all_sites(df)
    groups = vel_df.groupby(["site_id", "cell_line"]).ngroups
    assert groups == 3


def test_estimate_site_velocity_with_nans():
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 10))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([np.nan, 11.5, 12.0]),
    )
    # With 2 valid points GP should still fit
    assert result["velocity"].shape == (10,)


def test_estimate_site_all_nan_values():
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 10))
    result = est.estimate_site_velocity(
        np.array([0.0, 15.0, 60.0]),
        np.array([np.nan, np.nan, np.nan]),
    )
    assert np.all(np.isnan(result["velocity"]))


# ---------------------------------------------------------------------------
# Network-prior hyperparameter tests
# ---------------------------------------------------------------------------


def _make_toy_network() -> KinaseSubstrateNetwork:
    """Build a small network where site_a has one kinase and site_b has none."""
    net = KinaseSubstrateNetwork()
    net._site_to_kinases["site_a"] = ["KINASE1"]
    net._kinase_to_substrates["KINASE1"] = ["site_a"]
    net._scores[("KINASE1", "site_a")] = 1.0
    # site_b has no kinases (orphan)
    return net


def test_site_hyperparams_no_network_returns_defaults():
    """Without a network both sites get identical (default) hyperparameters."""
    est = VelocityEstimator(length_scale=30.0, signal_var=1.0)
    ls_a, sv_a = est._site_hyperparams("site_a")
    ls_b, sv_b = est._site_hyperparams("site_b")
    assert ls_a == 30.0
    assert sv_a == 1.0
    assert ls_a == ls_b
    assert sv_a == sv_b


def test_site_hyperparams_with_network_differ_between_sites():
    """With a toy network, connected vs. orphan sites get different signal_var."""
    net = _make_toy_network()
    est = VelocityEstimator(
        length_scale=30.0, signal_var=1.0, network=net, prior_strength=1.0
    )

    # site_a has at least one kinase in the network, so its signal_var should stay
    # closer to the base value, while the orphan site_b should receive a larger
    # signal_var (less connectivity → weaker regularization). We only assert that
    # these per-site signal_var values differ, not any particular numeric values.
    _, sv_a = est._site_hyperparams("site_a")
    _, sv_b = est._site_hyperparams("site_b")
    assert sv_a != sv_b
    # Orphan site should have *larger* signal_var than the connected site
    assert sv_b > sv_a


def test_no_network_produces_identical_velocities_for_identical_data():
    """Two sites with the same data and no network should yield the same velocities."""
    data = {
        "times": np.array([0.0, 15.0, 60.0]),
        "values": np.array([10.0, 11.5, 12.0]),
    }
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 10))
    r_a = est.estimate_site_velocity(**data)
    r_b = est.estimate_site_velocity(**data)
    np.testing.assert_array_equal(r_a["velocity"], r_b["velocity"])


def test_estimate_all_sites_with_network():
    """estimate_all_sites runs without errors when a network is provided."""
    net = _make_toy_network()
    df = pd.concat(
        [
            _three_point_df("site_a", "ES2"),
            _three_point_df("site_b", "ES2"),
        ]
    )
    est = VelocityEstimator(grid_times=np.linspace(0, 60, 5), network=net)
    vel_df = est.estimate_all_sites(df)
    assert isinstance(vel_df, pd.DataFrame)
    assert set(vel_df["site_id"].unique()) == {"site_a", "site_b"}


def test_backwards_compatibility_no_network():
    """VelocityEstimator() without network keyword still works as before."""
    est = VelocityEstimator()
    assert est.network is None
    assert est.base_length_scale == 30.0
    assert est.base_signal_var == 1.0
    # Backward-compatible property aliases
    assert est.length_scale == est.base_length_scale
    assert est.signal_var == est.base_signal_var
