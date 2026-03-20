"""Tests for phospho_velocity.model.gp and observation."""

import numpy as np

from phospho_velocity.model.gp import PhosphositeGP
from phospho_velocity.model.observation import (
    ObservationModel,
    peptide_log_ratio_uncertainty,
)


# ---------------------------------------------------------------------------
# PhosphositeGP
# ---------------------------------------------------------------------------
def _synthetic_data(n=10):
    rng = np.random.default_rng(0)
    times = np.linspace(0, 60, n)
    values = np.sin(times / 20.0) + rng.normal(0, 0.1, n)
    return times, values


def test_gp_fit_predict_shape():
    times, values = _synthetic_data()
    gp = PhosphositeGP()
    gp.fit(times, values)
    grid = np.linspace(0, 60, 50)
    mean, std = gp.predict(grid)
    assert mean.shape == (50,)
    assert std.shape == (50,)


def test_gp_predict_std_positive():
    times, values = _synthetic_data()
    gp = PhosphositeGP()
    gp.fit(times, values)
    grid = np.linspace(0, 60, 20)
    _, std = gp.predict(grid)
    assert np.all(std >= 0)


def test_gp_predict_derivative_shape():
    times, values = _synthetic_data()
    gp = PhosphositeGP()
    gp.fit(times, values)
    grid = np.linspace(0, 60, 30)
    dmean, dstd = gp.predict_derivative(grid)
    assert dmean.shape == (30,)
    assert dstd.shape == (30,)


def test_gp_insufficient_points_returns_nan():
    gp = PhosphositeGP()
    gp.fit(np.array([0.0]), np.array([1.0]))
    grid = np.linspace(0, 60, 10)
    mean, std = gp.predict(grid)
    assert np.all(np.isnan(mean))


def test_gp_all_nan_values():
    gp = PhosphositeGP()
    gp.fit(np.array([0.0, 15.0, 60.0]), np.array([np.nan, np.nan, np.nan]))
    grid = np.linspace(0, 60, 10)
    mean, std = gp.predict(grid)
    assert np.all(np.isnan(mean))


# ---------------------------------------------------------------------------
# ObservationModel
# ---------------------------------------------------------------------------
def test_log_likelihood_scalar():
    model = ObservationModel()
    ll = model.log_likelihood(1.0, 1.0, 1.0)
    # At the mean: ll = -0.5*log(2*pi) ≈ -0.9189
    assert abs(ll - (-0.5 * np.log(2 * np.pi))) < 1e-6


def test_log_likelihood_array():
    model = ObservationModel()
    obs = np.array([1.0, 2.0, 3.0])
    pred = np.array([1.0, 2.0, 3.0])
    sigma = np.array([1.0, 1.0, 1.0])
    ll = model.log_likelihood(obs, pred, sigma)
    assert ll.shape == (3,)
    # All at predicted mean; all equal
    assert np.allclose(ll, ll[0])


# ---------------------------------------------------------------------------
# peptide_log_ratio_uncertainty
# ---------------------------------------------------------------------------
def test_uncertainty_at_high_locprob():
    sigma = peptide_log_ratio_uncertainty(1.0, min_sigma=0.1, max_sigma=2.0)
    assert abs(sigma - 0.1) < 1e-10


def test_uncertainty_at_low_locprob():
    sigma = peptide_log_ratio_uncertainty(0.0, min_sigma=0.1, max_sigma=2.0)
    assert abs(sigma - 2.0) < 1e-10


def test_uncertainty_clipping():
    sigma_low = peptide_log_ratio_uncertainty(-0.5)
    sigma_high = peptide_log_ratio_uncertainty(1.5)
    sigma_0 = peptide_log_ratio_uncertainty(0.0)
    sigma_1 = peptide_log_ratio_uncertainty(1.0)
    assert abs(sigma_low - sigma_0) < 1e-10
    assert abs(sigma_high - sigma_1) < 1e-10


def test_uncertainty_array():
    lp = np.array([0.0, 0.5, 1.0])
    sigma = peptide_log_ratio_uncertainty(lp)
    assert sigma.shape == (3,)
    assert sigma[0] > sigma[1] > sigma[2]
