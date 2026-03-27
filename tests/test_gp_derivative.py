"""Tests for phospho_velocity.model.gp_derivative.GPDerivative."""

import numpy as np
import pytest
from scipy.optimize import approx_fprime

from phospho_velocity.model.gp_derivative import GPDerivative


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_gpd(length_scale: float = 10.0, signal_var: float = 1.0) -> GPDerivative:
    return GPDerivative(
        length_scale=length_scale, signal_var=signal_var, noise_var=1e-8
    )


def _dk_dt_numerical(
    gpd: GPDerivative, t: float, tp: float, eps: float = 1e-5
) -> float:
    """Numerical ∂k/∂t via scipy approx_fprime."""
    f = lambda x: gpd._k(np.array([x[0]]), np.array([tp])).flatten()[0]  # noqa: E731
    return float(approx_fprime([t], f, eps).item())


# ---------------------------------------------------------------------------
# Unit tests: _dk_dt against numerical gradient
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "t, tp, ell",
    [
        (0.0, 5.0, 10.0),
        (5.0, 0.0, 10.0),
        (2.0, 2.0, 10.0),
        (30.0, 10.0, 20.0),
        (-5.0, 5.0, 15.0),
    ],
)
def test_dk_dt_matches_numerical_gradient(t: float, tp: float, ell: float) -> None:
    """∂k/∂t (analytical) must match numerical gradient to relative error < 1e-5."""
    gpd = _make_gpd(length_scale=ell, signal_var=2.0)
    analytical = float(gpd._dk_dt(np.array([t]), np.array([tp])).item())
    numerical = _dk_dt_numerical(gpd, t, tp)
    # When both values are near zero (e.g. t == t'), check absolute error
    if abs(numerical) < 1e-6:
        assert abs(analytical) < 1e-6, (
            f"t={t}, t'={tp}, ell={ell}: analytical={analytical:.2e} not near zero"
        )
    else:
        rel_err = abs(analytical - numerical) / abs(numerical)
        assert rel_err < 1e-5, (
            f"t={t}, t'={tp}, ell={ell}: analytical={analytical:.8f}, "
            f"numerical={numerical:.8f}, rel_err={rel_err:.2e}"
        )


# ---------------------------------------------------------------------------
# Unit tests: _d2k_dtdtp
# ---------------------------------------------------------------------------


def test_d2k_dtdtp_at_zero_distance() -> None:
    """At r=0, ∂²k/∂t∂t' = σ_f² · 5/(3ℓ²)."""
    ell = 10.0
    sigma_f2 = 2.0
    gpd = _make_gpd(length_scale=ell, signal_var=sigma_f2)
    expected = sigma_f2 * 5.0 / (3.0 * ell**2)
    result = float(gpd._d2k_dtdtp(np.array([0.0]), np.array([0.0])).item())
    assert abs(result - expected) < 1e-10, f"Got {result}, expected {expected}"


def test_d2k_dtdtp_symmetry() -> None:
    """∂²k/∂t∂t' must be symmetric: K(t, t') == K(t', t)."""
    gpd = _make_gpd(length_scale=15.0, signal_var=1.5)
    t = np.array([0.0, 5.0, 20.0])
    tp = np.array([3.0, 12.0, 7.0])
    K_forward = gpd._d2k_dtdtp(t, tp)
    K_backward = gpd._d2k_dtdtp(tp, t)
    np.testing.assert_allclose(K_forward, K_backward.T, atol=1e-12)


# ---------------------------------------------------------------------------
# Functional test: sinusoidal trajectory
# ---------------------------------------------------------------------------


def test_fit_and_predict_velocity_sinusoidal() -> None:
    """Velocity estimate should correlate r > 0.95 with the true derivative."""
    rng = np.random.default_rng(0)
    period = 10.0  # time units
    t_obs = np.linspace(0, 3 * period, 12)
    y_obs = np.sin(t_obs / period * 2 * np.pi) + rng.normal(0, 0.05, len(t_obs))
    sigma_obs = np.full(len(t_obs), 0.1)

    t_pred = np.linspace(0, 3 * period, 60)
    true_vel = (2 * np.pi / period) * np.cos(t_pred / period * 2 * np.pi)

    gpd = GPDerivative(length_scale=period * 0.5, signal_var=1.0, noise_var=1e-6)
    vel_mean, vel_std = gpd.fit_and_predict_velocity(t_obs, y_obs, sigma_obs, t_pred)

    assert vel_mean.shape == (len(t_pred),)
    assert vel_std.shape == (len(t_pred),)
    assert np.all(np.isfinite(vel_mean))

    # Pearson correlation between estimated and true velocity
    corr = float(np.corrcoef(vel_mean, true_vel)[0, 1])
    assert corr > 0.95, f"Velocity correlation with ground truth too low: r={corr:.3f}"


# ---------------------------------------------------------------------------
# Edge cases
# ---------------------------------------------------------------------------


def test_fit_and_predict_velocity_returns_nan_for_single_point() -> None:
    """With fewer than 2 observations, velocity should be all NaN."""
    gpd = GPDerivative(length_scale=10.0, signal_var=1.0)
    t_pred = np.linspace(0, 60, 20)
    vel_mean, vel_std = gpd.fit_and_predict_velocity(
        np.array([0.0]), np.array([1.0]), np.array([0.5]), t_pred
    )
    assert np.all(np.isnan(vel_mean))
    assert np.all(np.isnan(vel_std))


def test_fit_and_predict_velocity_std_non_negative() -> None:
    """Posterior standard deviation of velocity must be non-negative."""
    rng = np.random.default_rng(1)
    t_obs = np.linspace(0, 60, 6)
    y_obs = rng.normal(0, 1, 6)
    sigma_obs = np.full(6, 0.5)
    t_pred = np.linspace(0, 60, 30)

    gpd = GPDerivative(length_scale=20.0, signal_var=1.0, noise_var=1e-6)
    _, vel_std = gpd.fit_and_predict_velocity(t_obs, y_obs, sigma_obs, t_pred)
    assert np.all(vel_std >= 0), "Velocity std contains negative values"
