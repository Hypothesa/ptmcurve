"""Tests for ObservationModel.fit_variance_model and sigma_from_model."""

import numpy as np
import pytest

from phospho_velocity.model.observation import ObservationModel


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _synthetic_log_ratios(n: int = 500, seed: int = 0) -> tuple:
    """Generate synthetic (log_ratios, sd_values) with known monotone relationship."""
    rng = np.random.default_rng(seed)
    # Log-ratios spread over [−4, 4]
    log_ratios = rng.uniform(-4, 4, n)
    # SD should grow with |log_ratio|
    sd_values = 0.1 + 0.2 * np.abs(log_ratios) + rng.normal(0, 0.02, n)
    sd_values = np.clip(sd_values, 1e-4, None)
    return log_ratios, sd_values


# ---------------------------------------------------------------------------
# fit_variance_model: basic
# ---------------------------------------------------------------------------


def test_fit_variance_model_sets_params() -> None:
    """After fitting, _variance_model_params should be a (A, B) tuple."""
    model = ObservationModel()
    lr, sd = _synthetic_log_ratios(600)
    model.fit_variance_model(lr, sd)
    assert model._variance_model_params is not None
    A, B = model._variance_model_params
    assert isinstance(A, float) and isinstance(B, float)


def test_fit_variance_model_switches_sigma_mode() -> None:
    """After fitting, sigma_mode should switch to 'variance_model'."""
    model = ObservationModel()
    assert model.sigma_mode == "locprob"
    lr, sd = _synthetic_log_ratios(600)
    model.fit_variance_model(lr, sd)
    assert model.sigma_mode == "variance_model"


def test_fit_variance_model_too_few_data_keeps_locprob() -> None:
    """With very few data points the mode should stay 'locprob'."""
    model = ObservationModel()
    # Only 5 points — not enough to form bins
    model.fit_variance_model(np.array([0.1, 0.5, -0.3, 1.0, -1.5]), np.ones(5) * 0.5)
    assert model.sigma_mode == "locprob"


# ---------------------------------------------------------------------------
# sigma_from_model: raises before fit
# ---------------------------------------------------------------------------


def test_sigma_from_model_raises_before_fit() -> None:
    model = ObservationModel()
    with pytest.raises(RuntimeError, match="not fitted"):
        model.sigma_from_model(1.0)


# ---------------------------------------------------------------------------
# sigma_from_model: monotonically non-decreasing in |log_ratio|
# ---------------------------------------------------------------------------


def test_sigma_from_model_monotone() -> None:
    """sigma_from_model must be non-decreasing as |log_ratio| increases."""
    model = ObservationModel()
    lr, sd = _synthetic_log_ratios(800)
    model.fit_variance_model(lr, sd)

    magnitudes = np.linspace(0.01, 5.0, 50)
    sigmas = np.array([model.sigma_from_model(m) for m in magnitudes])

    # Non-decreasing: each sigma should be >= previous
    diffs = np.diff(sigmas)
    assert np.all(diffs >= -1e-10), (
        f"sigma_from_model is not monotone; min diff = {diffs.min():.4f}"
    )


def test_sigma_from_model_scalar_vs_array() -> None:
    """scalar and array inputs should give consistent results."""
    model = ObservationModel()
    lr, sd = _synthetic_log_ratios(600)
    model.fit_variance_model(lr, sd)

    magnitudes = np.array([0.5, 1.0, 2.0])
    sigma_arr = model.sigma_from_model(magnitudes)
    sigma_scalars = np.array([model.sigma_from_model(float(m)) for m in magnitudes])
    np.testing.assert_allclose(sigma_arr, sigma_scalars, rtol=1e-10)


def test_sigma_from_model_positive() -> None:
    """All returned sigma values must be positive."""
    model = ObservationModel()
    lr, sd = _synthetic_log_ratios(600)
    model.fit_variance_model(lr, sd)

    magnitudes = np.linspace(0.01, 4.0, 30)
    sigmas = model.sigma_from_model(magnitudes)
    assert np.all(sigmas > 0), "sigma_from_model returned non-positive values"
