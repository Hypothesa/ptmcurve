"""
GP derivative kernel for analytical velocity estimation.

Provides the :class:`GPDerivative` class, which computes the posterior mean
and variance of ``df/dt`` at arbitrary prediction times using the analytical
derivative of the Matérn 5/2 covariance kernel — no finite differences.

Dependencies: NumPy and SciPy only (no PyMC required).
"""

import logging
from typing import Tuple

import numpy as np
from scipy import linalg

logger = logging.getLogger(__name__)

_SQRT5 = np.sqrt(5.0)


class GPDerivative:
    """Analytical GP derivative for Matérn 5/2 kernel.

    Computes the joint GP over ``(f, df/dt)`` by conditioning on noisy
    observations of ``f`` and using the cross-covariance between ``f`` and
    ``df/dt`` derived analytically from the Matérn 5/2 kernel.

    Parameters
    ----------
    length_scale : float
        Kernel length-scale ℓ in the same units as the time axis (default
        30 min).
    signal_var : float
        Signal variance ``σ_f²`` (default 1.0).
    noise_var : float
        Intrinsic GP noise variance ``σ_n²`` added to the diagonal of the
        observation covariance (default 1e-6).  Per-observation noise is
        passed separately via ``sigma_obs`` in :meth:`fit_and_predict_velocity`.
    """

    def __init__(
        self,
        length_scale: float = 30.0,
        signal_var: float = 1.0,
        noise_var: float = 1e-6,
    ) -> None:
        self.length_scale = float(length_scale)
        self.signal_var = float(signal_var)
        self.noise_var = float(noise_var)

    # ------------------------------------------------------------------
    # Kernel and its analytical derivatives
    # ------------------------------------------------------------------

    def _k(self, t: np.ndarray, tp: np.ndarray) -> np.ndarray:
        """Matérn 5/2 covariance ``k(t, t')``.

        Parameters
        ----------
        t : ndarray, shape (n,) or scalar
        tp : ndarray, shape (m,) or scalar

        Returns
        -------
        ndarray, shape (n, m)
        """
        t = np.atleast_1d(np.asarray(t, dtype=float))
        tp = np.atleast_1d(np.asarray(tp, dtype=float))
        d = t[:, None] - tp[None, :]  # (n, m)
        r = np.abs(d) / self.length_scale
        return (
            self.signal_var
            * (1.0 + _SQRT5 * r + (5.0 / 3.0) * r**2)
            * np.exp(-_SQRT5 * r)
        )

    def _dk_dt(self, t: np.ndarray, tp: np.ndarray) -> np.ndarray:
        """First partial ``∂k/∂t`` (derivative wrt the *first* argument).

        ``∂k/∂t = -σ_f² · (5(t-t') / (3ℓ²)) · (1 + √5·r) · exp(-√5·r)``

        where ``r = |t-t'| / ℓ``.

        Parameters
        ----------
        t : ndarray, shape (n,)
        tp : ndarray, shape (m,)

        Returns
        -------
        ndarray, shape (n, m)
        """
        t = np.atleast_1d(np.asarray(t, dtype=float))
        tp = np.atleast_1d(np.asarray(tp, dtype=float))
        d = t[:, None] - tp[None, :]  # (n, m), signed
        r = np.abs(d) / self.length_scale
        return (
            -self.signal_var
            * (5.0 * d / (3.0 * self.length_scale**2))
            * (1.0 + _SQRT5 * r)
            * np.exp(-_SQRT5 * r)
        )

    def _dk_dtp(self, t: np.ndarray, tp: np.ndarray) -> np.ndarray:
        """First partial ``∂k/∂t'`` (derivative wrt the *second* argument).

        By the antisymmetry of the signed difference ``(t-t')``:
        ``∂k/∂t' = -∂k/∂t``.

        Parameters
        ----------
        t : ndarray, shape (n,)
        tp : ndarray, shape (m,)

        Returns
        -------
        ndarray, shape (n, m)
        """
        return -self._dk_dt(t, tp)

    def _d2k_dtdtp(self, t: np.ndarray, tp: np.ndarray) -> np.ndarray:
        """Mixed partial ``∂²k / ∂t ∂t'``.

        ``∂²k/∂t∂t' = σ_f² · (5/(3ℓ²)) · (1 + √5·r - 5r²) · exp(-√5·r)``

        Parameters
        ----------
        t : ndarray, shape (n,)
        tp : ndarray, shape (m,)

        Returns
        -------
        ndarray, shape (n, m)
        """
        t = np.atleast_1d(np.asarray(t, dtype=float))
        tp = np.atleast_1d(np.asarray(tp, dtype=float))
        d = t[:, None] - tp[None, :]
        r = np.abs(d) / self.length_scale
        return (
            self.signal_var
            * (5.0 / (3.0 * self.length_scale**2))
            * (1.0 + _SQRT5 * r - 5.0 * r**2)
            * np.exp(-_SQRT5 * r)
        )

    # ------------------------------------------------------------------
    # Velocity prediction
    # ------------------------------------------------------------------

    def fit_and_predict_velocity(
        self,
        t_obs: np.ndarray,
        y_obs: np.ndarray,
        sigma_obs: np.ndarray,
        t_pred: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Compute posterior velocity (``df/dt``) at *t_pred*.

        Conditions the joint GP over ``(f, df/dt)`` on the noisy observations
        ``y_obs`` at ``t_obs``, returning the posterior mean and standard
        deviation of the derivative at ``t_pred``.

        Parameters
        ----------
        t_obs : array-like, shape (n,)
            Observation times (non-NaN entries only).
        y_obs : array-like, shape (n,)
            Observed values (non-NaN entries only).
        sigma_obs : array-like, shape (n,)
            Per-observation noise standard deviation.
        t_pred : array-like, shape (m,)
            Prediction times.

        Returns
        -------
        velocity_mean : ndarray, shape (m,)
            Posterior mean of ``df/dt`` at each ``t_pred``.
        velocity_std : ndarray, shape (m,)
            Posterior standard deviation of ``df/dt`` at each ``t_pred``.
        """
        t_obs = np.asarray(t_obs, dtype=float)
        y_obs = np.asarray(y_obs, dtype=float)
        sigma_obs = np.asarray(sigma_obs, dtype=float)
        t_pred = np.asarray(t_pred, dtype=float)

        n = len(t_obs)
        m = len(t_pred)

        if n < 2:
            nan = np.full(m, np.nan)
            return nan, nan

        # K11: cov(f(t_obs), f(t_obs)) + noise
        K11 = self._k(t_obs, t_obs)  # (n, n)
        K11 += np.diag(sigma_obs**2 + self.noise_var)

        # K12: cov(f(t_obs), f'(t_pred)) = ∂k/∂t' evaluated at (t_obs, t_pred)
        K12 = self._dk_dtp(t_obs, t_pred)  # (n, m)

        # K22: cov(f'(t_pred), f'(t_pred))
        K22 = self._d2k_dtdtp(t_pred, t_pred)  # (m, m)

        # Stable solve: K11_inv @ K12 via Cholesky
        try:
            L = linalg.cholesky(K11, lower=True)
            alpha = linalg.cho_solve((L, True), y_obs)  # (n,)
            # K11_inv @ K12 via two triangular solves
            v = linalg.solve_triangular(L, K12, lower=True)  # (n, m)
        except linalg.LinAlgError:
            # Fallback to general solver if Cholesky fails
            logger.warning("Cholesky decomposition failed; using lstsq fallback.")
            alpha = np.linalg.lstsq(K11, y_obs, rcond=None)[0]
            v = np.linalg.lstsq(K11, K12, rcond=None)[0]
            # Compute vel_std from K22 - K12.T @ K11_inv @ K12
            vel_mean = K12.T @ alpha
            vel_cov = K22 - K12.T @ v
            vel_std = np.sqrt(np.maximum(np.diag(vel_cov), 0.0))
            return vel_mean, vel_std

        # Posterior mean: K12.T @ K11^{-1} @ y_obs
        vel_mean: np.ndarray = K12.T @ alpha  # (m,)

        # Posterior covariance: K22 - K12.T @ K11^{-1} @ K12
        vel_cov: np.ndarray = K22 - v.T @ v  # (m, m)
        vel_std: np.ndarray = np.sqrt(np.maximum(np.diag(vel_cov), 0.0))

        return vel_mean, vel_std
