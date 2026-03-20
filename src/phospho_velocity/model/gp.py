"""
Gaussian Process latent trajectory model.

Fits a GP with RBF + WhiteKernel to (time, log2_intensity) pairs and provides
posterior mean trajectory and numerical velocity (first derivative) via central
finite differences.
"""
import logging
from typing import Optional, Tuple

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel

logger = logging.getLogger(__name__)


class PhosphositeGP:
    """GP surrogate for a single phosphosite trajectory.

    Parameters
    ----------
    length_scale : float
        Initial length-scale for the RBF kernel (in minutes).
    noise_level : float
        Initial noise level for the WhiteKernel.
    normalize_y : bool
        Whether to normalize the target variable before fitting.
    """

    def __init__(
        self,
        length_scale: float = 30.0,
        noise_level: float = 0.5,
        normalize_y: bool = True,
    ) -> None:
        self.length_scale = length_scale
        self.noise_level = noise_level
        self.normalize_y = normalize_y
        self._gp: Optional[GaussianProcessRegressor] = None
        self._is_fitted: bool = False

    # ------------------------------------------------------------------
    def fit(self, times: np.ndarray, values: np.ndarray) -> "PhosphositeGP":
        """Fit GP to observed (time, log2_intensity) pairs.

        Non-finite values are silently removed before fitting.

        Parameters
        ----------
        times : array-like, shape (n,)
        values : array-like, shape (n,)

        Returns
        -------
        self
        """
        times = np.asarray(times, dtype=float)
        values = np.asarray(values, dtype=float)

        mask = np.isfinite(times) & np.isfinite(values)
        t_clean = times[mask]
        v_clean = values[mask]

        if len(t_clean) < 2:
            logger.warning("Fewer than 2 valid points; GP will not be fitted.")
            self._is_fitted = False
            return self

        kernel = 1.0 * RBF(length_scale=self.length_scale) + WhiteKernel(
            noise_level=self.noise_level
        )
        self._gp = GaussianProcessRegressor(
            kernel=kernel,
            normalize_y=self.normalize_y,
            n_restarts_optimizer=3,
        )
        self._gp.fit(t_clean.reshape(-1, 1), v_clean)
        self._is_fitted = True
        return self

    # ------------------------------------------------------------------
    def predict(
        self, grid_times: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Posterior mean and std at *grid_times*.

        Parameters
        ----------
        grid_times : array-like, shape (m,)

        Returns
        -------
        mean : ndarray, shape (m,)
        std : ndarray, shape (m,)
        """
        grid_times = np.asarray(grid_times, dtype=float)
        if not self._is_fitted or self._gp is None:
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        mean, std = self._gp.predict(grid_times.reshape(-1, 1), return_std=True)
        return mean, std

    # ------------------------------------------------------------------
    def predict_derivative(
        self, grid_times: np.ndarray, eps: float = 0.5
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Numerical velocity via central finite differences on GP posterior mean.

        v(t) = (f(t + eps) - f(t - eps)) / (2 * eps)

        Parameters
        ----------
        grid_times : array-like, shape (m,)
        eps : float
            Step size for finite differences (in minutes).

        Returns
        -------
        dmean : ndarray, shape (m,)
            Derivative of posterior mean.
        dstd : ndarray, shape (m,)
            Propagated uncertainty (approximate).
        """
        grid_times = np.asarray(grid_times, dtype=float)
        if not self._is_fitted or self._gp is None:
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        mean_fwd, std_fwd = self.predict(grid_times + eps)
        mean_bwd, std_bwd = self.predict(grid_times - eps)

        dmean = (mean_fwd - mean_bwd) / (2.0 * eps)
        dstd = np.sqrt(std_fwd**2 + std_bwd**2) / (2.0 * eps)
        return dmean, dstd
