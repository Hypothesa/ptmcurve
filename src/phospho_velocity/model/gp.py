import logging
from typing import Optional, Tuple

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern
from sklearn.exceptions import ConvergenceWarning

import warnings

warnings.filterwarnings("ignore", category=ConvergenceWarning)

logger = logging.getLogger(__name__)


class PhosphositeGP:
    """GP surrogate for a single phosphosite trajectory.

    Incorporates observation uncertainty directly (heteroscedastic noise)
    and uses a Matérn 5/2 kernel which is better suited for biochemical dynamics.

    Parameters
    ----------
    length_scale : float
        Initial length-scale for the Matérn kernel (in minutes).
    normalize_y : bool
        Whether to normalize the target variable before fitting.
    """

    def __init__(
            self,
            length_scale: float = 30.0,
            normalize_y: bool = True,
    ) -> None:
        self.length_scale = length_scale
        self.normalize_y = normalize_y
        self._gp: Optional[GaussianProcessRegressor] = None
        self._is_fitted: bool = False

    # ------------------------------------------------------------------
    def fit(
            self,
            times: np.ndarray,
            values: np.ndarray,
            uncertainties: Optional[np.ndarray] = None
    ) -> "PhosphositeGP":
        """Fit GP to observed (time, log2_intensity) pairs.

        Non-finite values are silently removed before fitting.

        Parameters
        ----------
        times : array-like, shape (n,)
        values : array-like, shape (n,)
        uncertainties : array-like, shape (n,), optional
            Standard deviations of the observations. If provided, they are 
            squared and passed as the `alpha` parameter for heteroscedastic noise.

        Returns
        -------
        self
        """
        times = np.asarray(times, dtype=float)
        values = np.asarray(values, dtype=float)

        # Create mask for valid time and value points
        mask = np.isfinite(times) & np.isfinite(values)

        # If uncertainties are provided, also mask out NaNs in uncertainties
        if uncertainties is not None:
            uncertainties = np.asarray(uncertainties, dtype=float)
            mask = mask & np.isfinite(uncertainties)

        t_clean = times[mask]
        v_clean = values[mask]

        if len(t_clean) < 2:
            logger.warning("Fewer than 2 valid points; GP will not be fitted.")
            self._is_fitted = False
            return self

        # Determine heteroscedastic noise variance (alpha)
        if uncertainties is not None:
            u_clean = uncertainties[mask]
            alpha = np.square(u_clean)  # GP alpha expects variance, so square the std dev
        else:
            alpha = 1e-5  # Fallback to a tiny fixed noise floor

        # Matérn 5/2 kernel relaxes the infinite-smoothness assumption of RBF
        kernel = 1.0 * Matern(
            length_scale=self.length_scale,
            length_scale_bounds=(20.0, 100.0),
            nu=2.5
        )

        self._gp = GaussianProcessRegressor(
            kernel=kernel,
            alpha=alpha,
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
        # ... (Keep your existing predict logic exactly as is) ...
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
        # ... (Keep your existing predict_derivative logic exactly as is) ...
        grid_times = np.asarray(grid_times, dtype=float)
        if not self._is_fitted or self._gp is None:
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        mean_fwd, std_fwd = self.predict(grid_times + eps)
        mean_bwd, std_bwd = self.predict(grid_times - eps)

        dmean = (mean_fwd - mean_bwd) / (2.0 * eps)
        dstd = np.sqrt(std_fwd ** 2 + std_bwd ** 2) / (2.0 * eps)
        return dmean, dstd
