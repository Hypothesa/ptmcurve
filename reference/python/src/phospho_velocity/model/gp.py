import logging
from typing import Optional, Tuple, List

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern
from sklearn.exceptions import ConvergenceWarning
from joblib import Parallel, delayed
from tqdm import tqdm
import warnings

warnings.filterwarnings("ignore", category=ConvergenceWarning)

logger = logging.getLogger(__name__)


def _fit_single(
    times: np.ndarray,
    values: np.ndarray,
    uncertainties: Optional[np.ndarray],
    length_scale: float,
    normalize_y: bool,
) -> Tuple[Optional[GaussianProcessRegressor], bool]:
    """
    Module-level worker for parallel GP fitting.
    Returns (fitted_gp_or_None, is_fitted).
    Must be module-level (not a method) for joblib pickling.
    """
    times = np.asarray(times, dtype=float)
    values = np.asarray(values, dtype=float)

    mask = np.isfinite(times) & np.isfinite(values)
    if uncertainties is not None:
        uncertainties = np.asarray(uncertainties, dtype=float)
        mask = mask & np.isfinite(uncertainties)

    t_clean = times[mask]
    v_clean = values[mask]

    if len(t_clean) < 2:
        return None, False

    if uncertainties is not None:
        alpha = np.square(uncertainties[mask])
    else:
        alpha = 1e-5

    kernel = 1.0 * Matern(
        length_scale=length_scale,
        length_scale_bounds=(20.0, 100.0),
        nu=2.5,
    )
    gp = GaussianProcessRegressor(
        kernel=kernel,
        alpha=alpha,
        normalize_y=normalize_y,
        n_restarts_optimizer=3,
    )
    gp.fit(t_clean.reshape(-1, 1), v_clean)
    return gp, True


class PhosphositeGP:
    """GP surrogate for a single phosphosite trajectory.

    Incorporates observation uncertainty directly (heteroscedastic noise)
    and uses a Matérn 5/2 kernel which is better suited for biochemical
    dynamics.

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
        uncertainties: Optional[np.ndarray] = None,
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
        self._gp, self._is_fitted = _fit_single(
            times, values, uncertainties, self.length_scale, self.normalize_y
        )
        if not self._is_fitted:
            logger.warning("Fewer than 2 valid points; GP will not be fitted.")
        return self

    # ------------------------------------------------------------------
    def predict(self, grid_times: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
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
        grid_times = np.asarray(grid_times, dtype=float)
        if not self._is_fitted or self._gp is None:
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        mean_fwd, std_fwd = self.predict(grid_times + eps)
        mean_bwd, std_bwd = self.predict(grid_times - eps)

        dmean = (mean_fwd - mean_bwd) / (2.0 * eps)
        dstd = np.sqrt(std_fwd**2 + std_bwd**2) / (2.0 * eps)
        return dmean, dstd


# ---------------------------------------------------------------------------
# Batch parallel fitting — used by VelocityEstimator.estimate_all_sites
# ---------------------------------------------------------------------------


def fit_parallel(
    instances: List[PhosphositeGP],
    times_list: List[np.ndarray],
    values_list: List[np.ndarray],
    uncertainties_list: Optional[List[Optional[np.ndarray]]] = None,
    n_jobs: int = -1,
    desc: str = "Fitting GPs",
) -> List[PhosphositeGP]:
    """Fit a list of PhosphositeGP instances in parallel with a tqdm progress bar.

    The flow of every other method (predict, predict_derivative) is unchanged —
    this only replaces the sequential loop over .fit() calls.

    Parameters
    ----------
    instances : list of PhosphositeGP
        Pre-constructed GP objects (one per (site, cell_line) group).
    times_list : list of np.ndarray
        Time arrays, one per instance.
    values_list : list of np.ndarray
        Intensity arrays, one per instance.
    uncertainties_list : list of np.ndarray or None, optional
        Uncertainty arrays, one per instance. Pass None for the whole list
        to use the fixed noise floor for all.
    n_jobs : int
        Number of parallel jobs. -1 uses all available cores.
    desc : str
        tqdm bar label.

    Returns
    -------
    list of PhosphositeGP
        The same instances, each with _gp and _is_fitted populated.
    """
    n = len(instances)
    if uncertainties_list is None:
        uncertainties_list = [None] * n

    # Run all fits in parallel; wrap the input iterable with tqdm for the bar
    results: List[Tuple[Optional[GaussianProcessRegressor], bool]] = Parallel(
        n_jobs=n_jobs,
        prefer="threads",  # avoids pickle overhead; switch to "processes" if GIL-bound
    )(
        delayed(_fit_single)(t, v, u, inst.length_scale, inst.normalize_y)
        for inst, t, v, u in tqdm(
            zip(instances, times_list, values_list, uncertainties_list),
            total=n,
            desc=desc,
            unit="site",
        )
    )

    for inst, (gp, is_fitted) in zip(instances, results):
        inst._gp = gp
        inst._is_fitted = is_fitted
        if not is_fitted:
            logger.warning("GP not fitted for one site (< 2 valid points).")

    return instances
