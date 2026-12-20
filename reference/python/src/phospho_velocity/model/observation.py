"""
Observation model for phosphopeptide log-ratios.

Based on the uncertainty propagation described in Robin et al. (2019):
the localization probability of a phosphosite determines how much uncertainty
is attributed to that measurement.
"""

import logging
from typing import Optional, Tuple, Union

import numpy as np

logger = logging.getLogger(__name__)


class ObservationModel:
    """Gaussian observation model for phosphopeptide log-ratios.

    The likelihood is:
        p(y | mu, sigma) = Normal(y; mu, sigma)

    Optionally, a Robin et al. 2019 Gamma-variance model can be fitted to
    empirical log-ratio data via :meth:`fit_variance_model`, after which
    :meth:`sigma_from_model` returns the predicted sigma for any log-ratio
    magnitude.

    Parameters
    ----------
    None
    """

    def __init__(self) -> None:
        self._variance_model_params: Optional[Tuple[float, float]] = None
        self.sigma_mode: str = "locprob"  # "locprob" or "variance_model"

    # ------------------------------------------------------------------
    def log_likelihood(
        self,
        observed: Union[float, np.ndarray],
        predicted: Union[float, np.ndarray],
        sigma: Union[float, np.ndarray],
    ) -> Union[float, np.ndarray]:
        """Gaussian log-likelihood.

        Parameters
        ----------
        observed : float or ndarray
            Observed log2 intensity or log-ratio values.
        predicted : float or ndarray
            Predicted values from the GP or ODE model.
        sigma : float or ndarray
            Observation noise standard deviation.

        Returns
        -------
        float or ndarray
            Log-likelihood value(s).
        """
        obs = np.asarray(observed, dtype=float)
        pred = np.asarray(predicted, dtype=float)
        sig = np.asarray(sigma, dtype=float)
        ll = -0.5 * np.log(2.0 * np.pi * sig**2) - 0.5 * ((obs - pred) / sig) ** 2
        return ll

    # ------------------------------------------------------------------
    def fit_variance_model(
        self,
        log_ratios: np.ndarray,
        sd_values: np.ndarray,
        min_bin_size: int = 20,
    ) -> None:
        """Fit a Robin et al. 2019 exponential variance model.

        Models the relationship between ``|log_ratio|`` and observed SD as:

        .. math::

            b(x) = A \\cdot \\exp(B \\cdot x), \\quad x = \\log(|\\text{log\\_ratio}| + \\varepsilon)

        where the parameters ``(A, B)`` are estimated by log-linear regression
        on per-bin median SDs.

        After calling this method, ``sigma_mode`` is automatically switched to
        ``"variance_model"`` and :meth:`sigma_from_model` is available.

        Parameters
        ----------
        log_ratios : ndarray, shape (N,)
            Observed peptide log-ratios.
        sd_values : ndarray, shape (N,)
            Corresponding observed standard deviations.
        min_bin_size : int
            Minimum number of data points per bin (default 20).
        """
        from scipy.stats import binned_statistic

        lr = np.asarray(log_ratios, dtype=float)
        sd = np.asarray(sd_values, dtype=float)

        # Keep only finite pairs
        valid = np.isfinite(lr) & np.isfinite(sd) & (sd > 0)
        lr = lr[valid]
        sd = sd[valid]

        if len(lr) < min_bin_size * 2:
            logger.warning(
                "Too few data points (%d) to fit variance model; keeping locprob mode.",
                len(lr),
            )
            return

        abs_lr = np.abs(lr)
        eps = 1e-8
        x = np.log(abs_lr + eps)

        # Determine number of bins such that each has >= min_bin_size points
        n_bins = max(2, len(lr) // min_bin_size)
        bin_edges = np.percentile(x, np.linspace(0, 100, n_bins + 1))
        # Ensure unique edges
        bin_edges = np.unique(bin_edges)
        if len(bin_edges) < 3:
            logger.warning(
                "Cannot form enough bins for variance model; keeping locprob mode."
            )
            return

        bin_medians, bin_centers, _ = binned_statistic(
            x, sd, statistic="median", bins=bin_edges
        )
        bin_x = 0.5 * (bin_edges[:-1] + bin_edges[1:])

        # Keep bins with valid median SD
        finite_mask = np.isfinite(bin_medians) & (bin_medians > 0)
        if finite_mask.sum() < 2:
            logger.warning(
                "Insufficient valid bins for variance model; keeping locprob mode."
            )
            return

        bx = bin_x[finite_mask]
        by = bin_medians[finite_mask]

        # Fit log(b) = log(A) + B*x by linear regression
        log_by = np.log(by)
        coeffs = np.polyfit(bx, log_by, 1)  # [B, log(A)]
        B = float(coeffs[0])
        A = float(np.exp(coeffs[1]))

        self._variance_model_params = (A, B)
        self.sigma_mode = "variance_model"
        logger.info("Fitted variance model: A=%.4f, B=%.4f", A, B)

    # ------------------------------------------------------------------
    def sigma_from_model(
        self, log_ratio: Union[float, np.ndarray]
    ) -> Union[float, np.ndarray]:
        """Predict sigma using the fitted exponential variance model.

        Requires :meth:`fit_variance_model` to have been called first.

        Parameters
        ----------
        log_ratio : float or ndarray
            Log-ratio magnitude(s) for which to predict sigma.

        Returns
        -------
        float or ndarray
            Predicted sigma value(s).

        Raises
        ------
        RuntimeError
            If :meth:`fit_variance_model` has not been called.
        """
        if self._variance_model_params is None:
            raise RuntimeError(
                "Variance model not fitted. Call fit_variance_model() first."
            )
        A, B = self._variance_model_params
        lr = np.asarray(log_ratio, dtype=float)
        abs_lr = np.abs(lr)
        eps = 1e-8
        x = np.log(abs_lr + eps)
        sigma = A * np.exp(B * x)
        return float(sigma) if sigma.ndim == 0 else sigma


def peptide_log_ratio_uncertainty(
    localization_prob: Union[float, np.ndarray],
    min_sigma: float = 0.1,
    max_sigma: float = 2.0,
) -> Union[float, np.ndarray]:
    """Map localization probability to observation uncertainty.

    High localization probability → low sigma (reliable measurement).
    Low localization probability → high sigma (uncertain measurement).

    sigma = max_sigma - (max_sigma - min_sigma) * localization_prob

    Parameters
    ----------
    localization_prob : float or ndarray
        Phosphosite localization probability in [0, 1].
    min_sigma : float
        Minimum uncertainty (at localization_prob = 1).
    max_sigma : float
        Maximum uncertainty (at localization_prob = 0).

    Returns
    -------
    float or ndarray
        Uncertainty sigma value(s).
    """
    lp = np.clip(np.asarray(localization_prob, dtype=float), 0.0, 1.0)
    return max_sigma - (max_sigma - min_sigma) * lp
