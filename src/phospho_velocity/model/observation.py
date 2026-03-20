"""
Observation model for phosphopeptide log-ratios.

Based on the uncertainty propagation described in Robin et al. (2019):
the localization probability of a phosphosite determines how much uncertainty
is attributed to that measurement.
"""
import logging
from typing import Union

import numpy as np

logger = logging.getLogger(__name__)


class ObservationModel:
    """Gaussian observation model for phosphopeptide log-ratios.

    The likelihood is:
        p(y | mu, sigma) = Normal(y; mu, sigma)
    """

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
        ll = -0.5 * np.log(2.0 * np.pi * sig ** 2) - 0.5 * ((obs - pred) / sig) ** 2
        return ll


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
