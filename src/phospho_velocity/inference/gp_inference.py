"""
Bayesian GP inference using PyMC.

Implements a fully Bayesian Gaussian Process model for phosphosite trajectories,
yielding posterior distributions over the latent trajectory and its derivative
(velocity).
"""
import logging
from typing import Optional, Tuple, Dict

import numpy as np
import pandas as pd

import pymc as pm

logger = logging.getLogger(__name__)


class BayesianPhosphositeModel:
    """Bayesian GP model for a single phosphosite trajectory.

    Uses PyMC's latent GP with an ExpQuad (squared exponential) covariance.

    Parameters
    ----------
    n_samples : int
        Number of MCMC samples per chain.
    n_tune : int
        Number of tuning steps.
    target_accept : float
        NUTS target acceptance rate.
    random_seed : int
        Random seed for reproducibility.
    """

    def __init__(
        self,
        n_samples: int = 500,
        n_tune: int = 500,
        target_accept: float = 0.9,
        random_seed: int = 42,
    ) -> None:
        self.n_samples = n_samples
        self.n_tune = n_tune
        self.target_accept = target_accept
        self.random_seed = random_seed
        self._idata = None
        self._obs_times: Optional[np.ndarray] = None

    # ------------------------------------------------------------------
    def fit(
        self,
        times: np.ndarray,
        values: np.ndarray,
        uncertainties: Optional[np.ndarray] = None,
    ):
        """Fit the Bayesian GP model via NUTS.

        Parameters
        ----------
        times : array-like, shape (n,)
            Observed time points.
        values : array-like, shape (n,)
            Observed log2 intensities (may contain NaN).
        uncertainties : array-like, shape (n,), optional
            Per-observation sigma.  Defaults to 0.5 for all observations.

        Returns
        -------
        az.InferenceData
            Posterior samples.
        """
        try:
            import pymc as pm
            import arviz as az
        except ImportError as e:
            raise ImportError(
                "PyMC and ArviZ are required for Bayesian inference. "
                "Install with: pip install pymc arviz"
            ) from e

        times = np.asarray(times, dtype=float)
        values = np.asarray(values, dtype=float)

        # Mask non-finite values
        mask = np.isfinite(times) & np.isfinite(values)
        t_obs = times[mask].reshape(-1, 1)
        v_obs = values[mask]

        if len(t_obs) < 2:
            logger.warning("Fewer than 2 valid observations; skipping MCMC.")
            return None

        if uncertainties is not None:
            unc = np.asarray(uncertainties, dtype=float)[mask]
        else:
            unc = np.full(len(v_obs), 0.5)

        with pm.Model() as model:
            length_scale = pm.HalfNormal("length_scale", sigma=50)
            signal_var = pm.HalfNormal("signal_var", sigma=2)
            noise = pm.HalfNormal("noise", sigma=1)

            cov = signal_var**2 * pm.gp.cov.ExpQuad(1, ls=length_scale)
            gp = pm.gp.Latent(cov_func=cov)

            f = gp.prior("f", X=t_obs)

            obs_sigma = noise + unc
            _ = pm.Normal("obs", mu=f, sigma=obs_sigma, observed=v_obs)

            idata = pm.sample(
                draws=self.n_samples,
                tune=self.n_tune,
                target_accept=self.target_accept,
                random_seed=self.random_seed,
                progressbar=False,
                nuts_sampler="numpyro",
                cores=8
            )

            # logger.info("Running fast Variational Inference (ADVI)...")
            # approx = pm.fit(n=20000, method="advi", progressbar=False)
            #
            # # Draw samples from the approximation
            # idata = approx.sample(1000)

        self._idata = idata
        self._obs_times = t_obs.flatten()  # store observed times for interpolation
        return idata

    # ------------------------------------------------------------------
    def posterior_predictive(
        self,
        idata,
        grid_times: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Compute mean and std of posterior predictive at grid_times.

        Parameters
        ----------
        idata : az.InferenceData
        grid_times : array-like, shape (m,)

        Returns
        -------
        mean : ndarray, shape (m,)
        std : ndarray, shape (m,)
        """
        if idata is None:
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        # Extract posterior f samples (chain × draw × n_obs)
        f_samples = idata.posterior["f"].values  # (chains, draws, n_obs)
        f_flat = f_samples.reshape(-1, f_samples.shape[-1])

        # Use the actual observed time points (stored during fit) for interpolation
        obs_times = getattr(self, "_obs_times", None)
        if obs_times is None or len(obs_times) != f_flat.shape[-1]:
            # Fallback: cannot map correctly
            nan = np.full(len(grid_times), np.nan)
            return nan, nan

        grid_times = np.asarray(grid_times, dtype=float)
        # Interpolate each posterior sample to grid_times, then summarise
        interp_samples = np.stack(
            [np.interp(grid_times, obs_times, row) for row in f_flat], axis=0
        )
        mean_interp = interp_samples.mean(axis=0)
        std_interp = interp_samples.std(axis=0)
        return mean_interp, std_interp

    # ------------------------------------------------------------------
    def posterior_velocity(
        self,
        idata,
        grid_times: np.ndarray,
        eps: float = 0.5,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Velocity posterior via finite differences on posterior samples.

        Parameters
        ----------
        idata : az.InferenceData
        grid_times : array-like, shape (m,)
        eps : float
            Finite difference step.

        Returns
        -------
        vel_mean : ndarray, shape (m,)
        vel_std : ndarray, shape (m,)
        """
        mean_fwd, _ = self.posterior_predictive(idata, grid_times + eps)
        mean_bwd, _ = self.posterior_predictive(idata, grid_times - eps)
        vel_mean = (mean_fwd - mean_bwd) / (2.0 * eps)
        # Approximate uncertainty from the predictive std
        _, std_fwd = self.posterior_predictive(idata, grid_times + eps)
        _, std_bwd = self.posterior_predictive(idata, grid_times - eps)
        vel_std = np.sqrt(std_fwd**2 + std_bwd**2) / (2.0 * eps)
        return vel_mean, vel_std


class HierarchicalBayesianPhosphositeModel:
    """Hierarchical GP model for processing batches of phosphosites."""

    def __init__(self, n_samples: int = 200, n_tune: int = 200):
        self.n_samples = n_samples
        self.n_tune = n_tune

    def fit_and_predict_batch(
            self,
            df_batch: pd.DataFrame,
            grid_times: np.ndarray,
            group_col: str = "_group_id",
            time_col: str = "time_min",
            value_col: str = "log2_intensity_norm",
            uncert_col: str = "sigma"
    ) -> Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
        """
        Fits the hierarchical model and computes posterior velocity directly.
        Returns a dictionary mapping group_id -> (vel_mean, vel_std, vel_q5, vel_q95)
        """
        groups = df_batch[group_col].unique()
        n_groups = len(groups)
        group_idx_map = {grp: i for i, grp in enumerate(groups)}
        group_indices = df_batch[group_col].map(group_idx_map).values

        times = df_batch[time_col].values
        values = df_batch[value_col].values

        # Incorporate observation uncertainties if available
        if uncert_col in df_batch.columns:
            obs_noise = df_batch[uncert_col].values
        else:
            obs_noise = np.full(len(values), 0.1)

        with pm.Model() as hierarchical_gp_model:
            # --- GLOBAL HYPERPRIORS ---
            ls_mu = pm.Normal("ls_mu", mu=np.log(30.0), sigma=0.5)
            ls_sigma = pm.HalfNormal("ls_sigma", sigma=0.5)

            # --- SITE-SPECIFIC PARAMETERS ---
            ls_offset = pm.Normal("ls_offset", mu=0.0, sigma=1.0, shape=n_groups)
            ls_site = pm.Deterministic("ls_site", pm.math.exp(ls_mu + ls_offset * ls_sigma))
            eta = pm.HalfNormal("eta", sigma=2.0, shape=n_groups)

            # --- BUILD GPS ---
            gps = []
            for i in range(n_groups):
                idx_mask = (group_indices == i)
                t_i = times[idx_mask][:, None]
                v_i = values[idx_mask]
                noise_i = obs_noise[idx_mask]

                cov = (eta[i] ** 2) * pm.gp.cov.Matern52(1, ls=ls_site[i])
                gp = pm.gp.Marginal(cov_func=cov)
                gp.marginal_likelihood(f"y_{i}", X=t_i, y=v_i, sigma=noise_i)
                gps.append(gp)

            # --- MCMC SAMPLING ---
            logger.info(f"Sampling Hierarchical Model for {n_groups} trajectories...")
            idata = pm.sample(
                draws=self.n_samples,
                tune=self.n_tune,
                target_accept=0.9,
                progressbar=False,
                nuts_sampler="numpyro",
                cores=8
            )

            # logger.info("Running fast Variational Inference (ADVI)...")
            # approx = pm.fit(n=20000, method="advi", progressbar=False)
            #
            # # Draw samples from the approximation
            # idata = approx.sample(1000)

            # --- POSTERIOR VELOCITY PREDICTION ---
            eps = 0.5
            grid_fwd = (grid_times + eps)[:, None]
            grid_bwd = (grid_times - eps)[:, None]

            results = {}
            for i, grp in enumerate(groups):
                # Calculate the latent GP curve slightly forward and slightly backward
                mu_fwd = gps[i].conditional(f"fwd_{i}", Xnew=grid_fwd)
                mu_bwd = gps[i].conditional(f"bwd_{i}", Xnew=grid_bwd)

                # Sample the exact curves from the MCMC traces
                post_pred = pm.sample_posterior_predictive(
                    idata, var_names=[f"fwd_{i}", f"bwd_{i}"], progressbar=False
                )

                # Extract the matrices (flattening chains and draws)
                fwd_samples = post_pred.posterior_predictive[f"fwd_{i}"].values.reshape(-1, len(grid_times))
                bwd_samples = post_pred.posterior_predictive[f"bwd_{i}"].values.reshape(-1, len(grid_times))

                # Finite difference across all posterior samples simultaneously
                vel_samples = (fwd_samples - bwd_samples) / (2.0 * eps)

                # Calculate exactly what your dataframe expects
                vel_mean = np.mean(vel_samples, axis=0)
                vel_std = np.std(vel_samples, axis=0)
                vel_q5 = np.percentile(vel_samples, 5, axis=0)
                vel_q95 = np.percentile(vel_samples, 95, axis=0)

                # --- Add this alongside the fwd/bwd conditional calls ---
                mu_latent = gps[i].conditional(f"mu_{i}", Xnew=grid_times[:, None])

                # Sample it in sample_posterior_predictive
                post_pred = pm.sample_posterior_predictive(
                    idata, var_names=[f"fwd_{i}", f"bwd_{i}", f"mu_{i}"], progressbar=False
                )

                # Extract and calculate stats
                latent_samples = post_pred.posterior_predictive[f"mu_{i}"].values.reshape(-1, len(grid_times))
                traj_mean = np.mean(latent_samples, axis=0)
                traj_std = np.std(latent_samples, axis=0)

                # Update return dictionary to include traj_mean and traj_std
                results[grp] = (vel_mean, vel_std, vel_q5, vel_q95, traj_mean, traj_std)

        return results