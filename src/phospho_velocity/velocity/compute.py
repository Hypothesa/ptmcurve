"""
Velocity computation for phosphosite time courses.

Provides GP-derivative velocity estimators operating on tidy long-format
DataFrames of phosphosite time-course data.  Velocity is derived analytically
from the joint Gaussian Process over (f, df/dt) using the Matérn 5/2 derivative
kernel — no finite-difference approximation.
"""

import logging
from typing import TYPE_CHECKING, Dict, List, Optional

import numpy as np
import pandas as pd

from ..model.gp import PhosphositeGP
from ..model.gp_derivative import GPDerivative

if TYPE_CHECKING:
    from ..network.kinase_substrate import KinaseSubstrateNetwork

logger = logging.getLogger(__name__)

_DEFAULT_GRID = np.linspace(0.0, 60.0, 120)


class VelocityEstimator:
    """Estimate phosphosite velocity from time-course data via GP derivative.

    Velocity is computed analytically as the posterior mean of the GP
    derivative, conditioned on the observations, using the Matérn 5/2
    derivative kernel.

    Parameters
    ----------
    grid_times : array-like, optional
        Dense time grid for GP evaluation.  Defaults to
        ``np.linspace(0, 60, 120)``.
    length_scale : float, optional
        GP length-scale parameter passed to :class:`GPDerivative`.
        Defaults to 30.0 minutes.
    signal_var : float, optional
        GP signal variance passed to :class:`GPDerivative`.  Defaults to 1.0.
    network : KinaseSubstrateNetwork, optional
        If provided, used to derive per-site GP hyperparameters via
        :meth:`_site_hyperparams`.
    prior_strength : float, optional
        Scaling factor that controls how strongly the network connectivity
        modulates the per-site hyperparameters.  Defaults to 1.0.
    """

    def __init__(
        self,
        grid_times: Optional[np.ndarray] = None,
        length_scale: float = 30.0,
        signal_var: float = 1.0,
        network: Optional["KinaseSubstrateNetwork"] = None,
        prior_strength: float = 1.0,
    ) -> None:
        self.grid_times = (
            np.asarray(grid_times, dtype=float)
            if grid_times is not None
            else _DEFAULT_GRID
        )
        self.base_length_scale = length_scale
        self.base_signal_var = signal_var
        self.network = network
        self.prior_strength = prior_strength

    # Backward-compatible aliases
    @property
    def length_scale(self) -> float:
        """Alias for :attr:`base_length_scale` (backward compatibility)."""
        return self.base_length_scale

    @property
    def signal_var(self) -> float:
        """Alias for :attr:`base_signal_var` (backward compatibility)."""
        return self.base_signal_var

    # ------------------------------------------------------------------
    def _site_hyperparams(self, site_id: str) -> tuple:
        """Return (length_scale, signal_var) for this site, possibly network-informed.

        Parameters
        ----------
        site_id : str
            Identifier of the phosphosite.

        Returns
        -------
        tuple of (float, float)
            ``(length_scale, signal_var)`` to use for this site's GP fit.
            ``lambda_s`` is the value returned by
            :meth:`~phospho_velocity.network.kinase_substrate.KinaseSubstrateNetwork.regularization_prior`,
            a float in (0, 1] where small values indicate well-connected sites
            and values near 1 indicate orphan sites.
        """
        if self.network is None:
            return self.base_length_scale, self.base_signal_var

        try:
            lambda_s = float(self.network.regularization_prior(site_id))
        except (AttributeError, TypeError, ValueError):
            lambda_s = 0.5  # fallback if network object is malformed

        # Well-connected sites (small lambda_s) → stronger regularization → smaller signal_var
        # Orphan sites (lambda_s ~ 1) → weaker regularization → larger signal_var
        # scale increases monotonically with lambda_s so orphans get larger signal_var
        scale = 1.0 + self.prior_strength * (2.0 * lambda_s - 1.0)
        signal_var = max(self.base_signal_var * scale, 1e-4)

        # More connected → slightly shorter length-scale
        ls_scale = 1.0 - 0.3 * self.prior_strength * (1.0 - lambda_s)
        length_scale = max(self.base_length_scale * ls_scale, 1.0)

        return length_scale, signal_var

    # ------------------------------------------------------------------
    def estimate_site_velocity(
        self,
        times: np.ndarray,
        values: np.ndarray,
        uncertainties: Optional[np.ndarray] = None,
    ) -> Dict[str, np.ndarray]:
        """Estimate velocity for a single (site, cell_line) pair.

        Parameters
        ----------
        times : array-like, shape (n,)
        values : array-like, shape (n,)
        uncertainties : array-like, shape (n,), optional

        Returns
        -------
        dict with keys:
            ``velocity``, ``velocity_std``, ``times``,
            ``trajectory_mean``, ``trajectory_std``
        """
        times = np.asarray(times, dtype=float)
        values = np.asarray(values, dtype=float)

        eval_times = self.grid_times

        # Filter valid observations
        mask = np.isfinite(times) & np.isfinite(values)
        t_clean = times[mask]
        v_clean = values[mask]

        if len(t_clean) < 2:
            nan = np.full(len(eval_times), np.nan)
            return {
                "velocity": nan,
                "velocity_std": nan,
                "times": eval_times,
                "trajectory_mean": nan,
                "trajectory_std": nan,
            }

        # Determine per-observation sigma for the derivative kernel
        if uncertainties is not None:
            u_clean = np.asarray(uncertainties, dtype=float)[mask]
            u_clean = np.where(np.isfinite(u_clean), u_clean, 0.5)
        else:
            u_clean = np.full(len(t_clean), 0.5)

        gpd = GPDerivative(
            length_scale=self.base_length_scale,
            signal_var=self.base_signal_var,
            noise_var=1e-6,
        )
        vel, vel_std = gpd.fit_and_predict_velocity(
            t_clean, v_clean, u_clean, eval_times
        )

        # Also produce trajectory prediction via the standard GP surrogate
        gp = PhosphositeGP()
        gp.fit(
            t_clean,
            v_clean,
            uncertainties=u_clean if uncertainties is not None else None,
        )
        traj_mean, traj_std = gp.predict(eval_times)

        return {
            "velocity": vel,
            "velocity_std": vel_std,
            "times": eval_times,
            "trajectory_mean": traj_mean,
            "trajectory_std": traj_std,
        }

    # ------------------------------------------------------------------
    def estimate_all_sites(
        self,
        df: pd.DataFrame,
        value_col: str = "log2_intensity_norm",
        time_col: str = "time_min",
        site_col: str = "site_id",
        cell_line_col: str = "cell_line",
        uncertainty_col: Optional[str] = "sigma",
        n_jobs: int = -1,
    ) -> pd.DataFrame:
        from ..model.gp import fit_parallel  # module-level parallel worker

        groups = list(df.groupby([site_col, cell_line_col]))
        n_groups = len(groups)
        logger.info("Estimating velocity for %d (site, cell_line) groups", n_groups)

        # ── collect per-group arrays ──────────────────────────────────────
        keys_list = [key for key, _ in groups]
        grp_list = [grp for _, grp in groups]

        times_list = [g[time_col].values for g in grp_list]
        values_list = [g[value_col].values for g in grp_list]
        uncert_list = [
            g[uncertainty_col].values
            if (uncertainty_col and uncertainty_col in g.columns)
            else None
            for g in grp_list
        ]

        # ── build one PhosphositeGP per group with per-site length-scale, fit in parallel ─
        instances = [
            PhosphositeGP(length_scale=self._site_hyperparams(str(key[0]))[0])
            for key in keys_list
        ]
        fit_parallel(
            instances,
            times_list,
            values_list,
            uncert_list,
            n_jobs=n_jobs,
            desc="Estimating velocity",
        )

        # ── compute velocity + trajectory for each fitted GP ─────────────
        records: List[dict] = []
        for (site_id, cell_line), inst, times, values, uncertainties in zip(
            keys_list, instances, times_list, values_list, uncert_list
        ):
            eval_times = self.grid_times

            if not inst._is_fitted:
                nan = np.full(len(eval_times), np.nan)
                result = {
                    "velocity": nan,
                    "velocity_std": nan,
                    "times": eval_times,
                    "trajectory_mean": nan,
                    "trajectory_std": nan,
                }
            else:
                # mask + sigma — same logic as estimate_site_velocity
                mask = np.isfinite(times) & np.isfinite(values)
                t_clean = times[mask]
                v_clean = values[mask]
                if uncertainties is not None:
                    u_clean = np.asarray(uncertainties, dtype=float)[mask]
                    u_clean = np.where(np.isfinite(u_clean), u_clean, 0.5)
                else:
                    u_clean = np.full(len(t_clean), 0.5)

                # NEW: network-informed hyperparameters for this site
                length_scale, signal_var = self._site_hyperparams(str(site_id))

                gpd = GPDerivative(
                    length_scale=length_scale,
                    signal_var=signal_var,
                    noise_var=1e-6,
                )
                vel, vel_std = gpd.fit_and_predict_velocity(
                    t_clean, v_clean, u_clean, eval_times
                )

                # Trajectory prediction from the parallel-fitted GP
                traj_mean, traj_std = inst.predict(eval_times)

                result = {
                    "velocity": vel,
                    "velocity_std": vel_std,
                    "times": eval_times,
                    "trajectory_mean": traj_mean,
                    "trajectory_std": traj_std,
                }

            for i, t in enumerate(result["times"]):
                records.append(
                    {
                        site_col: site_id,
                        cell_line_col: cell_line,
                        "time_min": t,
                        "velocity": result["velocity"][i],
                        "velocity_std": result["velocity_std"][i],
                        "trajectory_mean": result["trajectory_mean"][i],
                        "trajectory_std": result["trajectory_std"][i],
                    }
                )

        return pd.DataFrame(records)


# ------------------------------------------------------------------
def run_bayesian_velocity(
    df: pd.DataFrame,
    value_col: str = "log2_intensity_norm",
    time_col: str = "time_min",
    site_col: str = "site_id",
    cell_line_col: str = "cell_line",
    n_samples: int = 1000,
    n_tune: int = 1000,
    n_grid: int = 60,
    batch_size: int = 20,
    method: str = "hierarchical_bayesian",
    extend_to: Optional[float] = None,
    network=None,
) -> pd.DataFrame:
    """Run Bayesian GP velocity for all (site, cell_line) groups.

    Parameters
    ----------
    df : pd.DataFrame
    value_col : str
    time_col : str
    site_col : str
    cell_line_col : str
    n_samples : int
    n_tune : int
    n_grid : int
        Number of points in the evaluation time grid (default 60).
    batch_size : int
        Number of trajectories to process simultaneously (Hierarchical only).
    method : str
        'bayesian' (independent GPs) or 'hierarchical_bayesian' (batched partial pooling).
    extend_to : float, optional
        Extend time grid to this value.
    network : KinaseSubstrateNetwork, optional
        If provided, used to set network-informed priors on GP signal variance.

    Returns
    -------
    pd.DataFrame
        Columns: site_id, cell_line, time_min, velocity_mean, velocity_sd,
        velocity_q5, velocity_q95.
    """
    from ..inference.gp_inference import BayesianPhosphositeModel
    from ..inference.gp_inference import HierarchicalBayesianPhosphositeModel

    t_min = df[time_col].dropna().min()
    t_max = extend_to if extend_to is not None else df[time_col].dropna().max()
    if np.isnan(t_min) or np.isnan(t_max) or t_min == t_max:
        raise ValueError(
            f"Cannot build time grid from column '{time_col}': min={t_min}, max={t_max}"
        )

    grid_times = np.linspace(t_min, t_max, n_grid)
    records: List[dict] = []

    # =================================================================
    # METHOD 1: Independent Bayesian GPs (One-by-one)
    # =================================================================
    if method == "bayesian":
        logger.info(
            f"Starting Independent Bayesian inference on {len(df.groupby([site_col, cell_line_col]))} groups..."
        )

        # Fits independent Bayesian GPs per site-cell group; appends velocity posteriors to records
        for (site_id, cell_line), grp in df.groupby([site_col, cell_line_col]):
            times = grp[time_col].values
            values = grp[value_col].values

            # Incorporate uncertainties if the column exists
            if "sigma" in grp.columns:
                uncertainties = grp["sigma"].values
            else:
                uncertainties = None

            # Re-instantiate with network prior for this site
            site_model = BayesianPhosphositeModel(
                n_samples=n_samples,
                n_tune=n_tune,
                network=network,
                site_id=str(site_id),
            )
            idata = site_model.fit(times, values, uncertainties=uncertainties)
            if idata is None:
                continue

            vel_mean, vel_std = site_model.posterior_velocity(idata, grid_times)

            for i, t in enumerate(grid_times):
                records.append(
                    {
                        site_col: site_id,
                        cell_line_col: cell_line,
                        "time_min": t,
                        "velocity_mean": vel_mean[i],
                        "velocity_sd": vel_std[i],
                        # Normal approximation for independent GP quantiles
                        "velocity_q5": vel_mean[i] - 1.645 * vel_std[i],
                        "velocity_q95": vel_mean[i] + 1.645 * vel_std[i],
                    }
                )

    # =================================================================
    # METHOD 2: Hierarchical Bayesian GPs (Batched Partial-Pooling)
    # =================================================================
    elif method == "hierarchical_bayesian":
        hierarchical_model = HierarchicalBayesianPhosphositeModel(
            n_samples=n_samples, n_tune=n_tune
        )

        # Create a unique group ID to handle grouping safely
        df = df.copy()
        df["_group_id"] = (
            df[site_col].astype(str) + "|||" + df[cell_line_col].astype(str)
        )
        unique_groups = df["_group_id"].unique()

        logger.info(
            f"Starting Hierarchical Bayesian inference on {len(unique_groups)} total groups..."
        )

        for i in range(0, len(unique_groups), batch_size):
            batch_groups = unique_groups[i : i + batch_size]
            df_batch = df[df["_group_id"].isin(batch_groups)]

            logger.info(
                f"Processing batch {i // batch_size + 1} of {(len(unique_groups) + batch_size - 1) // batch_size}..."
            )

            # Fit model and get predictions directly
            batch_results = hierarchical_model.fit_and_predict_batch(
                df_batch=df_batch,
                grid_times=grid_times,
                group_col="_group_id",
                time_col=time_col,
                value_col=value_col,
                uncert_col="sigma",
            )

            for group_id, (
                v_mean,
                v_sd,
                v_q5,
                v_q95,
                traj_mean,
                traj_std,
            ) in batch_results.items():
                site_id, cell_line = group_id.split("|||")

                for j, t in enumerate(grid_times):
                    records.append(
                        {
                            site_col: site_id,
                            cell_line_col: cell_line,
                            "time_min": t,
                            "velocity_mean": v_mean[j],
                            "velocity_sd": v_sd[j],
                            "velocity_q5": v_q5[j],
                            "velocity_q95": v_q95[j],
                            "trajectory_mean": traj_mean[j],
                            "trajectory_std": traj_std[j],
                        }
                    )

    else:
        raise ValueError(
            f"Unknown Bayesian method: {method}. Use 'bayesian' or 'hierarchical_bayesian'."
        )

    return pd.DataFrame(records)
