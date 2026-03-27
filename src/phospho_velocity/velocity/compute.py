"""
Velocity computation for phosphosite time courses.

Provides GP-derivative and finite-difference velocity estimators operating on
tidy long-format DataFrames of phosphosite time-course data.
"""

import logging
import warnings
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from ..model.gp import PhosphositeGP
from ..model.gp_derivative import GPDerivative

logger = logging.getLogger(__name__)

_DEFAULT_GRID = np.linspace(0.0, 60.0, 120)


class VelocityEstimator:
    """Estimate phosphosite velocity from time-course data.

    Parameters
    ----------
    method : str
        ``"gp_derivative"`` (default) or ``"finite_difference"``.
    grid_times : array-like, optional
        Dense time grid for GP evaluation.  Defaults to
        ``np.linspace(0, 60, 120)``.
    """

    def __init__(
        self,
        method: str = "gp_derivative",
        grid_times: Optional[np.ndarray] = None,
    ) -> None:
        if method not in {"gp_derivative", "finite_difference", "gp_fd"}:
            raise ValueError(
                f"method must be 'gp_derivative', 'finite_difference', or 'gp_fd' "
                f"(deprecated alias for finite_difference), got {method!r}"
            )
        if method == "gp_fd":
            warnings.warn(
                "method='gp_fd' is deprecated; use method='finite_difference' instead.",
                DeprecationWarning,
                stacklevel=2,
            )
            method = "finite_difference"
        self.method = method
        self.grid_times = (
            np.asarray(grid_times, dtype=float)
            if grid_times is not None
            else _DEFAULT_GRID
        )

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

        # if self.method == "gp_derivative":
        #     gp = PhosphositeGP()
        #     gp.fit(times, values)
        #     traj_mean, traj_std = gp.predict(eval_times)
        #     vel, vel_std = gp.predict_derivative(eval_times)

        if self.method == "gp_derivative":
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

            gpd = GPDerivative(length_scale=30.0, signal_var=1.0, noise_var=1e-6)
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

        elif self.method == "finite_difference":
            mask = np.isfinite(times) & np.isfinite(values)
            t_clean = times[mask]
            v_clean = values[mask]

            sort_idx = np.argsort(t_clean)
            t_sorted = t_clean[sort_idx]
            v_sorted = v_clean[sort_idx]

            if len(t_sorted) < 2:
                nan = np.full(len(eval_times), np.nan)
                return {
                    "velocity": nan,
                    "velocity_std": nan,
                    "times": eval_times,
                    "trajectory_mean": nan,
                    "trajectory_std": nan,
                }

            # Finite differences at observed points, interpolate to grid
            fd_vel = np.gradient(v_sorted, t_sorted)
            vel = np.interp(eval_times, t_sorted, fd_vel)
            vel_std = np.full(len(eval_times), np.nan)

            traj_mean = np.interp(eval_times, t_sorted, v_sorted)
            traj_std = np.full(len(eval_times), np.nan)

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
        uncertainty_col: Optional[str] = "sigma",  # Add this parameter
    ) -> pd.DataFrame:
        """Estimate velocity for all (site_id, cell_line) groups.

        Parameters
        ----------
        df : pd.DataFrame
        value_col : str
        time_col : str
        site_col : str
        cell_line_col : str

        Returns
        -------
        pd.DataFrame
            Columns: site_id, cell_line, time_min, velocity, velocity_std,
            trajectory_mean, trajectory_std.
        """
        records: List[dict] = []
        groups = df.groupby([site_col, cell_line_col])
        n_groups = len(groups)
        logger.info("Estimating velocity for %d (site, cell_line) groups", n_groups)

        for (site_id, cell_line), grp in groups:
            times = grp[time_col].values
            values = grp[value_col].values

            # Extract uncertainties if the column exists
            if uncertainty_col and uncertainty_col in grp.columns:
                uncertainties = grp[uncertainty_col].values
            else:
                uncertainties = None

            # Pass to the estimator
            result = self.estimate_site_velocity(times, values, uncertainties)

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
