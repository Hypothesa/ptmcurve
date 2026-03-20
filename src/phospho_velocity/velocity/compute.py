"""
Velocity computation for phosphosite time courses.

Provides GP-derivative and finite-difference velocity estimators operating on
tidy long-format DataFrames of phosphosite time-course data.
"""
import logging
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from ..model.gp import PhosphositeGP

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
        if method not in {"gp_derivative", "finite_difference"}:
            raise ValueError(f"method must be 'gp_derivative' or 'finite_difference', got {method!r}")
        self.method = method
        self.grid_times = (
            np.asarray(grid_times, dtype=float) if grid_times is not None else _DEFAULT_GRID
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
            gp = PhosphositeGP()
            # Pass uncertainties here!
            gp.fit(times, values, uncertainties=uncertainties)
            traj_mean, traj_std = gp.predict(eval_times)
            vel, vel_std = gp.predict_derivative(eval_times)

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
    value_col: str = "log2_intensity",
    time_col: str = "time_min",
    site_col: str = "site_id",
    cell_line_col: str = "cell_line",
    n_samples: int = 200,
    n_tune: int = 200,
    n_grid: int = 60,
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

    Returns
    -------
    pd.DataFrame
        Columns: site_id, cell_line, time_min, velocity_mean, velocity_sd,
        velocity_q5, velocity_q95.
    """
    from ..inference.gp_inference import BayesianPhosphositeModel

    t_min = df[time_col].dropna().min()
    t_max = df[time_col].dropna().max()
    if np.isnan(t_min) or np.isnan(t_max) or t_min == t_max:
        raise ValueError(f"Cannot build time grid from column '{time_col}': min={t_min}, max={t_max}")
    grid_times = np.linspace(t_min, t_max, n_grid)
    model = BayesianPhosphositeModel(n_samples=n_samples, n_tune=n_tune)

    records: List[dict] = []
    # Computes posterior velocity estimates across time grid for each phosphosite and cell line
    for (site_id, cell_line), grp in df.groupby([site_col, cell_line_col]):
        times = grp[time_col].values
        values = grp[value_col].values

        idata = model.fit(times, values)
        if idata is None:
            continue

        vel_mean, vel_std = model.posterior_velocity(idata, grid_times)

        for i, t in enumerate(grid_times):
            records.append(
                {
                    site_col: site_id,
                    cell_line_col: cell_line,
                    "time_min": t,
                    "velocity_mean": vel_mean[i],
                    "velocity_sd": vel_std[i],
                    "velocity_q5": vel_mean[i] - 1.645 * vel_std[i],
                    "velocity_q95": vel_mean[i] + 1.645 * vel_std[i],
                }
            )

    return pd.DataFrame(records)
