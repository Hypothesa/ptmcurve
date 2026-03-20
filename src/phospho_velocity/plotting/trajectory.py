"""
Visualization utilities for phosphosite trajectories and velocities.
"""
import logging
from typing import Optional

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def plot_site_trajectory(
        times: np.ndarray,
        values: np.ndarray,
        trajectory_mean: np.ndarray,
        trajectory_std: Optional[np.ndarray] = None,
        velocity_mean: Optional[np.ndarray] = None,
        velocity_std: Optional[np.ndarray] = None,
        velocity_q5: Optional[np.ndarray] = None,  # New: Bayesian Credible Interval
        velocity_q95: Optional[np.ndarray] = None,  # New: Bayesian Credible Interval
        site_id: str = "Unknown Site",
        ax=None,
):
    """Plot GP trajectory and velocity for a single phosphosite.

    Handles both standard GP uncertainty (mean ± 2σ) and
    Bayesian Credible Intervals (q5 to q95).
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:
        raise ImportError("matplotlib is required for plotting.") from e

    # Determine grid based on the length of trajectory_mean
    # This allows for extrapolation beyond the original data range
    grid = np.linspace(float(np.nanmin(times)), float(np.nanmax(times)), len(trajectory_mean))
    if velocity_mean is not None and len(velocity_mean) == len(trajectory_mean):
        # If we have a custom grid used in compute.py, it's better to pass it,
        # but this linspace is a safe fallback.
        pass

    if ax is None:
        fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    else:
        fig = ax.figure
        axes = ax if hasattr(ax, "__len__") else [ax]

    ax0, ax1 = axes[0], axes[1]

    # Upper panel: trajectory
    ax0.scatter(times, values, color="black", s=40, zorder=5, label="Observed", alpha=0.8)
    ax0.plot(grid, trajectory_mean, color="steelblue", lw=2, label="Posterior Mean")

    if trajectory_std is not None:
        ax0.fill_between(
            grid,
            trajectory_mean - 2 * trajectory_std,
            trajectory_mean + 2 * trajectory_std,
            alpha=0.2,
            color="steelblue",
            label="±2σ (Uncertainty)",
        )

    ax0.set_ylabel("log₂ intensity")
    ax0.set_title(f"Trajectory & Velocity: {site_id}", fontweight='bold')
    ax0.legend(fontsize=8, loc='best')
    ax0.grid(True, linestyle='--', alpha=0.5)

    # Lower panel: velocity
    if velocity_mean is not None:
        ax1.plot(grid, velocity_mean, color="firebrick", lw=2, label="Velocity Mean")

        # Priority 1: Use Bayesian Quantiles (q5/q95) if available
        if velocity_q5 is not None and velocity_q95 is not None:
            ax1.fill_between(
                grid,
                velocity_q5,
                velocity_q95,
                alpha=0.25,
                color="firebrick",
                label="90% Credible Interval",
            )
        # Priority 2: Fallback to standard deviation
        elif velocity_std is not None:
            ax1.fill_between(
                grid,
                velocity_mean - 2 * velocity_std,
                velocity_mean + 2 * velocity_std,
                alpha=0.25,
                color="firebrick",
                label="±2σ (Uncertainty)",
            )

        ax1.axhline(0, color="black", linestyle="-", linewidth=0.8, alpha=0.3)
        ax1.set_xlabel("Time (min)")
        ax1.set_ylabel("d(log₂I)/dt")
        ax1.legend(fontsize=8, loc='best')
        ax1.grid(True, linestyle='--', alpha=0.5)

    fig.tight_layout()
    return fig, axes


def plot_velocity_heatmap(
        vel_df: pd.DataFrame,
        site_col: str = "site_id",
        time_col: str = "time_min",
        value_col: str = "velocity",
        ax=None,
):
    """Plot heatmap of velocity across sites × time.

    Parameters
    ----------
    vel_df : pd.DataFrame
    site_col : str
    time_col : str
    value_col : str
    ax : matplotlib Axes, optional

    Returns
    -------
    fig : matplotlib Figure
    ax : matplotlib Axes
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:
        raise ImportError("matplotlib is required for plotting.") from e

    pivot = vel_df.pivot_table(index=site_col, columns=time_col, values=value_col, aggfunc="mean")

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, max(4, len(pivot) * 0.3)))
    else:
        fig = ax.figure

    vmax = np.nanpercentile(np.abs(pivot.values), 95)
    im = ax.imshow(
        pivot.values,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
    )
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index, fontsize=6)
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels([f"{t:.0f}" for t in pivot.columns], rotation=45, fontsize=7)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Site ID")
    ax.set_title("Velocity heatmap")
    plt.colorbar(im, ax=ax, label="Velocity")
    return fig, ax


def plot_site_overview(
        vel_df: pd.DataFrame,
        output_path: Optional[str] = None,
):
    """Save a multi-panel overview figure.

    Parameters
    ----------
    vel_df : pd.DataFrame
        Velocity DataFrame from :func:`VelocityEstimator.estimate_all_sites`.
    output_path : str, optional
        File path to save the figure (PNG/PDF/SVG).  If None, the figure is
        returned without saving.

    Returns
    -------
    fig : matplotlib Figure
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:
        raise ImportError("matplotlib is required for plotting.") from e

    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    plot_velocity_heatmap(vel_df, ax=axes[0])

    # Distribution of velocities
    axes[1].hist(
        vel_df["velocity"].dropna(),
        bins=50,
        color="steelblue",
        edgecolor="white",
    )
    axes[1].set_xlabel("Velocity")
    axes[1].set_ylabel("Count")
    axes[1].set_title("Velocity distribution")
    axes[1].axvline(0, color="gray", linestyle="--")

    fig.tight_layout()

    if output_path is not None:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        logger.info("Saved overview figure to %s", output_path)

    return fig
