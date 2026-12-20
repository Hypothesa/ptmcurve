"""
High-level pipeline orchestrator for phospho-velocity.

Coordinates data loading, preprocessing, GP fitting, velocity estimation, and
optional network-prior regularization.
"""

import logging
import os
from typing import Dict, Optional

import pandas as pd

from .config import PipelineConfig, _load_time_map
from .io.maxquant import parse_phosphosites
from .preprocessing.normalize import (
    DEFAULT_TIME_MAP,
    assign_time,
    log2_transform,
    median_normalize,
    compute_log_fold_change,
    handle_missingness,
)
from .velocity.compute import VelocityEstimator

logger = logging.getLogger(__name__)


def run_pipeline(
    config: Optional[PipelineConfig] = None,
    long_data: Optional[pd.DataFrame] = None,
) -> Dict[str, pd.DataFrame]:
    """Orchestrate the full phospho-velocity pipeline.

    Steps
    -----
    1. Parse MaxQuant data (or accept pre-parsed *long_data*).
    2. Preprocess: time assignment, log2 transform, median normalization,
       log-fold-change, missingness handling.
    3. Fit GP models and compute velocities.
    4. Optionally load and apply network priors.

    Parameters
    ----------
    config : PipelineConfig, optional
        Pipeline configuration.  If None, default config is used.
    long_data : pd.DataFrame, optional
        Pre-parsed long-format DataFrame (skips IO step).

    Returns
    -------
    dict
        Keys: ``"long_data"``, ``"processed_data"``, ``"velocity"``,
        ``"params"``.
    """
    if config is None:
        from .config import PipelineConfig

        config = PipelineConfig()

    # ------------------------------------------------------------------ 1. IO
    if long_data is None:
        if not config.input_file:
            raise ValueError("Either long_data or config.input_file must be provided.")
        logger.info("Parsing input file: %s", config.input_file)
        long_data = parse_phosphosites(config.input_file)

    # Filter to requested cell lines
    if config.cell_lines:
        long_data = long_data[long_data["cell_line"].isin(config.cell_lines)]
        logger.info(
            "Filtered to cell lines: %s; %d rows remain",
            config.cell_lines,
            len(long_data),
        )

    # ------------------------------------------------------------------ 2. Preprocessing
    # Build time map: prefer time_map_file/time_map from config over defaults
    loaded_time_map = _load_time_map(config)
    if loaded_time_map is not None:
        df = assign_time(long_data, loaded_time_map)
    else:
        time_map = DEFAULT_TIME_MAP.copy()
        if config.time_map:
            # config.time_map stores string keys "CL_REP" in YAML; convert to tuples
            for k, v in config.time_map.items():
                if isinstance(k, str) and "_" in k:
                    parts = k.rsplit("_", 1)
                    try:
                        time_map[(parts[0], int(parts[1]))] = float(v)
                    except ValueError:
                        pass
        df = assign_time(long_data, time_map)
    df = log2_transform(
        df, intensity_col="intensity", pseudocount=config.preprocessing.pseudocount
    )
    df = median_normalize(df, value_col="log2_intensity")

    # Localization prob filter
    if "Localization prob" in df.columns:
        n_before = len(df)
        df = df[
            df["Localization prob"].isna()
            | (df["Localization prob"] >= config.preprocessing.min_localization_prob)
        ]
        logger.info(
            "Localization prob filter (>= %.2f): %d → %d rows",
            config.preprocessing.min_localization_prob,
            n_before,
            len(df),
        )

    df = compute_log_fold_change(
        df,
        value_col="log2_intensity_norm",
        baseline_time=config.preprocessing.baseline_time,
    )
    df = handle_missingness(
        df,
        value_col="log2_intensity_norm",
        strategy=config.preprocessing.missingness_strategy,
    )

    # ------------------------------------------------------------------ 3. Network (optional)
    network = None
    if config.network_file and os.path.isfile(config.network_file):
        from .network.kinase_substrate import KinaseSubstrateNetwork

        network = KinaseSubstrateNetwork().load_from_file(config.network_file)
        logger.info("Loaded kinase–substrate network from %s", config.network_file)

    # ------------------------------------------------------------------ 4. Velocity
    estimator = VelocityEstimator(
        length_scale=config.model.length_scale,
        signal_var=config.model.noise_level,
        network=network,
        prior_strength=1.0,
    )
    vel_df = estimator.estimate_all_sites(df, value_col="log2_intensity_norm")

    params = {
        "length_scale": config.model.length_scale,
        "noise_level": config.model.noise_level,
        "n_sites": df["site_id"].nunique(),
        "n_cell_lines": df["cell_line"].nunique(),
        "has_network": network is not None,
    }

    return {
        "long_data": long_data,
        "processed_data": df,
        "velocity": vel_df,
        "params": pd.Series(params).to_frame("value"),
    }
