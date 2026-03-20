"""Tests for phospho_velocity.pipeline.run_pipeline."""

import numpy as np
import pandas as pd
import pytest

from phospho_velocity.config import PipelineConfig, ModelConfig, PreprocessingConfig
from phospho_velocity.pipeline import run_pipeline


def _make_synthetic_long_data():
    """Create a minimal synthetic long-format DataFrame mimicking parsed data."""
    rng = np.random.default_rng(42)
    rows = []
    for cl in ["ES2", "KOC7C"]:
        for rep in [1, 2, 3]:
            for site in ["PROT1_S100", "PROT2_T200"]:
                rows.append(
                    {
                        "site_id": site,
                        "cell_line": cl,
                        "replicate": rep,
                        "intensity": float(rng.integers(1000, 5000)),
                        "Localization prob": 0.95,
                        "Leading proteins": site.split("_")[0],
                        "Amino acid": site.split("_")[1][0],
                        "Positions within proteins": site.split("_")[1][1:],
                        "Sequence window": "AAAAAAAAAAAAAAAA",
                        "Potential contaminant": np.nan,
                        "Reverse": np.nan,
                    }
                )
    return pd.DataFrame(rows)


def test_run_pipeline_returns_dict():
    config = PipelineConfig(
        model=ModelConfig(method="finite_difference"),
        preprocessing=PreprocessingConfig(missingness_strategy="keep"),
    )
    long_data = _make_synthetic_long_data()
    results = run_pipeline(config=config, long_data=long_data)
    assert isinstance(results, dict)
    assert "long_data" in results
    assert "processed_data" in results
    assert "velocity" in results
    assert "params" in results


def test_run_pipeline_processed_has_log2fc():
    config = PipelineConfig(
        model=ModelConfig(method="finite_difference"),
    )
    long_data = _make_synthetic_long_data()
    results = run_pipeline(config=config, long_data=long_data)
    assert "log2FC" in results["processed_data"].columns


def test_run_pipeline_velocity_has_expected_columns():
    config = PipelineConfig(
        model=ModelConfig(method="finite_difference"),
    )
    long_data = _make_synthetic_long_data()
    results = run_pipeline(config=config, long_data=long_data)
    vel = results["velocity"]
    for col in ["site_id", "cell_line", "time_min", "velocity"]:
        assert col in vel.columns


def test_run_pipeline_no_input_raises():
    config = PipelineConfig(input_file="")
    with pytest.raises(ValueError):
        run_pipeline(config=config, long_data=None)


def test_run_pipeline_cell_line_filter():
    config = PipelineConfig(
        model=ModelConfig(method="finite_difference"),
        cell_lines=["ES2"],
    )
    long_data = _make_synthetic_long_data()
    results = run_pipeline(config=config, long_data=long_data)
    assert set(results["processed_data"]["cell_line"].unique()) == {"ES2"}
