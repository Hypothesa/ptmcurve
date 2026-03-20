"""
Configuration system for phospho-velocity pipeline.

Uses Python dataclasses to keep dependencies minimal (no pydantic required).
Supports loading from and saving to YAML files.
"""

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)


@dataclass
class TimeMap:
    """Mapping from (cell_line, replicate) to time in minutes."""

    mapping: Dict[Tuple[str, int], float] = field(default_factory=dict)


@dataclass
class PreprocessingConfig:
    """Preprocessing parameters."""

    pseudocount: float = 1.0
    missingness_strategy: str = "keep"
    min_localization_prob: float = 0.75
    baseline_time: float = 0.0


@dataclass
class ModelConfig:
    """GP model / MCMC parameters."""

    method: str = "gp_derivative"
    length_scale: float = 30.0
    noise_level: float = 0.5
    n_mcmc_samples: int = 1000
    n_mcmc_tune: int = 1000
    random_seed: int = 42


@dataclass
class PipelineConfig:
    """Top-level pipeline configuration."""

    input_file: str = ""
    output_dir: str = "results"
    time_map: Dict[str, float] = field(default_factory=dict)
    preprocessing: PreprocessingConfig = field(default_factory=PreprocessingConfig)
    model: ModelConfig = field(default_factory=ModelConfig)
    network_file: Optional[str] = None
    cell_lines: Optional[List[str]] = None


def load_config(path: str) -> PipelineConfig:
    """Load a :class:`PipelineConfig` from a YAML file.

    Parameters
    ----------
    path : str
        Path to YAML configuration file.

    Returns
    -------
    PipelineConfig
    """
    try:
        import yaml
    except ImportError as e:
        raise ImportError(
            "PyYAML is required for config loading: pip install pyyaml"
        ) from e

    with open(path, "r") as fh:
        data = yaml.safe_load(fh) or {}

    preprocessing = PreprocessingConfig(**data.pop("preprocessing", {}))
    model = ModelConfig(**data.pop("model", {}))

    return PipelineConfig(
        preprocessing=preprocessing,
        model=model,
        **{k: v for k, v in data.items() if k in PipelineConfig.__dataclass_fields__},
    )


def save_config(config: PipelineConfig, path: str) -> None:
    """Serialize *config* to a YAML file.

    Parameters
    ----------
    config : PipelineConfig
    path : str
        Destination path.
    """
    try:
        import yaml
    except ImportError as e:
        raise ImportError(
            "PyYAML is required for config saving: pip install pyyaml"
        ) from e

    import dataclasses

    def _to_dict(obj):
        if dataclasses.is_dataclass(obj):
            return {k: _to_dict(v) for k, v in dataclasses.asdict(obj).items()}
        return obj

    data = _to_dict(config)
    with open(path, "w") as fh:
        yaml.dump(data, fh, default_flow_style=False)
    logger.info("Saved config to %s", path)
