"""
Configuration system for phospho-velocity pipeline.

Uses Python dataclasses to keep dependencies minimal (no pydantic required).
Supports loading from and saving to YAML files.
"""

import csv
import json
import logging
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import pandas as pd

logger = logging.getLogger(__name__)


@dataclass
class TimeMap:
    """Mapping from ``(cell_line, replicate)`` to time in minutes.

    Parameters
    ----------
    mapping : dict
        Dictionary with ``(cell_line_label, replicate_index)`` keys and
        ``time_in_minutes`` float values.
    """

    mapping: Dict[Tuple[str, int], float] = field(default_factory=dict)

    # ------------------------------------------------------------------
    @classmethod
    def from_dict(cls, d: Dict) -> "TimeMap":
        """Construct a :class:`TimeMap` from a plain dictionary.

        The dictionary keys must be 2-tuples ``(cell_line, replicate)`` or
        strings in the form ``"cell_line_replicate"`` (split on the last
        underscore).

        Parameters
        ----------
        d : dict
            Source mapping.

        Returns
        -------
        TimeMap
        """
        parsed: Dict[Tuple[str, int], float] = {}
        for k, v in d.items():
            if isinstance(k, tuple):
                parsed[(str(k[0]), int(k[1]))] = float(v)
            elif isinstance(k, str) and "_" in k:
                parts = k.rsplit("_", 1)
                parsed[(parts[0], int(parts[1]))] = float(v)
            else:
                raise ValueError(
                    f"Unsupported key format for TimeMap: {k!r}. "
                    "Expected (cell_line, replicate) tuple or 'cell_line_replicate' string."
                )
        return cls(mapping=parsed)

    # ------------------------------------------------------------------
    @classmethod
    def from_csv(cls, path: str) -> "TimeMap":
        """Load a :class:`TimeMap` from a CSV file.

        The CSV must have columns ``cell_line``, ``replicate``, ``time_min``
        (with a header row).

        Parameters
        ----------
        path : str
            Path to the CSV file.

        Returns
        -------
        TimeMap
        """
        parsed: Dict[Tuple[str, int], float] = {}
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh)
            required = {"cell_line", "replicate", "time_min"}
            if reader.fieldnames is None or not required.issubset(
                set(reader.fieldnames)
            ):
                raise ValueError(
                    f"TimeMap CSV must contain columns {required}; "
                    f"found {list(reader.fieldnames or [])}"
                )
            for row in reader:
                key = (str(row["cell_line"]), int(row["replicate"]))
                parsed[key] = float(row["time_min"])
        return cls(mapping=parsed)

    # ------------------------------------------------------------------
    @classmethod
    def from_json(cls, path: str) -> "TimeMap":
        """Load a :class:`TimeMap` from a JSON file.

        The JSON must be an object whose keys are ``"cell_line_replicate"``
        strings and whose values are time-in-minutes floats, **or** a list of
        ``{"cell_line": ..., "replicate": ..., "time_min": ...}`` objects.

        Parameters
        ----------
        path : str
            Path to the JSON file.

        Returns
        -------
        TimeMap
        """
        with open(path) as fh:
            data = json.load(fh)
        if isinstance(data, list):
            parsed: Dict[Tuple[str, int], float] = {}
            for entry in data:
                parsed[(str(entry["cell_line"]), int(entry["replicate"]))] = float(
                    entry["time_min"]
                )
            return cls(mapping=parsed)
        # dict form
        return cls.from_dict(data)

    # ------------------------------------------------------------------
    def validate(
        self,
        df: pd.DataFrame,
        cell_line_col: str = "cell_line",
        replicate_col: str = "replicate",
    ) -> List[Tuple[str, int]]:
        """Return ``(cell_line, replicate)`` pairs in *df* not covered by the mapping.

        Parameters
        ----------
        df : pd.DataFrame
            Long-format data with *cell_line_col* and *replicate_col* columns.
        cell_line_col : str
            Column name for cell line labels.
        replicate_col : str
            Column name for replicate indices.

        Returns
        -------
        list of (str, int)
            Uncovered (cell_line, replicate) pairs; empty if all covered.
        """
        if (
            df.empty
            or cell_line_col not in df.columns
            or replicate_col not in df.columns
        ):
            return []
        unique = df[[cell_line_col, replicate_col]].drop_duplicates()
        pairs: List[Tuple[str, int]] = []
        for _, row in unique.iterrows():
            cell = row[cell_line_col]
            rep = row[replicate_col]
            # Skip rows with missing replicate — they cannot be mapped
            if pd.isna(rep):
                continue
            pairs.append((str(cell), int(rep)))
        return [p for p in pairs if p not in self.mapping]


@dataclass
class GenericInputSchema:
    """Column-name mapping for generic long-format input files.

    Parameters
    ----------
    site_id_col : str
        Column containing phosphosite identifiers.
    gene_col : str
        Column containing gene/protein names.
    cell_line_col : str
        Column containing cell line or sample labels.
    replicate_col : str
        Column containing replicate indices.
    intensity_col : str
        Column containing (log2) intensity or ratio values.
    locprob_col : str, optional
        Column containing localization probabilities.  When ``None``,
        ``σ_obs = σ_max`` is assumed for all rows.
    """

    site_id_col: str = "site_id"
    gene_col: str = "gene"
    cell_line_col: str = "cell_line"
    replicate_col: str = "replicate"
    intensity_col: str = "intensity"
    locprob_col: Optional[str] = None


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
    time_map_file: Optional[str] = None
    preprocessing: PreprocessingConfig = field(default_factory=PreprocessingConfig)
    model: ModelConfig = field(default_factory=ModelConfig)
    network_file: Optional[str] = None
    cell_lines: Optional[List[str]] = None
    adapter: str = "maxquant"
    input_schema: Optional[GenericInputSchema] = None


def _load_time_map(config: "PipelineConfig") -> Optional[TimeMap]:
    """Load :class:`TimeMap` from *config* if ``time_map_file`` is set.

    Returns ``None`` if no file is configured (caller should fall back to
    the legacy default map with a deprecation warning).

    Parameters
    ----------
    config : PipelineConfig

    Returns
    -------
    TimeMap or None
    """
    if config.time_map_file:
        path = config.time_map_file
        if path.endswith(".json"):
            return TimeMap.from_json(path)
        return TimeMap.from_csv(path)
    if not config.time_map:
        warnings.warn(
            "No time_map_file or time_map provided in PipelineConfig. "
            "Falling back to the PXD000901 hardcoded time mapping. "
            "Pass --time-map path/to/timemap.csv or set time_map_file in config. "
            "Format: cell_line,replicate,time_min",
            DeprecationWarning,
            stacklevel=3,
        )
    return None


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
