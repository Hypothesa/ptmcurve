"""ptmcurve from Python: the ``ptmcurve`` commands as functions, and a bundle as DataFrames.

* :func:`convert` is ``ptmcurve convert``: a quantified file to the canonical long table (and its
  ``.provenance.json``).
* :func:`entities` is ``ptmcurve entities``: the entity table for ``ptmweave map --key site_id``.
* :func:`smooth` is ``ptmcurve smooth``: the same options with the same defaults (``--no-stats`` is
  ``no_stats=True``, ``--fixed-hyper L,SF2,SN2`` is ``fixed_hyper=(L, SF2, SN2)``, and so on). It returns the
  :class:`Bundle` it wrote.
* :class:`Bundle` reads a bundle folder: ``curves``, ``series``, ``observations``, ``stats``, ``contrasts`` as pandas
  DataFrames and ``metadata`` as a dict.

The work runs in Rust with the GIL released and calls the core crate's functions as the command line does, so a
bundle written here is the bundle ``ptmcurve smooth`` writes for the same input and options. Messages go to the
``logging`` logger ``"ptmcurve"`` with the text the command line prints (``logging.basicConfig(level="INFO")`` shows
them); ``RUST_LOG`` sets the filter as for the binary. Errors raise :class:`PtmcurveError` with the message the
command line prints after ``error:``; a bad argument value raises :class:`ValueError`.
"""

from __future__ import annotations

import json as _json
import os as _os
from collections.abc import Callable, Sequence
from functools import cached_property
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

from . import _ptmcurve
from ._ptmcurve import DEFAULT_MIN_LOCALIZATION, DEFAULT_N_SIM, PtmcurveError, __version__

if TYPE_CHECKING:  # pragma: no cover
    import pandas as pd

__all__ = [
    "DEFAULT_MIN_LOCALIZATION",
    "DEFAULT_N_SIM",
    "Bundle",
    "Converted",
    "PtmcurveError",
    "__version__",
    "convert",
    "entities",
    "smooth",
]

StrPath = str | _os.PathLike[str]

# Columns that hold labels or ids: read as text, so "1" stays "1" and "NA" stays "NA".
_TEXT_COLUMNS = (
    "site_id",
    "condition",
    "replicate",
    "tech_replicate",
    "sample",
    "ptm_id",
    "protein",
    "gene",
    "residue",
    "ptm",
    "reason",
    "entity_kind",
)


class Converted(NamedTuple):
    """What :func:`convert` wrote and dropped."""

    path: Path
    """The canonical long table (CSV); ``<path>.provenance.json`` is next to it."""
    dropped: dict[str, int]
    """Rows left out, by reason (``rows_dropped`` of ``ptmcurve inspect``)."""
    notes: list[str]
    """What the reader inferred or skipped."""
    design: dict[str, Any] | None
    """The design resolved from ``design=`` (as ``ptmcurve inspect --design`` reports it), or ``None``."""


def convert(file: StrPath, out: StrPath, design: StrPath | None = None) -> Converted:
    """``ptmcurve convert FILE --out OUT``.

    Writes the canonical long table to ``out`` and ``<out>.provenance.json``, exactly as the command does. With
    ``design`` (an SDRF or a design table), the design is also resolved for the file's samples, as
    ``ptmcurve inspect --design`` does, and returned; it raises if the design does not fit. The table written is the
    same either way: it has one row per site and sample, and the design maps each sample to condition, replicate and
    time.
    """
    report = _json.loads(
        _ptmcurve.run_convert(_os.fspath(file), _os.fspath(out), None if design is None else _os.fspath(design))
    )
    return Converted(
        path=Path(out),
        dropped=dict(report["rows_dropped"]),
        notes=list(report["notes"]),
        design=report["design"],
    )


def entities(input: StrPath, out: StrPath, entity_kind: str = "ptm_site") -> Path:  # noqa: A002 - the CLI's name
    """``ptmcurve entities --input INPUT --out OUT``: the entity table for ``ptmweave map --key site_id``.

    Give what ``ptmweave map`` writes for it to :func:`smooth` as ``id_map``. Returns ``out``.
    """
    _ptmcurve.run_entities(_os.fspath(input), _os.fspath(out), entity_kind)
    return Path(out)


def smooth(
    input: StrPath,  # noqa: A002 - the CLI's name
    out: StrPath,
    value_type: str | None = None,
    time_unit: str | None = None,
    id_map: StrPath | None = None,
    *,
    design: StrPath | None = None,
    entity_kind: str = "ptm_site",
    min_localization_prob: float = DEFAULT_MIN_LOCALIZATION,
    dataset_id: str = "unnamed",
    log_warp_offset: float | None = None,
    mean_model: str | None = None,
    grid: Sequence[float] | None = None,
    extrapolate: bool = False,
    samples: int = 0,
    covariance: bool = False,
    shapes: bool = False,
    seed: int = 0,
    no_stats: bool = False,
    ref_time: float | None = None,
    stats_nsim: int = DEFAULT_N_SIM,
    kernel: str = "matern52",
    scale: str = "ml",
    fixed_hyper: tuple[float, float, float] | None = None,
    hierarchical: bool = False,
    num_tune: int = 500,
    num_draws: int = 500,
    num_chains: int = 4,
    max_tree_depth: int = 8,
    keep_draws: int = 100,
    no_plot: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
) -> Bundle:
    """``ptmcurve smooth --input INPUT --out OUT ...``; returns the :class:`Bundle` written to ``out``.

    Every keyword is the command's option of the same name (``--value-type`` is ``value_type``, ``--no-stats`` is
    ``no_stats=True``), with the same default; ``ptmcurve smooth --help`` describes them. ``value_type`` takes the
    command's values (``log2-intensity``, ``log2-ratio``, ``log2-fc``; underscores also work). ``id_map`` is what
    ``ptmweave map --key site_id`` wrote for :func:`entities` of this input.

    ``progress``, if given, is called with ``{"stage", "done", "total", "non_converged"}`` while the curves are
    fitted (stages ``setup``, ``hyper_fit``, ``smooth``); an exception it raises is raised when the run ends.
    """
    _ptmcurve.run_smooth(
        _os.fspath(input),
        _os.fspath(out),
        design=None if design is None else _os.fspath(design),
        entity_kind=entity_kind,
        id_map=None if id_map is None else _os.fspath(id_map),
        min_localization_prob=min_localization_prob,
        value_type=value_type,
        time_unit=time_unit,
        dataset_id=dataset_id,
        log_warp_offset=log_warp_offset,
        mean_model=mean_model,
        grid=None if grid is None else [float(t) for t in grid],
        extrapolate=extrapolate,
        samples=samples,
        covariance=covariance,
        shapes=shapes,
        seed=seed,
        no_stats=no_stats,
        ref_time=ref_time,
        stats_nsim=stats_nsim,
        kernel=kernel,
        scale=scale,
        fixed_hyper=None if fixed_hyper is None else tuple(float(v) for v in fixed_hyper),
        hierarchical=hierarchical,
        num_tune=num_tune,
        num_draws=num_draws,
        num_chains=num_chains,
        max_tree_depth=max_tree_depth,
        keep_draws=keep_draws,
        no_plot=no_plot,
        progress=progress,
    )
    return Bundle(out)


class Bundle:
    """A bundle folder written by ``ptmcurve smooth``, its tables read as pandas DataFrames.

    Each table is read once, when first used, from the CSV of the same name (``docs/bundle.md`` explains the
    columns): an empty field is missing (NaN), ``inf`` is infinite, ``true``/``false`` are booleans, and id and label
    columns stay text. ``stats`` and ``contrasts`` are ``None`` when the bundle has none (statistics off, or a mode
    without them).
    """

    def __init__(self, folder: StrPath) -> None:
        self.folder = Path(folder)
        if not (self.folder / "metadata.json").is_file():
            raise PtmcurveError(f"{self.folder}: not a ptmcurve bundle (no metadata.json)")

    def __repr__(self) -> str:
        return f"Bundle({str(self.folder)!r})"

    def _table(self, name: str) -> pd.DataFrame | None:
        path = self.folder / f"{name}.csv"
        if not path.is_file():
            return None
        import pandas as pd

        with path.open(newline="") as f:
            header = f.readline().strip().split(",")
        dtype = {c: str for c in _TEXT_COLUMNS if c in header}
        return pd.read_csv(path, dtype=dtype, keep_default_na=False, na_values=[""])

    def _required(self, name: str) -> pd.DataFrame:
        t = self._table(name)
        if t is None:
            raise PtmcurveError(f"{self.folder}: the bundle has no {name}.csv")
        return t

    @cached_property
    def curves(self) -> pd.DataFrame:
        """``curves.csv``: posterior mean, SD and velocity of each series on the grid."""
        return self._required("curves")

    @cached_property
    def series(self) -> pd.DataFrame:
        """``series.csv``: one row per (site, condition) series."""
        return self._required("series")

    @cached_property
    def observations(self) -> pd.DataFrame:
        """``observations.csv``: every input row, unchanged, with ``used`` and ``noise_sd``."""
        return self._required("observations")

    @cached_property
    def stats(self) -> pd.DataFrame | None:
        """``stats.csv`` (one row per series), or ``None`` when the bundle has no statistics."""
        return self._table("stats")

    @cached_property
    def contrasts(self) -> pd.DataFrame | None:
        """``contrasts.csv`` (series × observed time), or ``None`` when the bundle has no statistics."""
        return self._table("contrasts")

    @cached_property
    def metadata(self) -> dict[str, Any]:
        """``metadata.json``: provenance, hyperparameters, options and the statistics' settings."""
        with (self.folder / "metadata.json").open() as f:
            return _json.load(f)
