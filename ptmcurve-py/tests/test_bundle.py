"""Bundle reads the files `ptmcurve smooth` writes; logging, progress and argument errors."""

from __future__ import annotations

import csv
import json
import logging
import math

import pytest

import ptmcurve


@pytest.fixture(scope="module")
def bundles(tmp_path_factory):
    from conftest import FIXTURES

    d = tmp_path_factory.mktemp("bundles")
    src = FIXTURES / "bundle_v030_input.csv"
    on = ptmcurve.smooth(src, d / "on", "log2-intensity", "min", no_plot=True)
    off = ptmcurve.smooth(src, d / "off", "log2-intensity", "min", no_stats=True, no_plot=True)
    return on, off


def _rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def _same(cell: str, value) -> bool:
    if cell == "":
        return value is None or (isinstance(value, float) and math.isnan(value))
    if cell in ("true", "false"):
        return bool(value) == (cell == "true")
    try:
        x = float(cell)
    except ValueError:
        return str(value) == cell
    return float(value) == x or (math.isinf(x) and math.isinf(float(value)))


@pytest.mark.parametrize("name", ["curves", "series", "observations", "stats", "contrasts"])
def test_tables_hold_the_csv(bundles, name):
    b = bundles[0]
    table = getattr(b, name)
    rows = _rows(b.folder / f"{name}.csv")
    assert list(table.columns) == list(rows[0])
    assert len(table) == len(rows)
    for i, row in enumerate(rows):
        for col, cell in row.items():
            assert _same(cell, table.iloc[i][col]), (name, i, col, cell, table.iloc[i][col])


def test_ids_and_labels_stay_text(bundles):
    obs = bundles[0].observations
    assert obs["replicate"].map(type).eq(str).all()
    assert obs["site_id"].map(type).eq(str).all()


def test_metadata_is_the_json(bundles):
    b = bundles[0]
    assert b.metadata == json.loads((b.folder / "metadata.json").read_text())


def test_stats_none_without_statistics(bundles):
    off = bundles[1]
    assert off.stats is None
    assert off.contrasts is None
    assert len(off.curves) == len(bundles[0].curves)


def test_not_a_bundle(tmp_path):
    with pytest.raises(ptmcurve.PtmcurveError, match="not a ptmcurve bundle"):
        ptmcurve.Bundle(tmp_path)


def test_messages_reach_python_logging(long_table, tmp_path, caplog):
    with caplog.at_level(logging.INFO, logger="ptmcurve"):
        ptmcurve.smooth(long_table, tmp_path / "b", "log2-intensity", "min", no_plot=True)
    texts = [r.getMessage() for r in caplog.records if r.name == "ptmcurve"]
    assert any(t.startswith("pooled hyperparameters") for t in texts), texts
    assert any(t.startswith(f"wrote bundle to {tmp_path / 'b'}") for t in texts), texts


def test_progress_reports_and_raises(long_table, tmp_path):
    seen = []
    ptmcurve.smooth(long_table, tmp_path / "a", "log2-intensity", "min", no_plot=True, progress=seen.append)
    assert {u["stage"] for u in seen} >= {"hyper_fit", "smooth"}
    last = [u for u in seen if u["stage"] == "smooth"][-1]
    assert last["done"] == last["total"]

    def boom(_):
        raise RuntimeError("stop")

    with pytest.raises(RuntimeError, match="stop"):
        ptmcurve.smooth(long_table, tmp_path / "b", "log2-intensity", "min", no_plot=True, progress=boom)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"value_type": "log10"}, "invalid value_type"),
        ({"kernel": "rbf"}, "kernel"),
        ({"scale": "big"}, "invalid scale"),
        ({"mean_model": "linear"}, "invalid mean_model"),
        ({"fixed_hyper": (1, -1, 1)}, "positive"),
        ({"fixed_hyper": (1, 1, 1), "hierarchical": True}, "cannot be used together"),
        ({"entity_kind": "gene"}, "entity_kind"),
    ],
)
def test_bad_arguments_raise_value_error(long_table, tmp_path, kwargs, match):
    kwargs = {"value_type": "log2-intensity", "time_unit": "min", **kwargs}
    with pytest.raises(ValueError, match=match):
        ptmcurve.smooth(long_table, tmp_path / "x", **kwargs)
    assert not (tmp_path / "x").exists()


@pytest.fixture(scope="module")
def full(tmp_path_factory):
    from conftest import FIXTURES

    d = tmp_path_factory.mktemp("full")
    src = FIXTURES / "bundle_v030_input.csv"
    return ptmcurve.smooth(src, d / "b", "log2-intensity", "min", samples=3, covariance=True, shapes=True)


@pytest.mark.parametrize("name", ["shapes", "samples", "covariance"])
def test_optional_tables_hold_the_csv(full, bundles, name):
    table = getattr(full, name)
    rows = _rows(full.folder / f"{name}.csv")
    assert list(table.columns) == list(rows[0])
    assert len(table) == len(rows)
    for i in (0, len(rows) // 2, len(rows) - 1):
        for col, cell in rows[i].items():
            assert _same(cell, table.iloc[i][col]), (name, i, col, cell)
    assert getattr(bundles[0], name) is None


def test_shapes_weights(full):
    assert {"w_constant", "w_saturating", "w_transient"} <= set(full.shapes.columns)


def test_page_is_the_html_smooth_wrote(full, bundles):
    assert full.page() == full.folder / "figures" / "curves.html"
    assert full.page().read_text().lstrip().lower().startswith("<!doctype html")
    with pytest.raises(ptmcurve.PtmcurveError, match="no_plot"):
        bundles[0].page()


def test_plot_argument_errors(full):
    with pytest.raises(ValueError, match="invalid rank"):
        ptmcurve.plot(full, rank="size")
    with pytest.raises(ValueError, match="cannot be used together"):
        ptmcurve.plot(full, log_time=1.0, linear_time=True)
