"""``noise="per_series"`` (opt-in, ``--noise per_series``) writes what the command writes; the default is pooled."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import ptmcurve
from conftest import run_cli
from test_parity import assert_same_bundle


def _table(path: Path) -> Path:
    """Invented: 10 sites, 4 times, 3 replicates; odd sites four times noisier."""
    rows = ["site_id,condition,replicate,time,value"]
    k = 0
    for s in range(10):
        sd = 0.4 if s % 2 else 0.1
        for t in (0, 10, 30, 60):
            for r in range(3):
                k += 1
                z = math.sin(12.9898 * k) * 43758.5453 % 1.0 * 2 - 1
                rows.append(f"S{s},A,{r},{t},{20 + 0.5 * math.sin(t / 20) + sd * 1.7 * z:.6f}")
    path.write_text("\n".join(rows) + "\n")
    return path


def test_per_series_matches_cli(cli, tmp_path):
    table = _table(tmp_path / "in.csv")
    args = ["--value-type", "log2-intensity", "--time-unit", "min", "--noise", "per_series"]
    r = run_cli(cli, "smooth", "--input", table, "--out", tmp_path / "cli", *args, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    b = ptmcurve.smooth(table, tmp_path / "py", "log2-intensity", "min", noise="per_series")
    assert_same_bundle(tmp_path / "cli", tmp_path / "py")
    assert b.metadata["noise"]["mode"] == "per_series"
    assert b.stats is None
    f = b.series.set_index("site_id")["noise_factor"]
    assert f[["S1", "S3", "S5"]].min() > f[["S0", "S2", "S4"]].max()


def test_default_is_pooled(tmp_path):
    b = ptmcurve.smooth(_table(tmp_path / "in.csv"), tmp_path / "b", "log2-intensity", "min", no_plot=True)
    assert "noise" not in b.metadata
    assert "noise_factor" not in b.series.columns
    assert b.stats is not None


def test_noise_value_is_checked(tmp_path):
    with pytest.raises(ValueError, match="possible values: pooled, per_series"):
        ptmcurve.smooth(_table(tmp_path / "in.csv"), tmp_path / "b", "log2-intensity", "min", noise="series")
