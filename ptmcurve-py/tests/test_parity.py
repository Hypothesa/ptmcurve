"""Each function writes what the `ptmcurve` command writes for the same invented input and options."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import ptmcurve
from conftest import FIXTURES, run_cli

# Values that differ from run to run however the bundle is written.
_VOLATILE = {"runtime_s", "seconds"}


def _strip(v):
    if isinstance(v, dict):
        return {k: _strip(x) for k, x in v.items() if k not in _VOLATILE}
    if isinstance(v, list):
        return [_strip(x) for x in v]
    return v


def assert_same_bundle(a: Path, b: Path) -> None:
    files_a = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
    files_b = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
    assert files_a == files_b
    for name in files_a:
        if name == "metadata.json":
            ma = json.loads((a / name).read_text())
            mb = json.loads((b / name).read_text())
            assert _strip(ma) == _strip(mb)
        else:
            assert (a / name).read_bytes() == (b / name).read_bytes(), name


def test_convert_matches_cli(cli, maxquant, tmp_path):
    out_cli = tmp_path / "cli.csv"
    r = run_cli(cli, "convert", maxquant, "--out", out_cli, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    got = ptmcurve.convert(maxquant, tmp_path / "py.csv")
    assert got.path == tmp_path / "py.csv"
    assert got.path.read_bytes() == out_cli.read_bytes()
    prov_cli = json.loads(Path(f"{out_cli}.provenance.json").read_text())
    prov_py = json.loads(Path(f"{got.path}.provenance.json").read_text())
    assert prov_py == prov_cli
    assert got.dropped == prov_cli["dropped"]
    assert sum(got.dropped.values()) >= 2  # the decoy and the contaminant
    assert got.notes == prov_cli["notes"]
    assert got.design is None


def test_convert_with_design_returns_what_inspect_reports(cli, maxquant, design_table, tmp_path):
    r = run_cli(cli, "inspect", maxquant, "--design", design_table, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    inspected = json.loads(r.stdout)
    got = ptmcurve.convert(maxquant, tmp_path / "py.csv", design=design_table)
    assert got.design == inspected["design"]
    assert got.dropped == inspected["rows_dropped"]
    r = run_cli(cli, "convert", maxquant, "--out", tmp_path / "cli.csv", cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    assert got.path.read_bytes() == (tmp_path / "cli.csv").read_bytes()


def test_entities_matches_cli(cli, tmp_path):
    src = FIXTURES / "ptmweave" / "in.csv"
    r = run_cli(cli, "entities", "--input", src, "--out", tmp_path / "cli.csv", cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    got = ptmcurve.entities(src, tmp_path / "py.csv")
    assert got == tmp_path / "py.csv"
    assert got.read_bytes() == (tmp_path / "cli.csv").read_bytes()


@pytest.mark.parametrize(
    ("cli_args", "kwargs"),
    [
        ([], {}),
        (["--no-stats", "--no-plot"], {"no_stats": True, "no_plot": True}),
        (
            ["--kernel", "matern32", "--samples", "3", "--seed", "7", "--covariance", "--shapes", "--no-plot"],
            {"kernel": "matern32", "samples": 3, "seed": 7, "covariance": True, "shapes": True, "no_plot": True},
        ),
        (
            ["--grid", "0,10,30,60", "--fixed-hyper", "20,1,0.1", "--stats-nsim", "50", "--no-plot"],
            {"grid": [0, 10, 30, 60], "fixed_hyper": (20, 1, 0.1), "stats_nsim": 50, "no_plot": True},
        ),
    ],
)
def test_smooth_long_table_matches_cli(cli, long_table, tmp_path, cli_args, kwargs):
    common = ["--value-type", "log2-intensity", "--time-unit", "min"]
    r = run_cli(cli, "smooth", "--input", long_table, "--out", tmp_path / "cli", *common, *cli_args, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    b = ptmcurve.smooth(long_table, tmp_path / "py", value_type="log2-intensity", time_unit="min", **kwargs)
    assert isinstance(b, ptmcurve.Bundle)
    assert b.folder == tmp_path / "py"
    assert_same_bundle(tmp_path / "cli", tmp_path / "py")


def test_smooth_tool_output_with_design_matches_cli(cli, maxquant, design_table, tmp_path):
    args = ["--design", design_table, "--dataset-id", "mq", "--no-plot"]
    r = run_cli(cli, "smooth", "--input", maxquant, "--out", tmp_path / "cli", *args, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    ptmcurve.smooth(maxquant, tmp_path / "py", design=design_table, dataset_id="mq", no_plot=True)
    assert_same_bundle(tmp_path / "cli", tmp_path / "py")


def test_smooth_with_id_map_matches_cli(cli, tmp_path):
    src = FIXTURES / "ptmweave" / "in.csv"
    idmap = FIXTURES / "ptmweave" / "idmap.csv"
    args = ["--value-type", "log2-fc", "--time-unit", "h", "--id-map", idmap, "--no-plot"]
    r = run_cli(cli, "smooth", "--input", src, "--out", tmp_path / "cli", *args, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    ptmcurve.smooth(src, tmp_path / "py", "log2-fc", "h", idmap, no_plot=True)
    assert_same_bundle(tmp_path / "cli", tmp_path / "py")


def test_smooth_errors_carry_the_cli_message(cli, long_table, tmp_path):
    r = run_cli(cli, "smooth", "--input", long_table, "--out", tmp_path / "cli", cwd=tmp_path)
    assert r.returncode != 0
    message = r.stderr.strip().splitlines()[-1].removeprefix("error: ")
    with pytest.raises(ptmcurve.PtmcurveError) as e:
        ptmcurve.smooth(long_table, tmp_path / "py")
    assert str(e.value) == message
