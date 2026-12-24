"""Shared fixtures. All data here is invented."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "fixtures"

SAMPLES = [f"A_{t}min_{r}" for r in (1, 2) for t in (0, 15, 60)]


def _cli() -> Path | None:
    env = os.environ.get("PTMCURVE_BIN")
    if env:
        return Path(env).resolve()
    for profile in ("release", "debug"):
        p = REPO / "target" / profile / ("ptmcurve.exe" if os.name == "nt" else "ptmcurve")
        if p.is_file():
            return p
    found = shutil.which("ptmcurve")
    return Path(found) if found else None


@pytest.fixture(scope="session")
def cli() -> Path:
    """The `ptmcurve` binary (cargo build --features cli), for the parity tests."""
    p = _cli()
    if p is None:
        pytest.skip("no ptmcurve binary: run `cargo build --features cli` or set PTMCURVE_BIN")
    return p


def run_cli(cli: Path, *args: str | os.PathLike[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [os.fspath(cli), "--progress", "none", *map(os.fspath, args)],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


def _intensity(site: int, sample: str) -> str:
    t = int(sample.split("_")[1].removesuffix("min"))
    r = int(sample.split("_")[2])
    if site == 3 and sample == "A_15min_2":
        return "0"  # a missing value (MaxQuant writes 0)
    v = 2.0 ** (20 + site + (site % 3) * math.log1p(t) / 3 + 0.05 * r)
    return f"{v:.1f}"


@pytest.fixture
def maxquant(tmp_path: Path) -> Path:
    """An invented MaxQuant ``Phospho (STY)Sites.txt``: six sites, six samples, one decoy and one contaminant row."""
    header = [
        "Proteins",
        "Positions within proteins",
        "Leading proteins",
        "Localization prob",
        "Amino acid",
        "Phospho (STY) Probabilities",
        "Intensity",
        *[f"Intensity {s}" for s in SAMPLES],
        "Reverse",
        "Potential contaminant",
    ]
    lines = ["\t".join(header)]
    rows = [(f"P0000{i}", str(10 * i + 5), "STY"[i % 3], "", "") for i in range(1, 7)]
    rows += [("REV__P9", "5", "S", "+", ""), ("CON__P8", "7", "T", "", "+")]
    for i, (prot, pos, aa, rev, con) in enumerate(rows, start=1):
        values = [_intensity(i, s) for s in SAMPLES]
        lines.append("\t".join([prot, pos, prot, "0.9", aa, "AAS(0.9)K", "1", *values, rev, con]))
    d = tmp_path / "mq"
    d.mkdir()
    p = d / "Phospho (STY)Sites.txt"
    p.write_text("\n".join(lines) + "\n")
    return p


@pytest.fixture
def design_table(tmp_path: Path) -> Path:
    """A design table for the invented MaxQuant samples, in hours (converted to minutes)."""
    p = tmp_path / "design.csv"
    rows = ["sample,condition,replicate,time,time_unit"]
    for s in SAMPLES:
        _, t, r = s.split("_")
        rows.append(f"{s},A,{r},{int(t.removesuffix('min')) / 60},h")
    p.write_text("\n".join(rows) + "\n")
    return p


@pytest.fixture
def long_table() -> Path:
    """The invented long table of the Rust bundle-format tests (12 sites, 2 conditions)."""
    return FIXTURES / "bundle_v030_input.csv"
