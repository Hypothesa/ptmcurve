"""Tests for phospho_velocity.network.kinase_substrate.KinaseSubstrateNetwork."""

import textwrap

import pytest

from phospho_velocity.network.kinase_substrate import KinaseSubstrateNetwork


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write_tmp_tsv(tmp_path, content: str, filename: str = "network.tsv") -> str:
    """Write *content* to a temp TSV file and return its path as str."""
    p = tmp_path / filename
    p.write_text(textwrap.dedent(content))
    return str(p)


# ---------------------------------------------------------------------------
# Legacy format  (substrate_site column)
# ---------------------------------------------------------------------------


def test_load_legacy_format(tmp_path):
    """load_from_file accepts the legacy substrate_site column layout."""
    tsv = _write_tmp_tsv(
        tmp_path,
        """\
        kinase\tsubstrate_site\tscore
        CK2\tENSP00000001146_S460\t0.9
        CK2\tENSP00000001146_T120\t0.75
        PKA\tENSP00000001146_S460\t0.8
        """,
    )
    net = KinaseSubstrateNetwork().load_from_file(tsv)

    assert "ENSP00000001146_S460" in net.get_substrates("CK2")
    assert "CK2" in net.get_kinases("ENSP00000001146_S460")
    assert "PKA" in net.get_kinases("ENSP00000001146_S460")


# ---------------------------------------------------------------------------
# Current format  (substrate + site columns, produced by make_network_file.py)
# ---------------------------------------------------------------------------


def test_load_current_format(tmp_path):
    """load_from_file accepts the current substrate/site column layout."""
    tsv = _write_tmp_tsv(
        tmp_path,
        """\
        kinase\tsubstrate\tsite\tscore
        CK2\tENSP00000001146\tS460\t0.9
        CK2\tENSP00000001146\tT120\t0.75
        PKA\tENSP00000001146\tS460\t0.8
        """,
    )
    net = KinaseSubstrateNetwork().load_from_file(tsv)

    # substrate_site key must be "{substrate}_{site}"
    assert "ENSP00000001146_S460" in net.get_substrates("CK2")
    assert "CK2" in net.get_kinases("ENSP00000001146_S460")
    assert "PKA" in net.get_kinases("ENSP00000001146_S460")


def test_load_current_format_score(tmp_path):
    """Scores are correctly loaded from the current format."""
    tsv = _write_tmp_tsv(
        tmp_path,
        """\
        kinase\tsubstrate\tsite\tscore
        CK2\tENSP00000001146\tS460\t0.9
        """,
    )
    net = KinaseSubstrateNetwork().load_from_file(tsv)
    assert net._scores[("CK2", "ENSP00000001146_S460")] == pytest.approx(0.9)


# ---------------------------------------------------------------------------
# Missing / bad format
# ---------------------------------------------------------------------------


def test_load_missing_columns_raises(tmp_path):
    """load_from_file raises ValueError when required columns are absent."""
    tsv = _write_tmp_tsv(
        tmp_path,
        """\
        kinase\tposterior
        CK2\t0.9
        """,
    )
    with pytest.raises(ValueError, match="kinase"):
        KinaseSubstrateNetwork().load_from_file(tsv)


# ---------------------------------------------------------------------------
# regularization_prior consistency
# ---------------------------------------------------------------------------


def test_regularization_prior_after_current_format_load(tmp_path):
    """regularization_prior returns sensible weights after loading current format."""
    tsv = _write_tmp_tsv(
        tmp_path,
        """\
        kinase\tsubstrate\tsite\tscore
        CK2\tENSP00000001146\tS460\t0.9
        PKA\tENSP00000001146\tS460\t0.8
        """,
    )
    net = KinaseSubstrateNetwork().load_from_file(tsv)

    # Site with 2 kinases → weight = 1/(1+2) = 1/3
    w = net.regularization_prior("ENSP00000001146_S460")
    assert w == pytest.approx(1.0 / 3.0)

    # Unknown site → weight = 1/(1+0) = 1
    assert net.regularization_prior("UNKNOWN_X99") == pytest.approx(1.0)
