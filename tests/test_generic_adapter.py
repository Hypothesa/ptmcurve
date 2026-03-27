"""Tests for phospho_velocity.io.generic.GenericLongFormatAdapter."""

import os
import tempfile

import pandas as pd
import pytest

from phospho_velocity.config import GenericInputSchema
from phospho_velocity.io.generic import GenericLongFormatAdapter
from phospho_velocity.io.base import CANONICAL_COLUMNS


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_generic_csv(
    *,
    site_id_col: str = "phosphosite",
    gene_col: str = "Gene",
    cell_line_col: str = "sample",
    replicate_col: str = "rep",
    intensity_col: str = "log2_ratio",
    locprob_col: str = "locprob",
) -> str:
    """Build a synthetic 5-row CSV with custom column names."""
    rows = [
        f"{site_id_col},{gene_col},{cell_line_col},{replicate_col},{intensity_col},{locprob_col}",
        "PROT1_S100,PROT1,ES2,1,1.5,0.98",
        "PROT1_S100,PROT1,ES2,2,2.0,0.95",
        "PROT2_T200,PROT2,ES2,1,0.5,0.80",
        "PROT2_T200,PROT2,KOC7C,1,1.2,0.90",
        "PROT3_Y300,PROT3,KOC7C,2,0.8,0.75",
    ]
    return "\n".join(rows) + "\n"


def _write_temp_csv(content: str) -> str:
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as fh:
        fh.write(content)
        return fh.name


# ---------------------------------------------------------------------------
# Basic parsing
# ---------------------------------------------------------------------------


def test_generic_adapter_parses_5_rows() -> None:
    csv_content = _make_generic_csv()
    path = _write_temp_csv(csv_content)
    try:
        schema = GenericInputSchema(
            site_id_col="phosphosite",
            gene_col="Gene",
            cell_line_col="sample",
            replicate_col="rep",
            intensity_col="log2_ratio",
            locprob_col="locprob",
        )
        adapter = GenericLongFormatAdapter(schema=schema)
        df = adapter.parse(path)
        assert len(df) == 5
    finally:
        os.unlink(path)


def test_generic_adapter_canonical_columns() -> None:
    """Output must contain all canonical column names."""
    csv_content = _make_generic_csv()
    path = _write_temp_csv(csv_content)
    try:
        schema = GenericInputSchema(
            site_id_col="phosphosite",
            gene_col="Gene",
            cell_line_col="sample",
            replicate_col="rep",
            intensity_col="log2_ratio",
            locprob_col="locprob",
        )
        adapter = GenericLongFormatAdapter(schema=schema)
        df = adapter.parse(path)
        for col in CANONICAL_COLUMNS:
            assert col in df.columns, f"Missing canonical column: {col}"
    finally:
        os.unlink(path)


def test_generic_adapter_values_correct() -> None:
    """Parsed values should match source data."""
    csv_content = _make_generic_csv()
    path = _write_temp_csv(csv_content)
    try:
        schema = GenericInputSchema(
            site_id_col="phosphosite",
            gene_col="Gene",
            cell_line_col="sample",
            replicate_col="rep",
            intensity_col="log2_ratio",
            locprob_col="locprob",
        )
        adapter = GenericLongFormatAdapter(schema=schema)
        df = adapter.parse(path)
        row = df[df["site_id"] == "PROT1_S100"].iloc[0]
        assert row["gene"] == "PROT1"
        assert row["cell_line"] == "ES2"
        assert row["intensity"] == pytest.approx(1.5)
        assert row["localization_probability"] == pytest.approx(0.98)
    finally:
        os.unlink(path)


# ---------------------------------------------------------------------------
# No locprob column
# ---------------------------------------------------------------------------


def test_generic_adapter_no_locprob() -> None:
    """When locprob_col is None, localization_probability column should be NaN."""
    csv_content = "phosphosite,Gene,sample,rep,log2_ratio\nPROT1_S100,PROT1,ES2,1,1.5\n"
    path = _write_temp_csv(csv_content)
    try:
        schema = GenericInputSchema(
            site_id_col="phosphosite",
            gene_col="Gene",
            cell_line_col="sample",
            replicate_col="rep",
            intensity_col="log2_ratio",
            locprob_col=None,
        )
        adapter = GenericLongFormatAdapter(schema=schema)
        df = adapter.parse(path)
        assert "localization_probability" in df.columns
        assert df["localization_probability"].isna().all()
    finally:
        os.unlink(path)


# ---------------------------------------------------------------------------
# Missing columns raise ValueError
# ---------------------------------------------------------------------------


def test_generic_adapter_missing_column_raises() -> None:
    """Missing a required source column should raise ValueError."""
    # CSV has no 'Gene' column
    csv_content = "phosphosite,sample,rep,log2_ratio\nPROT1_S100,ES2,1,1.5\n"
    path = _write_temp_csv(csv_content)
    try:
        schema = GenericInputSchema(
            site_id_col="phosphosite",
            gene_col="Gene",  # not in CSV
            cell_line_col="sample",
            replicate_col="rep",
            intensity_col="log2_ratio",
        )
        adapter = GenericLongFormatAdapter(schema=schema)
        with pytest.raises(ValueError, match="required source columns missing"):
            adapter.parse(path)
    finally:
        os.unlink(path)


# ---------------------------------------------------------------------------
# validate_columns
# ---------------------------------------------------------------------------


def test_validate_columns_all_present() -> None:
    df = pd.DataFrame(
        {
            "site_id": ["A"],
            "gene": ["G1"],
            "cell_line": ["ES2"],
            "replicate": [1],
            "intensity": [1.0],
            "localization_probability": [0.9],
        }
    )
    adapter = GenericLongFormatAdapter()
    missing = adapter.validate_columns(df)
    assert missing == []


def test_validate_columns_reports_missing() -> None:
    df = pd.DataFrame({"site_id": ["A"], "gene": ["G1"]})
    adapter = GenericLongFormatAdapter()
    missing = adapter.validate_columns(df)
    assert "cell_line" in missing
    assert "replicate" in missing
    assert "intensity" in missing
