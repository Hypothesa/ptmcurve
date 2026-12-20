"""Tests for phospho_velocity.io.maxquant."""

import io
import pytest
import pandas as pd

from phospho_velocity.io.maxquant import (
    make_site_id,
    find_intensity_columns,
    parse_sample_meta,
    parse_phosphosites,
)


# ---------------------------------------------------------------------------
# make_site_id
# ---------------------------------------------------------------------------
def test_make_site_id_basic():
    row = pd.Series(
        {
            "Leading proteins": "ENSP00000001146",
            "Amino acid": "S",
            "Positions within proteins": "460",
        }
    )
    assert make_site_id(row) == "ENSP00000001146_S460"


def test_make_site_id_multiple_proteins():
    row = pd.Series(
        {
            "Leading proteins": "PROT1;PROT2",
            "Amino acid": "T",
            "Positions within proteins": "123;456",
        }
    )
    sid = make_site_id(row)
    # Should use first protein only
    assert sid.startswith("PROT1_T")


def test_make_site_id_cleans_repeated_positions():
    """Positions within proteins like '74;74;385;269' must yield only '74'."""
    row = pd.Series(
        {
            "Leading proteins": "ENSP00000263026",
            "Amino acid": "S",
            "Positions within proteins": "74;74;385;269",
        }
    )
    sid = make_site_id(row)
    assert sid == "ENSP00000263026_S74", f"Expected clean site_id, got: {sid!r}"
    assert ";" not in sid


def test_make_site_id_with_annotation_string():
    """Leading proteins containing genomic annotation (with comma) stays intact."""
    annotation = (
        "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
        ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0"
    )
    row = pd.Series(
        {
            "Leading proteins": annotation,
            "Amino acid": "S",
            "Positions within proteins": "74;74;385;269",
        }
    )
    sid = make_site_id(row)
    # Annotation string is preserved; only first position is used
    expected = annotation + "_S74"
    assert sid == expected, f"Expected {expected!r}, got: {sid!r}"
    assert ";" not in sid


def test_make_site_id_missing_fields():
    row = pd.Series({})
    sid = make_site_id(row)
    assert isinstance(sid, str)
    assert len(sid) > 0


# ---------------------------------------------------------------------------
# find_intensity_columns
# ---------------------------------------------------------------------------
def test_find_intensity_columns():
    cols = [
        "Intensity ES2_1",
        "Intensity ES2_2",
        "Intensity KOC7C_3",
        "Sequence window",
        "id",
        "Intensity",  # should NOT match (no cell line)
        "Intensity_ES2_1",  # should NOT match (no space after Intensity)
    ]
    matched = find_intensity_columns(cols)
    assert "Intensity ES2_1" in matched
    assert "Intensity ES2_2" in matched
    assert "Intensity KOC7C_3" in matched
    assert "Sequence window" not in matched
    assert "Intensity" not in matched


def test_find_intensity_columns_empty():
    assert find_intensity_columns([]) == []


# ---------------------------------------------------------------------------
# parse_sample_meta
# ---------------------------------------------------------------------------
def test_parse_sample_meta_basic():
    cl, rep = parse_sample_meta("Intensity ES2_1")
    assert cl == "ES2"
    assert rep == 1


def test_parse_sample_meta_multipart_name():
    cl, rep = parse_sample_meta("Intensity KOC7C_3")
    assert cl == "KOC7C"
    assert rep == 3


def test_parse_sample_meta_invalid():
    with pytest.raises(ValueError):
        parse_sample_meta("Not a valid column")


# ---------------------------------------------------------------------------
# parse_phosphosites (in-memory TSV)
# ---------------------------------------------------------------------------
_MINIMAL_TSV = """\
Leading proteins\tAmino acid\tPositions within proteins\tSequence window\tLocalization prob\tPotential contaminant\tReverse\tIntensity ES2_1\tIntensity ES2_2\tIntensity ES2_3
PROT1\tS\t100\tAAASSSSAAA\t0.98\t\t\t1000.0\t2000.0\t3000.0
PROT2\tT\t200\tBBBTTTTBBB\t0.85\t\t\t500.0\t0\t1500.0
CONT1\tS\t50\tCCCCCCCCCC\t0.99\t+\t\t999.0\t999.0\t999.0
REV1\tY\t300\tDDDDDDDDDD\t0.80\t\t+\t100.0\t200.0\t300.0
"""


def test_parse_phosphosites_basic():
    df = parse_phosphosites(io.StringIO(_MINIMAL_TSV))
    # contaminant and reverse should be filtered
    assert "CONT1" not in df["site_id"].str.split("_").str[0].values
    assert "REV1" not in df["site_id"].str.split("_").str[0].values
    assert len(df) > 0


def test_parse_phosphosites_columns():
    df = parse_phosphosites(io.StringIO(_MINIMAL_TSV))
    assert "site_id" in df.columns
    assert "cell_line" in df.columns
    assert "replicate" in df.columns
    assert "intensity" in df.columns


def test_parse_phosphosites_nan_kept():
    df = parse_phosphosites(io.StringIO(_MINIMAL_TSV))
    # PROT2 ES2_2 had intensity=0 → should be NaN
    prot2_rows = df[df["site_id"].str.startswith("PROT2")]
    es2_rows = prot2_rows[prot2_rows["cell_line"] == "ES2"]
    rep2_rows = es2_rows[es2_rows["replicate"] == 2]
    assert rep2_rows["intensity"].isna().any()


def test_parse_phosphosites_long_format():
    df = parse_phosphosites(io.StringIO(_MINIMAL_TSV))
    # 2 valid sites × 3 replicates = 6 rows
    assert len(df) == 6
