"""End-to-end integration tests: MaxQuant dummy file → velocity CSV → formatter.

Tests cover:
- Task B: Parsing the dummy Phospho_STY_Sites_dummy.txt file with complex
  genomic annotations (containing commas and semicolons).
- Task C: CSV roundtrip integrity — site_ids containing commas are properly
  quoted/unquoted by pandas.
- Task D: The formatter that splits site_id into structured annotation columns.
"""

import os
import tempfile

import numpy as np
import pandas as pd
import pytest

# Locate the dummy data files relative to this test file
_DATA_DIR = os.path.join(os.path.dirname(__file__), "data")
_DUMMY_MQ = os.path.join(_DATA_DIR, "Phospho_STY_Sites_dummy.txt")
_DUMMY_NETWORK = os.path.join(_DATA_DIR, "network_dummy.tsv")


# ---------------------------------------------------------------------------
# Task B: MaxQuant dummy-file parsing
# ---------------------------------------------------------------------------

class TestMaxQuantDummyParsing:
    """Parse the dummy MaxQuant file and assert structural invariants."""

    @pytest.fixture(scope="class")
    def long_df(self):
        from phospho_velocity.io.maxquant import parse_phosphosites

        return parse_phosphosites(_DUMMY_MQ)

    def test_file_loads(self, long_df):
        assert len(long_df) > 0, "Expected at least one row after parsing"

    def test_expected_columns(self, long_df):
        for col in ("site_id", "cell_line", "replicate", "intensity"):
            assert col in long_df.columns, f"Missing column: {col}"

    def test_contaminants_removed(self, long_df):
        """Rows flagged as contaminants (CONT1) must be absent."""
        proteins = long_df["site_id"].str.split("_").str[0]
        assert "CONT1" not in proteins.tolist()

    def test_reverse_hits_removed(self, long_df):
        """Rows flagged as reverse hits (REV1) must be absent."""
        proteins = long_df["site_id"].str.split("_").str[0]
        assert "REV1" not in proteins.tolist()

    def test_no_nan_site_id(self, long_df):
        assert long_df["site_id"].notna().all(), "site_id must not be NaN"

    def test_no_nan_cell_line(self, long_df):
        assert long_df["cell_line"].notna().all(), "cell_line must not be NaN"

    def test_cell_lines_are_valid(self, long_df):
        """cell_line values must be clean identifiers (no annotation leakage)."""
        for cl in long_df["cell_line"].unique():
            # A clean cell_line identifier should not contain colons or annotation
            # text like 'SIFTprediction' or 'PolyPhenScore'
            assert ":" not in cl, f"Annotation text leaked into cell_line: {cl!r}"
            assert "SIFTprediction" not in cl
            assert "PolyPhenScore" not in cl
            assert "map." not in cl

    def test_site_id_positions_are_clean(self, long_df):
        """Phosphosite suffix must be single amino-acid + integer, not repeated."""
        import re

        pattern = re.compile(r"_[A-Z]\d+$")
        for sid in long_df["site_id"].unique():
            assert pattern.search(sid), (
                f"site_id {sid!r} does not end with clean phosphosite code"
            )

    def test_unique_site_ids_per_phosphosite(self, long_df):
        """Each unique (protein, phosphosite) combination maps to exactly one site_id."""
        # A simple proxy: the number of unique site_ids must equal the number of
        # unique sites in the source file (5 valid data rows in dummy)
        n_unique = long_df["site_id"].nunique()
        assert n_unique == 5, f"Expected 5 unique sites, got {n_unique}"

    def test_at_least_two_timepoints_per_group(self, long_df):
        """After time assignment, every (site_id, cell_line) group must have ≥2 rows."""
        from phospho_velocity.preprocessing.normalize import assign_time, DEFAULT_TIME_MAP

        df = assign_time(long_df, DEFAULT_TIME_MAP)
        counts = df.groupby(["site_id", "cell_line"])["time_min"].count()
        assert (counts >= 2).all(), (
            f"Some groups have fewer than 2 time points:\n{counts[counts < 2]}"
        )

    def test_complex_site_id_contains_no_repeated_position(self, long_df):
        """The dummy file has 'Positions within proteins' = '74;74;385;269'.
        After parsing, the site_id must use only '74', not '74;74;385;269'.
        """
        # Find the ENSP00000263026 S-site
        ensp_s = long_df[
            long_df["site_id"].str.startswith("ENSP00000263026:")
            & long_df["site_id"].str.endswith("_S74")
        ]
        assert len(ensp_s) > 0, (
            "Could not find the expected ENSP00000263026_S74 site"
        )
        for sid in ensp_s["site_id"].unique():
            assert ";" not in sid, f"Semicolons still in site_id: {sid!r}"


# ---------------------------------------------------------------------------
# Task C: CSV roundtrip integrity
# ---------------------------------------------------------------------------

class TestVelocityCSVIntegrity:
    """Write a velocity DataFrame containing commas in site_id, then read back."""

    @pytest.fixture(scope="class")
    def velocity_df(self):
        """Build a small velocity-like DataFrame with complex site_ids."""
        from phospho_velocity.velocity.compute import VelocityEstimator
        from phospho_velocity.preprocessing.normalize import assign_time, DEFAULT_TIME_MAP
        from phospho_velocity.io.maxquant import parse_phosphosites

        long_df = parse_phosphosites(_DUMMY_MQ)
        df = assign_time(long_df, DEFAULT_TIME_MAP)

        # Drop NaN intensities for velocity; log-transform manually for a quick test
        df = df.dropna(subset=["intensity"])
        df["log2_intensity_norm"] = np.log2(df["intensity"] + 1.0)

        est = VelocityEstimator(grid_times=np.linspace(0.0, 60.0, 5))
        vel_df = est.estimate_all_sites(
            df,
            value_col="log2_intensity_norm",
            n_jobs=1,
        )
        return vel_df

    def test_velocity_df_has_expected_columns(self, velocity_df):
        for col in (
            "site_id",
            "cell_line",
            "time_min",
            "velocity",
            "velocity_std",
            "trajectory_mean",
            "trajectory_std",
        ):
            assert col in velocity_df.columns, f"Missing column: {col}"

    def test_csv_roundtrip_preserves_site_id(self, velocity_df):
        """Write to CSV and read back; site_id values must survive unchanged."""
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".csv", delete=False
        ) as fh:
            tmp_path = fh.name

        try:
            velocity_df.to_csv(tmp_path, index=False)
            reloaded = pd.read_csv(tmp_path)
            original_ids = set(velocity_df["site_id"].unique())
            reloaded_ids = set(reloaded["site_id"].unique())
            assert original_ids == reloaded_ids, (
                f"site_id mismatch after CSV roundtrip.\n"
                f"Lost: {original_ids - reloaded_ids}\n"
                f"Gained: {reloaded_ids - original_ids}"
            )
        finally:
            os.unlink(tmp_path)

    def test_csv_roundtrip_no_corrupt_cell_line(self, velocity_df):
        """After CSV roundtrip, cell_line must not contain annotation text."""
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".csv", delete=False
        ) as fh:
            tmp_path = fh.name

        try:
            velocity_df.to_csv(tmp_path, index=False)
            reloaded = pd.read_csv(tmp_path)
            for cl in reloaded["cell_line"].unique():
                assert "SIFTprediction" not in str(cl)
                assert "PolyPhenScore" not in str(cl)
                assert "map." not in str(cl)
        finally:
            os.unlink(tmp_path)

    def test_csv_roundtrip_consistent_column_count(self, velocity_df):
        """Every row in the CSV must have the same number of fields as the header."""
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".csv", delete=False
        ) as fh:
            tmp_path = fh.name

        try:
            velocity_df.to_csv(tmp_path, index=False)
            reloaded = pd.read_csv(tmp_path)
            # If column count were inconsistent, pandas would add unnamed columns
            unnamed = [c for c in reloaded.columns if c.startswith("Unnamed:")]
            assert unnamed == [], f"Unexpected phantom columns: {unnamed}"
            assert len(reloaded.columns) == len(velocity_df.columns)
        finally:
            os.unlink(tmp_path)

    def test_velocity_values_not_all_nan(self, velocity_df):
        """At least some (site_id, cell_line) groups must have non-NaN velocity."""
        group_any_valid = (
            velocity_df.groupby(["site_id", "cell_line"])["velocity"]
            .apply(lambda x: x.notna().any())
        )
        assert group_any_valid.any(), "All velocity values are NaN"


# ---------------------------------------------------------------------------
# Task D: formatter splits site_id into annotation columns
# ---------------------------------------------------------------------------

class TestSiteIdFormatter:
    """Test the formatter helper that expands site_id into annotation columns."""

    def test_simple_site_id(self):
        from phospho_velocity.io.formatter import split_site_id

        result = split_site_id("ENSP00000001146_S460")
        assert result["protein_id"] == "ENSP00000001146"
        assert result["phosphosite"] == "S460"
        assert result["genomic_mapping"] == ""
        assert result["aa_substitution"] == ""

    def test_complex_site_id_protein_id(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
            ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
        )
        result = split_site_id(sid)
        assert result["protein_id"] == "ENSP00000263026"

    def test_complex_site_id_genomic_mapping(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
            ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
        )
        result = split_site_id(sid)
        # genomic_mapping includes the literal comma
        assert result["genomic_mapping"] == "map.16/22269867/G,T"

    def test_complex_site_id_aa_substitution(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
            ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
        )
        result = split_site_id(sid)
        assert result["aa_substitution"] == "p.Q361R"

    def test_complex_site_id_sift_polyphen(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
            ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
        )
        result = split_site_id(sid)
        assert result["sift_prediction"] == "SIFTprediction.tolerated"
        assert result["polyphen_score"] == "PolyPhenScore.0"

    def test_complex_site_id_phosphosite(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
            ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
        )
        result = split_site_id(sid)
        assert result["phosphosite"] == "S74"

    def test_deleterious_variant(self):
        from phospho_velocity.io.formatter import split_site_id

        sid = (
            "ENSP00000123456:map.11/108110337/C,T:p.P278S:n.C833T"
            ":c.Cct/Tct:SIFTprediction.deleterious:PolyPhenScore.0.9_Y55"
        )
        result = split_site_id(sid)
        assert result["protein_id"] == "ENSP00000123456"
        assert result["genomic_mapping"] == "map.11/108110337/C,T"
        assert result["aa_substitution"] == "p.P278S"
        assert result["sift_prediction"] == "SIFTprediction.deleterious"
        assert result["polyphen_score"] == "PolyPhenScore.0.9"
        assert result["phosphosite"] == "Y55"

    def test_format_velocity_csv_adds_columns(self):
        from phospho_velocity.io.formatter import format_velocity_csv

        vel_df = pd.DataFrame(
            {
                "site_id": [
                    "ENSP00000001146_S460",
                    (
                        "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
                        ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
                    ),
                ],
                "cell_line": ["ES2", "ES2"],
                "time_min": [0.0, 0.0],
                "velocity": [0.1, 0.2],
                "velocity_std": [0.01, 0.02],
                "trajectory_mean": [1.0, 1.1],
                "trajectory_std": [0.1, 0.1],
            }
        )
        formatted = format_velocity_csv(vel_df)
        assert "protein_id" in formatted.columns
        assert "genomic_mapping" in formatted.columns
        assert "phosphosite" in formatted.columns
        # Values are correct
        assert formatted.loc[0, "protein_id"] == "ENSP00000001146"
        assert formatted.loc[1, "protein_id"] == "ENSP00000263026"
        assert formatted.loc[1, "genomic_mapping"] == "map.16/22269867/G,T"

    def test_format_velocity_csv_roundtrip(self):
        """Write formatted CSV and read back; annotation columns must survive."""
        from phospho_velocity.io.formatter import format_velocity_csv

        vel_df = pd.DataFrame(
            {
                "site_id": [
                    (
                        "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
                        ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
                    ),
                ],
                "cell_line": ["KOC7C"],
                "time_min": [15.0],
                "velocity": [0.5],
                "velocity_std": [0.05],
                "trajectory_mean": [2.0],
                "trajectory_std": [0.2],
            }
        )
        formatted = format_velocity_csv(vel_df)

        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".csv", delete=False
        ) as fh:
            tmp_path = fh.name

        try:
            formatted.to_csv(tmp_path, index=False)
            reloaded = pd.read_csv(tmp_path)
            assert reloaded.loc[0, "protein_id"] == "ENSP00000263026"
            assert reloaded.loc[0, "genomic_mapping"] == "map.16/22269867/G,T"
            assert reloaded.loc[0, "phosphosite"] == "S74"
            assert reloaded.loc[0, "cell_line"] == "KOC7C"
        finally:
            os.unlink(tmp_path)
