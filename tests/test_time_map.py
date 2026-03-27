"""Tests for phospho_velocity.config.TimeMap."""

import csv
import json
import os
import tempfile

import pandas as pd
import pytest

from phospho_velocity.config import TimeMap


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write_csv(path: str, rows: list) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["cell_line", "replicate", "time_min"])
        writer.writeheader()
        writer.writerows(rows)


def _make_df(pairs: list) -> pd.DataFrame:
    """Create a minimal long-format DataFrame with the given (cl, rep) pairs."""
    rows = []
    for cl, rep in pairs:
        rows.append({"cell_line": cl, "replicate": rep, "value": 1.0})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# from_dict
# ---------------------------------------------------------------------------


def test_from_dict_tuple_keys() -> None:
    d = {("ES2", 1): 0.0, ("ES2", 2): 15.0, ("ES2", 3): 60.0}
    tm = TimeMap.from_dict(d)
    assert tm.mapping[("ES2", 1)] == 0.0
    assert tm.mapping[("ES2", 3)] == 60.0


def test_from_dict_string_keys() -> None:
    d = {"ES2_1": 0.0, "ES2_2": 15.0, "KOC7C_3": 60.0}
    tm = TimeMap.from_dict(d)
    assert tm.mapping[("ES2", 1)] == 0.0
    assert tm.mapping[("KOC7C", 3)] == 60.0


def test_from_dict_invalid_key_raises() -> None:
    with pytest.raises(ValueError, match="Unsupported key format"):
        TimeMap.from_dict({123: 0.0})


# ---------------------------------------------------------------------------
# from_csv round-trip
# ---------------------------------------------------------------------------


def test_from_csv_round_trip() -> None:
    rows = [
        {"cell_line": "ES2", "replicate": 1, "time_min": 0.0},
        {"cell_line": "ES2", "replicate": 2, "time_min": 15.0},
        {"cell_line": "ES2", "replicate": 3, "time_min": 60.0},
        {"cell_line": "KOC7C", "replicate": 1, "time_min": 0.0},
    ]
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".csv", delete=False, newline=""
    ) as fh:
        path = fh.name
    try:
        _write_csv(path, rows)
        tm = TimeMap.from_csv(path)
        assert tm.mapping[("ES2", 1)] == 0.0
        assert tm.mapping[("ES2", 2)] == 15.0
        assert tm.mapping[("ES2", 3)] == 60.0
        assert tm.mapping[("KOC7C", 1)] == 0.0
    finally:
        os.unlink(path)


def test_from_csv_missing_columns_raises() -> None:
    """CSV missing required columns must raise ValueError."""
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".csv", delete=False, newline=""
    ) as fh:
        fh.write("cell_line,replicate\nES2,1\n")
        path = fh.name
    try:
        with pytest.raises(ValueError, match="must contain columns"):
            TimeMap.from_csv(path)
    finally:
        os.unlink(path)


# ---------------------------------------------------------------------------
# from_json
# ---------------------------------------------------------------------------


def test_from_json_list_form() -> None:
    data = [
        {"cell_line": "ES2", "replicate": 1, "time_min": 0.0},
        {"cell_line": "ES2", "replicate": 2, "time_min": 15.0},
    ]
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as fh:
        json.dump(data, fh)
        path = fh.name
    try:
        tm = TimeMap.from_json(path)
        assert tm.mapping[("ES2", 1)] == 0.0
        assert tm.mapping[("ES2", 2)] == 15.0
    finally:
        os.unlink(path)


def test_from_json_dict_form() -> None:
    data = {"ES2_1": 0.0, "ES2_2": 15.0}
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as fh:
        json.dump(data, fh)
        path = fh.name
    try:
        tm = TimeMap.from_json(path)
        assert tm.mapping[("ES2", 1)] == 0.0
    finally:
        os.unlink(path)


# ---------------------------------------------------------------------------
# validate
# ---------------------------------------------------------------------------


def test_validate_all_covered() -> None:
    tm = TimeMap(mapping={("ES2", 1): 0.0, ("ES2", 2): 15.0, ("ES2", 3): 60.0})
    df = _make_df([("ES2", 1), ("ES2", 2), ("ES2", 3)])
    uncovered = tm.validate(df)
    assert uncovered == []


def test_validate_missing_pair() -> None:
    tm = TimeMap(mapping={("ES2", 1): 0.0, ("ES2", 2): 15.0})
    # replicate 3 is NOT in the time map
    df = _make_df([("ES2", 1), ("ES2", 2), ("ES2", 3)])
    uncovered = tm.validate(df)
    assert ("ES2", 3) in uncovered
    assert len(uncovered) == 1


def test_validate_multiple_missing_pairs() -> None:
    tm = TimeMap(mapping={("ES2", 1): 0.0})
    df = _make_df([("ES2", 1), ("ES2", 2), ("KOC7C", 1)])
    uncovered = tm.validate(df)
    assert len(uncovered) == 2
    assert ("ES2", 2) in uncovered
    assert ("KOC7C", 1) in uncovered


def test_validate_empty_dataframe() -> None:
    tm = TimeMap(mapping={("ES2", 1): 0.0})
    df = _make_df([])
    uncovered = tm.validate(df)
    assert uncovered == []


# ---------------------------------------------------------------------------
# assign_time integration with TimeMap
# ---------------------------------------------------------------------------


def test_assign_time_with_time_map_object() -> None:
    """assign_time should accept a TimeMap object and populate time_min."""
    from phospho_velocity.preprocessing.normalize import assign_time

    tm = TimeMap(mapping={("ES2", 1): 0.0, ("ES2", 2): 15.0, ("ES2", 3): 60.0})
    df = _make_df([("ES2", 1), ("ES2", 2), ("ES2", 3)])
    out = assign_time(df, tm)
    assert "time_min" in out.columns
    assert set(out["time_min"].unique()) == {0.0, 15.0, 60.0}


def test_assign_time_raises_on_uncovered_pairs() -> None:
    """assign_time with a TimeMap that doesn't cover all pairs should raise ValueError."""
    from phospho_velocity.preprocessing.normalize import assign_time

    tm = TimeMap(mapping={("ES2", 1): 0.0, ("ES2", 2): 15.0})
    df = _make_df([("ES2", 1), ("ES2", 2), ("ES2", 3)])
    with pytest.raises(ValueError, match="TimeMap does not cover"):
        assign_time(df, tm)


def test_assign_time_allow_missing() -> None:
    """allow_missing=True should keep uncovered rows with time_min=NaN."""
    from phospho_velocity.preprocessing.normalize import assign_time

    tm = TimeMap(mapping={("ES2", 1): 0.0, ("ES2", 2): 15.0})
    df = _make_df([("ES2", 1), ("ES2", 2), ("ES2", 3)])
    out = assign_time(df, tm, allow_missing=True)
    assert out["time_min"].isna().sum() == 1
