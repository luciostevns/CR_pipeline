"""Offline regression tests for table handling in steps 07 and 08."""

import runpy
from pathlib import Path

import pandas as pd
import pytest

PIPELINE = Path(__file__).resolve().parents[1] / "scripts" / "pipeline"


@pytest.fixture(scope="module")
def step07():
    return runpy.run_path(str(PIPELINE / "07_add_prediction_metadata.py"))


def test_concat_preserves_file_order_and_leading_zeros(step07, tmp_path):
    first = tmp_path / "b.csv"
    second = tmp_path / "a.csv"
    first.write_text("id,label\n002,first\n")
    second.write_text("id,label\n001,second\n")

    result = step07["concat_csv_files"]([first, second], "example")
    expected = pd.DataFrame({"id": ["002", "001"], "label": ["first", "second"]})
    pd.testing.assert_frame_equal(result, expected)


def test_empty_file_list_identifies_missing_input(step07):
    with pytest.raises(FileNotFoundError, match="example files"):
        step07["concat_csv_files"]([], "example files")


def test_duplicate_rows_collapse_and_missing_keys_are_excluded(step07):
    rows = pd.DataFrame({"id": ["A", "A", None], "label": ["one", "one", "two"]})
    result = step07["unique_prediction_metadata"](rows, "id", "label", "example")
    assert result.to_dict("records") == [{"id": "A", "label": "one"}]


def test_conflicting_values_identify_the_key(step07):
    rows = pd.DataFrame({"id": ["A1", "A1"], "label": ["one", "two"]})
    with pytest.raises(ValueError, match="Conflicting.*A1"):
        step07["unique_prediction_metadata"](rows, "id", "label", "example")


def test_scalar_and_column_cleaning_agree_on_missing_text():
    step08 = runpy.run_path(str(PIPELINE / "08_annotate_matched_proteins.py"))
    values = pd.Series([None, pd.NA, "  ", " NA ", "NaN", "None", "NULL", " 001 ", "Nadia"])
    cleaned = values.map(step08["clean_text"])
    assert cleaned.tolist() == [""] * 7 + ["001", "Nadia"]
    assert step08["missing_text"](values).tolist() == cleaned.eq("").tolist()
