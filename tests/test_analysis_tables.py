"""Offline regression tests for table handling in analysis steps 02 and 03."""

import runpy
from pathlib import Path

import pandas as pd
import pytest

ANALYSIS = Path(__file__).resolve().parents[1] / "scripts" / "analysis" / "python"


@pytest.fixture(scope="module")
def prediction_metadata():
    return runpy.run_path(str(ANALYSIS / "02_add_prediction_metadata.py"))


def test_concat_preserves_file_order_and_leading_zeros(prediction_metadata, tmp_path):
    first = tmp_path / "b.csv"
    second = tmp_path / "a.csv"
    first.write_text("id,label\n002,first\n")
    second.write_text("id,label\n001,second\n")

    result = prediction_metadata["concat_csv_files"]([first, second], "example")
    expected = pd.DataFrame({"id": ["002", "001"], "label": ["first", "second"]})
    pd.testing.assert_frame_equal(result, expected)


def test_empty_file_list_identifies_missing_input(prediction_metadata):
    with pytest.raises(FileNotFoundError, match="example files"):
        prediction_metadata["concat_csv_files"]([], "example files")


def test_duplicate_rows_collapse_and_missing_keys_are_excluded(prediction_metadata):
    rows = pd.DataFrame({"id": ["A", "A", None], "label": ["one", "one", "two"]})
    result = prediction_metadata["unique_prediction_metadata"](rows, "id", "label", "example")
    assert result.to_dict("records") == [{"id": "A", "label": "one"}]


def test_conflicting_values_identify_the_key(prediction_metadata):
    rows = pd.DataFrame({"id": ["A1", "A1"], "label": ["one", "two"]})
    with pytest.raises(ValueError, match="Conflicting.*A1"):
        prediction_metadata["unique_prediction_metadata"](rows, "id", "label", "example")


def test_scalar_and_column_cleaning_agree_on_missing_text():
    annotation = runpy.run_path(str(ANALYSIS / "03_annotate_matched_proteins.py"))
    values = pd.Series([None, pd.NA, "  ", " NA ", "NaN", "None", "NULL", " 001 ", "Nadia"])
    cleaned = values.map(annotation["clean_text"])
    assert cleaned.tolist() == [""] * 7 + ["001", "Nadia"]
    assert annotation["missing_text"](values).tolist() == cleaned.eq("").tolist()


def test_netsurfp_uses_header_and_preserves_commas(prediction_metadata, tmp_path, capsys):
    path = tmp_path / "batch.csv"
    path.write_text("id, rsa, unused, n\nfirst, description,0.2,X,01\n\nshort,row\n")
    result = prediction_metadata["concat_csv_files"](
        [path], "example", reader=prediction_metadata["read_netsurfp_file"]
    )
    assert result.to_dict("records") == [{"id": "first, description", "n": "01", "rsa": "0.2"}]
    assert "batch.csv, line 4" in capsys.readouterr().out


@pytest.mark.parametrize("header", ["", "id,n", "id,n,rsa,n", "n,id,rsa"])
def test_netsurfp_rejects_ambiguous_headers(prediction_metadata, tmp_path, header):
    path = tmp_path / "batch.csv"
    path.write_text(header)
    with pytest.raises(ValueError, match="batch.csv"):
        prediction_metadata["read_netsurfp_file"](path)


def test_normalize_ids_preserves_missing_values(prediction_metadata):
    result = prediction_metadata["normalize_ids"](pd.Series([" 00a ", None, pd.NA]))
    pd.testing.assert_series_equal(result, pd.Series(["00A", pd.NA, pd.NA], dtype="string"))


def test_manifest_checks_normalized_keys(prediction_metadata):
    manifest = pd.DataFrame(
        {
            "Protein_ID": [" abc ", "ABC"],
            "Gram_status": [" Positive ", "negative"],
            "Prediction_ID": [" abc_gp ", "abc_gn"],
        }
    )
    prepare = prediction_metadata["prepare_manifest"]
    prepare(manifest)
    assert manifest["Prediction_ID_clean"].tolist() == ["ABC_GP", "ABC_GN"]
    assert manifest["Gram_status"].tolist() == ["positive", "negative"]
    manifest.loc[1, "Gram_status"] = " POSITIVE "
    with pytest.raises(ValueError, match="duplicate Protein_ID"):
        prepare(manifest)


def test_input_metadata_keeps_first_assay_and_repeated_rows(prediction_metadata):
    matches = pd.DataFrame({"Pathogen_Protein_ID_clean": ["A", "A"], "Assay_ID": ["1", "2"]})
    proteins = pd.DataFrame({"Protein_ID_clean": ["A"], "Sequence": ["ABC"]})
    assays = pd.DataFrame({"Assay_ID": ["1", "1"], "MHC_restriction": ["first", "second"]})
    enrich = prediction_metadata["add_input_metadata"]
    result = enrich(matches, proteins, assays)
    assert result["Pathogen_Protein_Length"].tolist() == [3, 3]
    assert result.loc[0, "MHC_restriction"] == "first"
    assert pd.isna(result.loc[1, "MHC_restriction"])
    with pytest.raises(ValueError, match="missing from protein_sequences.csv: A"):
        enrich(matches, proteins.head(0), assays)


def test_missing_prediction_reports(prediction_metadata, tmp_path, monkeypatch):
    check = prediction_metadata["check_prediction_coverage"]
    monkeypatch.setitem(check.__globals__, "REPORTS_DIR", tmp_path)
    matches = pd.DataFrame(
        {
            "IEDB_Protein_ID_clean": ["B", "A", "B"],
            "Pathogen_Protein_ID_clean": ["X", "Y", "X"],
            "Prediction_ID_clean": ["X_GP", None, "X_GP"],
            "Gram_status": ["positive", None, "positive"],
        }
    )
    empty = pd.DataFrame(columns=["Protein_ID_clean", "Prediction_ID_clean"])
    check(matches, empty, empty, empty, empty)
    assert (tmp_path / "missing_netsurfp_iedb_ids.csv").read_text() == "IEDB_Protein_ID\nA\nB\n"
    assert (tmp_path / "missing_deeploc_pathogen_ids.csv").read_text() == (
        "Prediction_ID,Protein_ID,Gram_status\nX_GP,X,positive\n"
    )


def test_localization_preserves_repeated_matches_and_missing_gram(prediction_metadata):
    matches = pd.DataFrame(
        {
            "Pathogen_Protein_ID_clean": ["A", "A", "B"],
            "IEDB_Protein_ID_clean": ["X", "X", "Y"],
            "Gram_status": ["positive", "positive", None],
        }
    )
    manifest = pd.DataFrame(
        {"Protein_ID_clean": ["A"], "Gram_status": ["positive"], "Prediction_ID_clean": ["A_GP"]}
    )
    attach = prediction_metadata["add_pathogen_prediction_ids"]
    with pytest.raises(ValueError, match="missing from the DeepLoc manifest"):
        attach(matches, manifest.head(0))
    iedb = pd.DataFrame({"Protein_ID_clean": ["X"], "Localizations": ["first"]})
    pathogen = pd.DataFrame({"Prediction_ID_clean": ["A_GP"], "Localization": ["second"]})
    result = prediction_metadata["add_deeploc_metadata"](attach(matches, manifest), iedb, pathogen)
    assert result.columns.tolist() == [
        "Pathogen_Protein_ID_clean",
        "IEDB_Protein_ID_clean",
        "pathogen_prot_location",
        "IEDB_prot_location",
    ]
    assert result["pathogen_prot_location"].fillna("").tolist() == ["second", "second", ""]
    assert result["IEDB_prot_location"].fillna("").tolist() == ["first", "first", ""]


def test_numeric_conversion_in_place(prediction_metadata):
    matches = pd.DataFrame({"Pathogen_Start": ["2", "invalid"], "Match_ID": ["01", "02"]})
    first = pd.DataFrame({"n": ["1"], "rsa": ["invalid"]})
    second = pd.DataFrame({"n": ["2"], "rsa": ["0.25"]})
    prediction_metadata["prepare_numeric_columns"](matches, first, second)
    assert matches["Match_ID"].tolist() == ["01", "02"]
    assert matches.loc[0, "Pathogen_Start"] == 2
    assert pd.isna(matches.loc[1, "Pathogen_Start"])
    assert pd.isna(first.loc[0, "rsa"])
    assert second.loc[0, "rsa"] == 0.25


def test_rsa_means_use_the_correct_inclusive_regions(prediction_metadata):
    matches = pd.DataFrame(
        {
            "Pathogen_Protein_ID_clean": ["A"],
            "IEDB_Protein_ID_clean": ["B"],
            "Pathogen_Start": [1],
            "Pathogen_End": [2],
            "IEDB_Match_Start": [2],
            "IEDB_Match_End": [3],
            "Epitope_Start": [1],
            "Epitope_End": [3],
        }
    )
    pathogen = pd.DataFrame({"Protein_ID_clean": "A", "n": [1, 2, 3], "rsa": [0.1, 0.3, 0.9]})
    iedb = pd.DataFrame({"Protein_ID_clean": "B", "n": [1, 2, 3], "rsa": [0.2, 0.4, 0.9]})
    row = prediction_metadata["add_rsa_metadata"](matches, iedb, pathogen).iloc[0]
    assert row["rsa_pathogen_peptide_mean"] == pytest.approx(0.2)
    assert row["rsa_iedb_matched_region_mean"] == pytest.approx(0.65)
    assert row["rsa_epitope_mean"] == pytest.approx(0.5)


def test_rsa_counts_available_observations_including_duplicates(prediction_metadata):
    readings = pd.DataFrame(
        {"Protein_ID_clean": "A", "n": [1, 2, 3, 3], "rsa": [0.1, None, 0.7, 0.7]}
    )
    lookup = prediction_metadata["build_rsa_lookup"](readings)
    mean = prediction_metadata["mean_rsa_for_region"]
    assert mean(lookup, "A", 3, 1) == pytest.approx(0.5)
    assert mean(lookup, "A", 1, 1) == pytest.approx(0.1)
    assert mean(lookup, "A", 2, 2) is None
    assert mean(lookup, "unknown", 1, 3) is None
    assert mean(lookup, "A", None, 3) is None
