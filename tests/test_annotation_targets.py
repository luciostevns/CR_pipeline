"""Offline checks for occurrence table preparation."""

import runpy
from pathlib import Path

import pandas as pd
import pytest


@pytest.fixture(scope="module")
def annotation():
    script = (
        Path(__file__).resolve().parents[1]
        / "scripts/analysis/python/03_annotate_matched_proteins.py"
    )
    return runpy.run_path(str(script))


def test_target_keys_order_and_optional_strain(annotation):
    rows = pd.DataFrame(
        [
            [" upi1 ", " b ", None, "Example", None],
            ["UPI1", "B", None, "Example", None],
            ["UPI1", "A", "Example", None, None],
            ["other", None, None, None, None],
        ],
        columns=annotation["TARGET_COLS"],
    )
    original = rows.copy()
    result = annotation["extract_targets"](rows)
    assert result[annotation["KEY_COLS"]].values.tolist() == [["UPI1", "A"], ["UPI1", "B"]]
    pd.testing.assert_frame_equal(rows, original)


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [
        ("Proteome_ID", " NULL ", "missing Proteome_ID"),
        ("Pathogen_Organism", " nA ", "lack both"),
    ],
)
def test_missing_target_context(annotation, column, value, message):
    rows = pd.DataFrame([["UPI1", "A", None, "Example", None]], columns=annotation["TARGET_COLS"])
    rows[column] = value
    with pytest.raises(ValueError, match=message):
        annotation["extract_targets"](rows)


def test_conflicting_context_and_missing_column(annotation):
    rows = pd.DataFrame(
        [
            ["UPI1", "A", None, "Example", "one"],
            ["upi1", "a", None, "Example", "two"],
        ],
        columns=annotation["TARGET_COLS"],
    )
    with pytest.raises(ValueError, match="Conflicting occurrence metadata"):
        annotation["extract_targets"](rows)
    with pytest.raises(KeyError, match="Proteome_ID"):
        annotation["extract_targets"](rows.drop(columns="Proteome_ID"))


def test_checkpoint_keeps_last_result_per_normalized_key(annotation, tmp_path, monkeypatch):
    save = annotation["save_checkpoint"]
    path = tmp_path / "lookup.csv"
    monkeypatch.setitem(save.__globals__, "LOOKUP_PATH", path)
    existing = pd.DataFrame(
        {
            "Pathogen_Protein_ID": ["upi1", "upi1"],
            "Proteome_ID": ["B", " a "],
            "Resolution_Status": ["no_active_mapping", "api_error"],
        }
    )
    update = {
        "Pathogen_Protein_ID": "UPI1",
        "Proteome_ID": "A",
        "Resolution_Status": "resolved_unique",
    }
    saved = save(existing, [update])
    assert saved.columns.tolist() == annotation["LOOKUP_COLS"]
    assert saved["Proteome_ID"].tolist() == ["A", "B"]
    assert saved["Resolution_Status"].tolist() == ["resolved_unique", "no_active_mapping"]
    assert annotation["load_existing_lookup"]()["Resolution_Status"].equals(
        saved["Resolution_Status"]
    )
    assert existing.loc[1, "Resolution_Status"] == "api_error"


def test_annotation_preserves_existing_values_and_rejects_conflicts(annotation):
    matches = pd.DataFrame(
        {
            "Pathogen_Protein_ID": ["upi1", "UPI1", "UPI1"],
            "Proteome_ID": ["A", "B", "A"],
            "Pathogen_Annotation": ["original", None, ""],
            "UniParc_ID": ["upi1"] * 3,
        }
    )
    lookup = pd.DataFrame(
        {
            "Pathogen_Protein_ID": ["UPI1", "UPI1"],
            "Proteome_ID": [" a ", "B"],
            "UniProtKB_ID": ["X", None],
            "Retrieved_Annotation": ["first", "second"],
        }
    )
    merge = annotation["add_mappings_to_matches"]
    result = merge(matches, lookup)
    assert result.columns.tolist() == [
        "Pathogen_Protein_ID",
        "UniProtKB_ID",
        "Proteome_ID",
        "Pathogen_Annotation",
    ]
    assert result["Pathogen_Protein_ID"].equals(matches["Pathogen_Protein_ID"])
    assert result["Pathogen_Annotation"].tolist() == ["original", "second", "first"]
    assert result["UniProtKB_ID"].fillna("").tolist() == ["X", "", "X"]
    with pytest.raises(ValueError, match="IDs disagree"):
        merge(matches.assign(UniProtKB_ID="Y"), lookup)
    with pytest.raises(pd.errors.MergeError):
        merge(matches, pd.concat([lookup, lookup]))


def test_ambiguous_result_keeps_consensus(annotation):
    target = {"Proteome_ID": "A", "Pathogen_Scientific_name": "", "Pathogen_Organism": "Example"}
    common = {"active": True, "proteomeId": "A", "proteinName": "Label"}
    refs = [dict(common, id=value) for value in ("X", "x", "Y")]
    result = annotation["resolve_for_occurrence"](target, refs)
    assert result["Candidate_Count"] == 2
    assert result["Resolution_Status"] == "ambiguous_multiple"
    assert result["UniProtKB_ID"] is None
    assert result["Retrieved_Annotation"] == "Label"


def test_retrieval_retries_only_errors(annotation, tmp_path, monkeypatch):
    retrieve = annotation["retrieve_mappings"]
    settings = retrieve.__globals__
    monkeypatch.setitem(settings, "LOOKUP_PATH", tmp_path / "lookup.csv")
    monkeypatch.setitem(settings, "REQUEST_DELAY", 0)
    monkeypatch.setitem(settings, "CHECKPOINT_EVERY", 1)
    calls = []

    def fetch(session, protein_id):
        calls.append(protein_id)
        if len(calls) == 1:
            raise settings["requests"].Timeout("test timeout")
        return []

    monkeypatch.setitem(settings, "fetch_uniprotkb_cross_references", fetch)
    targets = pd.DataFrame({"Pathogen_Protein_ID": ["A", "A", "B"], "Proteome_ID": ["1", "2", "3"]})
    assert retrieve(targets)["Resolution_Status"].tolist() == [
        "api_error",
        "api_error",
        "no_active_mapping",
    ]
    assert retrieve(targets)["Resolution_Status"].eq("no_active_mapping").all()
    retrieve(targets)
    assert calls == ["A", "B", "A"]
