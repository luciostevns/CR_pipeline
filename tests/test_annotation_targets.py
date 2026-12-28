"""Offline checks for occurrence table preparation."""

import json
import runpy
from pathlib import Path
from unittest.mock import Mock

import pandas as pd
import pytest
import requests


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


def test_proteome_components_take_priority_over_matching_names(annotation):
    target = {
        "Proteome_ID": "UP002",
        "Pathogen_Scientific_name": "Example strain",
        "Pathogen_Organism": "Example",
    }
    exact = {
        "active": True,
        "id": "X",
        "proteomes": [
            {"id": "UP001", "component": "Chromosome"},
            {"id": " up002 ", "component": "Plasmid"},
            {"id": "UP002", "component": "Chromosome"},
        ],
    }
    by_name = {"active": True, "id": "Y", "organism": {"scientificName": "Example strain"}}
    resolve = annotation["resolve_for_occurrence"]
    prepare = annotation["prepare_candidates"]
    result = resolve(target, prepare([by_name, exact]))
    assert result["Resolution_Method"] == "exact_proteome"
    assert result["UniProtKB_ID"] == "X"
    assert result["Candidate_Count"] == 1
    result = resolve(target, prepare([dict(exact, active=False), by_name]))
    assert result["Resolution_Method"] == "exact_scientific_name"
    assert result["UniProtKB_ID"] == "Y"


@pytest.mark.parametrize(
    "candidate, expected",
    [
        ({"proteomes": None}, set()),
        ({"proteomes": [None, {}, {"component": "A"}, {"id": "NA"}, {"id": ["B"]}]}, set()),
        ({"proteome": {"id": "a", "proteomeId": "b"}}, {"A", "B"}),
        ({"proteomeIds": ["a", "b"], "proteomeID": "B"}, {"A", "B"}),
    ],
)
def test_proteome_id_formats(annotation, candidate, expected):
    assert annotation["candidate_proteome_ids"](candidate) == expected


def test_ambiguous_result_keeps_consensus(annotation):
    target = {"Proteome_ID": "A", "Pathogen_Scientific_name": "", "Pathogen_Organism": "Example"}
    common = {"active": True, "proteomes": [{"id": "A"}], "proteinName": "Label"}
    refs = [dict(common, id=value) for value in ("X", "x", "Y")]
    result = annotation["resolve_for_occurrence"](target, annotation["prepare_candidates"](refs))
    assert result["Candidate_Count"] == 2
    assert result["Resolution_Status"] == "ambiguous_multiple"
    assert result["UniProtKB_ID"] is None
    assert result["Retrieved_Annotation"] == "Label"


def test_retrieval_retries_only_errors(annotation, tmp_path, monkeypatch):
    retrieve = annotation["retrieve_mappings"]
    settings = retrieve.__globals__
    monkeypatch.setitem(settings, "LOOKUP_PATH", tmp_path / "lookup.csv")
    monkeypatch.setitem(settings, "REQUEST_DELAY_SECONDS", 0)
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


def reference_response(refs, total=None, release="2026_01"):
    response = requests.Response()
    response.status_code = 200
    response.headers.update({"X-UniProt-Release": release, "X-UniProt-Release-Date": "01-Jan-2026"})
    if total is not None:
        response.headers["X-Total-Results"] = str(total)
    response._content = json.dumps({"results": refs}).encode()
    return response


@pytest.mark.parametrize("count", [0, 1, 500, 501])
def test_reference_stream_only_for_multiple_pages(annotation, count):
    session = Mock()
    refs = [{"id": str(i)} for i in range(count)]
    session.get.side_effect = [reference_response(refs[:500], count), reference_response(refs)]
    assert annotation["fetch_uniprotkb_cross_references"](session, "TEST") == refs
    assert session.get.call_count == (2 if count > 500 else 1)
    if count > 500:
        probe, stream = session.get.call_args_list
        assert stream.args[0] == probe.args[0] + "/stream"
        assert stream.kwargs["params"] == {"dbTypes": probe.kwargs["params"]["dbTypes"]}


@pytest.mark.parametrize(
    "responses",
    [
        [reference_response([], 1)],
        [reference_response([], None)],
        [reference_response(None, 0)],
        [reference_response([], 501), reference_response([{"id": "X"}])],
        [reference_response([], 501), reference_response([{"id": "X"}] * 501, release="2026_02")],
    ],
)
def test_bad_lookup_is_retryable(annotation, responses):
    session = Mock()
    session.get.side_effect = responses
    with pytest.raises(ValueError):
        annotation["fetch_uniprotkb_cross_references"](session, "TEST")


def test_group_reuses_candidates_and_checkpoint(annotation, tmp_path, monkeypatch):
    retrieve = annotation["retrieve_mappings"]
    settings = retrieve.__globals__
    prepare = Mock(wraps=settings["prepare_candidates"])
    save = Mock(wraps=settings["save_checkpoint"])
    fetch = Mock(
        return_value=[
            {
                "active": True,
                "id": "X",
                "proteomes": ["A"],
                "organism": {"scientificName": "Example strain"},
            }
        ]
    )
    for key, value in {
        "LOOKUP_PATH": tmp_path / "lookup.csv",
        "CHECKPOINT_EVERY": 1,
        "REQUEST_DELAY_SECONDS": 0,
        "prepare_candidates": prepare,
        "save_checkpoint": save,
        "fetch_uniprotkb_cross_references": fetch,
    }.items():
        monkeypatch.setitem(settings, key, value)
    targets = pd.DataFrame(
        [["UPI1", pid, None, "Example", None] for pid in ("A", "B")],
        columns=settings["TARGET_COLS"],
    )
    for _ in range(2):
        result = retrieve(targets)
        assert result["Resolution_Method"].tolist() == ["exact_proteome", "unique_species"]
        assert result["UniProtKB_ID"].tolist() == ["X", "X"]
    fetch.assert_called_once()
    prepare.assert_called_once()
    save.assert_called_once()


def test_failed_checkpoint_preserves_original(annotation, tmp_path, monkeypatch):
    save = annotation["save_checkpoint"]
    path = tmp_path / "lookup.csv"
    path.write_text("original")
    monkeypatch.setitem(save.__globals__, "LOOKUP_PATH", path)

    def fail(self, destination, **kwargs):
        destination.write_text("partial")
        raise OSError("interrupted")

    monkeypatch.setattr(pd.DataFrame, "to_csv", fail)
    with pytest.raises(OSError, match="interrupted"):
        save(pd.DataFrame(columns=annotation["LOOKUP_COLS"]), [])
    assert path.read_text() == "original"
    assert list(tmp_path.iterdir()) == [path]


def test_summary_excludes_historical_keys(annotation, tmp_path, monkeypatch, capsys):
    main = annotation["main"]
    settings = main.__globals__
    for key in ("INPUT_PATH", "OUTPUT_PATH", "LOOKUP_PATH"):
        monkeypatch.setitem(settings, key, tmp_path / (key + ".csv"))
    matches = pd.DataFrame([["UPI1", "A", None, "Example", None]], columns=settings["TARGET_COLS"])
    matches["Pathogen_Annotation"] = "original"
    matches.to_csv(settings["INPUT_PATH"], index=False)
    lookup = pd.DataFrame(
        {
            "Pathogen_Protein_ID": ["UPI1", "UPI1"],
            "Proteome_ID": ["A", "B"],
            "Resolution_Status": ["no_active_mapping", "ambiguous_multiple"],
        }
    )
    lookup.reindex(columns=settings["LOOKUP_COLS"]).to_csv(settings["LOOKUP_PATH"], index=False)
    monkeypatch.setitem(
        settings, "fetch_uniprotkb_cross_references", Mock(side_effect=AssertionError)
    )
    main()
    output = capsys.readouterr().out
    assert "no_active_mapping" in output and "ambiguous_multiple" not in output
    assert len(pd.read_csv(settings["LOOKUP_PATH"])) == 2
