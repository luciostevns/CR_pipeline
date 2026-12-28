import runpy
from pathlib import Path

import pandas as pd
import pytest
import requests


@pytest.fixture
def exporter(tmp_path, monkeypatch):
    script = (
        Path(__file__).resolve().parents[1]
        / "scripts/analysis/python/01_export_prediction_fastas.py"
    )
    namespace = runpy.run_path(str(script))
    settings = namespace["export_fasta_batches"].__globals__
    monkeypatch.setitem(settings, "PREDICTIONS_DIR", tmp_path)
    monkeypatch.setitem(settings, "REPORTS_DIR", tmp_path)
    monkeypatch.setitem(settings, "IEDB_REQUEST_DELAY_SECONDS", 0)
    return settings


def test_batch_format(exporter, tmp_path):
    rows = pd.DataFrame(
        {
            "ID": ["A", "B"],
            "Annotation": ["example title", None],
            "Sequence": ["A" * 61, "XYZ"],
        }
    )
    exporter["export_fasta_batches"](rows, "test", "ID", batch_size=1)
    assert (tmp_path / "test_part_001.fasta").read_text() == (
        ">A annotation=example title\n" + "A" * 60 + "\nA\n"
    )
    assert (tmp_path / "test_part_002.fasta").read_text() == ">B annotation=NA\nXYZ\n"


def test_single_record_and_unresolved_inputs(exporter, tmp_path, monkeypatch):
    responses = {
        "A": ">A full title\nABC\nDEF\n",
        "B": ">B\n",
        "C": ">C\nABC\n>D\nXYZ\n",
    }

    def fetch(session, protein_id):
        if protein_id not in responses:
            raise requests.HTTPError("Missing")
        return responses[protein_id]

    monkeypatch.setitem(exporter, "fetch_uniprot_fasta", fetch)
    rows = pd.DataFrame({"IEDB_Protein_ID": ["A", "A", "B", "C", "MISSING"]})
    with pytest.warns(UserWarning) as errors:
        exporter["export_iedb_source_fastas"](rows)
    assert [str(w.message).split(":")[0] for w in errors] == ["B", "C", "MISSING"]
    output = tmp_path / "matched_iedb_source_proteins.fasta"
    assert output.read_text() == ">A full title\nABCDEF\n"
    report = pd.read_csv(tmp_path / "unresolved_iedb_protein_ids.csv")
    assert report["IEDB_Protein_ID"].tolist() == ["B", "C", "MISSING"]


@pytest.mark.parametrize("size", [0, 1])
def test_warns_about_older_batches_without_removing_them(exporter, tmp_path, size):
    old = tmp_path / "test_part_002.fasta"
    old.write_text("previous batch")
    rows = pd.DataFrame({"ID": ["A"], "Sequence": ["ABC"]}).head(size)
    with pytest.warns(UserWarning, match=old.name):
        exporter["export_fasta_batches"](rows, "test", "ID")
    assert old.read_text() == "previous batch"


def test_missing_iedb_column_stops_before_export(exporter, tmp_path, monkeypatch):
    matches = pd.DataFrame({"Pathogen_Protein_ID": ["A"], "Pathogen_Organism": ["Example"]})
    monkeypatch.setitem(exporter, "load_input_data", lambda: (matches, pd.DataFrame()))
    with pytest.raises(ValueError, match="IEDB_Protein_ID"):
        exporter["main"]()
    assert not list(tmp_path.iterdir())


def test_retry_refreshes_report_and_fasta(exporter, tmp_path, monkeypatch):
    responses = iter([requests.Timeout("timeout"), ">A\nABC\n", ">A\nDEF\n"])

    def fetch(session, protein_id):
        result = next(responses)
        if isinstance(result, Exception):
            raise result
        return result

    monkeypatch.setitem(exporter, "fetch_uniprot_fasta", fetch)
    rows = pd.DataFrame({"IEDB_Protein_ID": ["A", "A"]})
    report = tmp_path / "unresolved_iedb_protein_ids.csv"
    with pytest.warns(UserWarning, match="Timeout"):
        exporter["export_iedb_source_fastas"](rows)
    assert report.read_text() == "IEDB_Protein_ID\nA\n"
    for sequence in ("ABC", "DEF"):
        exporter["export_iedb_source_fastas"](rows)
        assert report.read_text() == "IEDB_Protein_ID\n"
        assert (tmp_path / "matched_iedb_source_proteins.fasta").read_text() == f">A\n{sequence}\n"


def test_cross_gram_exports(exporter, tmp_path, monkeypatch):
    for name in ("MATCHING_DIR", "PROTEOMES_DIR"):
        monkeypatch.setitem(exporter, name, tmp_path)
    monkeypatch.setitem(
        exporter, "get_gram_status", lambda names: names.map({"X": "positive", "Y": "negative"})
    )
    monkeypatch.setitem(exporter, "fetch_uniprot_fasta", lambda session, protein_id: ">I\nABC\n")
    (tmp_path / "iedb_match_regions_long.csv").write_text(
        "Pathogen_Protein_ID,Pathogen_Organism,IEDB_Protein_ID,Extra\n a,X,I,1\nA,X,I,2\nA,Y,I,3\n"
    )
    (tmp_path / "protein_sequences.csv").write_text("Protein_ID,Sequence,Annotation\nA,ABC,test\n")
    exporter["main"]()
    for prefix, identifier in [
        ("netsurfp", "A"),
        ("deeploc_gram_positive", "A_GP"),
        ("deeploc_gram_negative", "A_GN"),
    ]:
        path = tmp_path / f"matched_pathogen_proteins_{prefix}_part_001.fasta"
        assert path.read_text() == f">{identifier} annotation=test\nABC\n"
    manifest = pd.read_csv(tmp_path / "pathogen_deeploc_prediction_manifest.csv")
    assert manifest.values.tolist() == [["A_GP", "A", "positive"], ["A_GN", "A", "negative"]]


@pytest.mark.parametrize(
    "ids,sequence,message",
    [
        (["A", " a "], "ABC", "Duplicate"),
        (["B"], "ABC", "missing from"),
        (["A"], "  ", "missing sequences"),
        (["A"], None, "missing sequences"),
    ],
)
def test_invalid_sequences(exporter, ids, sequence, message):
    matches = pd.DataFrame(
        {"Pathogen_Protein_ID": ["A"], "Pathogen_Organism": ["X"], "IEDB_Protein_ID": ["I"]}
    )
    sequences = pd.DataFrame({"Protein_ID": ids, "Sequence": sequence, "Annotation": "test"})
    with pytest.raises(ValueError, match=message):
        inputs = exporter["validate_export_inputs"](matches, sequences)
        exporter["prepare_netsurfp_inputs"](*inputs)
