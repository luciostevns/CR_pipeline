import runpy
from pathlib import Path

import pandas as pd
import pytest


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
    monkeypatch.setitem(exporter, "fetch_uniprot_fasta", responses.get)
    rows = pd.DataFrame({"IEDB_Protein_ID": ["A", "A", "B", "C", "MISSING"]})
    exporter["export_iedb_source_fastas"](rows)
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
    responses = iter([None, ">A\nABC\n", ">A\nDEF\n"])
    monkeypatch.setitem(exporter, "fetch_uniprot_fasta", lambda _: next(responses))
    rows = pd.DataFrame({"IEDB_Protein_ID": ["A", "A"]})
    report = tmp_path / "unresolved_iedb_protein_ids.csv"
    exporter["export_iedb_source_fastas"](rows)
    assert report.read_text() == "IEDB_Protein_ID\nA\n"
    for sequence in ("ABC", "DEF"):
        exporter["export_iedb_source_fastas"](rows)
        assert report.read_text() == "IEDB_Protein_ID\n"
        assert (tmp_path / "matched_iedb_source_proteins.fasta").read_text() == f">A\n{sequence}\n"
