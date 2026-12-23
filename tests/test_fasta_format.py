import runpy
from pathlib import Path

import pandas as pd
import pytest


@pytest.fixture
def exporter(tmp_path, monkeypatch):
    script = Path(__file__).resolve().parents[1] / "scripts/pipeline/06_export_prediction_fastas.py"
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
