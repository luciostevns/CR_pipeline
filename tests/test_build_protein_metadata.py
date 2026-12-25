"""Offline regression tests for step 04."""

import runpy
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/pipeline/04_build_protein_metadata.py"


@pytest.fixture
def step(tmp_path, monkeypatch):
    namespace = runpy.run_path(str(SCRIPT))["main"].__globals__
    for name in ("PROTEOMES_DIR", "UNIPROT_RAW_DIR"):
        monkeypatch.setitem(namespace, name, tmp_path)
    return namespace


@pytest.mark.parametrize("missing", ["PROTEOME", "SOURCE_DB"])
def test_required_header_fields(step, tmp_path, missing):
    tags = {"PROTEOME": "A", "SOURCE_DB": "UniParc"}
    del tags[missing]
    tag = " ".join(f"{key}={value}" for key, value in tags.items())
    (tmp_path / "all_proteomes.fasta").write_text(f">P1 {tag}\nAC\n")
    with pytest.raises(ValueError, match=f"{missing}.*P1"):
        step["parse_fasta"]()


def test_unknown_proteome(step):
    proteins = pd.DataFrame({"Protein_ID": ["P1"], "Proteome_ID": ["B"]})
    with pytest.raises(ValueError, match="missing from metadata: B"):
        step["build_occurrences"](proteins, pd.DataFrame({"Proteome_ID": ["A"]}))


def test_conflicting_sequences(step):
    proteins = pd.DataFrame(
        {
            "Protein_ID": ["P1", "P1"],
            "Sequence": ["AC", "DE"],
            "Annotation": None,
            "Gene_name": None,
        }
    )
    with pytest.raises(ValueError, match="multiple sequences: P1"):
        step["build_sequences"](proteins)


def test_shared_sequence_and_duplicate_occurrences(step, tmp_path, capsys):
    (tmp_path / "all_proteomes.fasta").write_text(
        ">sp|P2|X First OS=Example PROTEOME=A SOURCE_DB=UniProtKB\nAC\n"
        ">sp|P2|X Second GN=g PROTEOME=A SOURCE_DB=UniProtKB\nAC\n"
        ">P1 PROTEOME=B SOURCE_DB=UniParc\nAC\n"
    )
    (tmp_path / "pathogenic_bacteria_proteome.csv").write_text(
        "Proteome_ID,Scientific_name,Genus_species,Strain\nA,Example,Example,\nB,Other,Other,S\n"
    )
    step["main"]()
    assert (tmp_path / "protein_sequences.csv").read_text() == (
        "Protein_ID,Sequence,Annotation,Gene_name\nP2,AC,First,g\nP1,AC,,\n"
    )
    assert (tmp_path / "protein_occurrences.csv").read_text() == (
        "Protein_ID,Proteome_ID,Scientific_name,Genus_species,Strain\n"
        "P2,A,Example,Example,\nP1,B,Other,Other,S\n"
    )
    output = capsys.readouterr().out
    assert "Total raw FASTA rows: 3" in output
    assert "Unique protein IDs: 2" in output
