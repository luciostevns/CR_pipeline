"""Regression checks for the Figure 4 script."""

import runpy
from pathlib import Path

import pandas as pd
import pytest
from Bio import Align

from crossreactivity import paths

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/analysis/python/global_alignment.py"


def test_import_does_not_run_analysis(tmp_path, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("Import started the analysis")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(paths, "TABLES_DIR", tmp_path)
    monkeypatch.setattr(paths, "MAIN_FIGURES_DIR", tmp_path)
    monkeypatch.setattr(pd, "read_csv", unexpected)
    monkeypatch.setattr(Align, "PairwiseAligner", unexpected)
    assert callable(runpy.run_path(str(SCRIPT))["main"])
    assert not list(tmp_path.iterdir())


def test_summary_distinguishes_matches_from_pairs():
    script = runpy.run_path(str(SCRIPT))
    rows = pd.DataFrame(
        {
            "IEDB_Protein_ID": ["A", "A", "B"],
            "Pathogen_Protein_ID": ["X", "Y", "X"],
            "Epitope_Source": ["first", "first", "second"],
            "N_matches": [3, 3, 1],
            "Percent_Identity": [10, 20, 30],
            "Alignment_Length": [40, 60, 50],
        }
    )
    summary = script["summarize_alignments"](rows).set_index("IEDB_Protein_ID")
    assert summary.loc["A", "N_matches"] == 3
    assert summary.loc["A", "N_protein_pairs"] == 2
    assert summary.loc["A", "Mean_Identity"] == 15
    assert summary.loc["A", "SD_Identity"] == pytest.approx(50**0.5)
    assert pd.isna(summary.loc["B", "SD_Alignment_Length"])
