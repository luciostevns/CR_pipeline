from pathlib import Path

from crossreactivity import paths


def test_project_layout():
    root = Path(__file__).resolve().parents[1]
    assert paths.PROJECT_ROOT == root
    assert paths.PROCESSED_DIR == root / "data/processed"
    assert paths.EXTERNAL_DIR == root / "data/external"
    assert paths.PREDICTIONS_DIR == root / "data/intermediate/predictions"
    assert paths.MAIN_FIGURES_DIR == root / "results/figures/main"
    assert paths.SUPPLEMENTARY_FIGURES_DIR == root / "results/figures/supplementary"
