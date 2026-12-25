import runpy
from pathlib import Path

import pandas as pd


def test_shared_localization_counts(tmp_path, monkeypatch):
    script = Path(__file__).resolve().parents[1] / "scripts/analysis/python/protein_localization.py"
    analysis = runpy.run_path(str(script))
    load = analysis["load_counts"]
    for directory in ("BACKGROUND_DIR", "PROCESSED_DIR"):
        monkeypatch.setitem(load.__globals__, directory, tmp_path)
    locations = analysis["LOCATIONS"]
    pd.DataFrame(
        {
            "Pathogen_Protein_ID": ["A", "A", "B", "B", "C", "D"],
            "Pathogen_Protein_Length": [20, 20, 30, 30, 19, 6000],
            "pathogen_prot_location": [locations[i] for i in [0, 0, 1, 2, 0, 1]],
        }
    ).to_csv(tmp_path / "iedb_match_regions_long_metadata_annotated.csv", index=False)
    background = pd.DataFrame({"Protein_ID": [" c ", None, "E"], "Length": [30, 30, 30]})
    for i, label in enumerate(locations):
        background[label] = [None, None, int(i == 2)]
    background.to_csv(tmp_path / "background_predictions.csv", index=False)

    counts = load()
    assert counts.index.tolist() == ["Background", "Matched"]
    assert counts.loc["Matched"].tolist() == [1, 1, 0, 0, 0, 0]
    assert counts.loc["Background"].tolist() == [0, 0, 1, 0, 0, 0]
