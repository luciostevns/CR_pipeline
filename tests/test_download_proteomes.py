"""Offline checks for step 03. All outputs go to pytest's temporary directory."""

import runpy
from pathlib import Path
from unittest.mock import Mock

import pandas as pd
import pytest
import requests

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/pipeline/03_download_proteomes.py"


def page(text="", total=0, more=False, status=200):
    response = requests.Response()
    response.status_code = status
    response._content = text.encode()
    if total is not None:
        response.headers["X-Total-Results"] = str(total)
    if more:
        response.headers["Link"] = '<https://example.org/page2>; rel="next"'
    return response


@pytest.fixture
def download(tmp_path, monkeypatch):
    main = runpy.run_path(str(SCRIPT))["main"]
    for key in ("PROTEOMES_DIR", "REPORTS_DIR", "UNIPROT_RAW_DIR"):
        monkeypatch.setitem(main.__globals__, key, tmp_path)
    monkeypatch.setitem(main.__globals__, "time", Mock())
    get = Mock()
    monkeypatch.setattr(requests.Session, "get", get)
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nTEST\n")
    return main, get


@pytest.mark.parametrize(
    "responses",
    [
        [page(">a\nAC", 2, True), requests.Timeout()],
        [page(">a\nAC", 2, True), page(status=503)],
        [page(status=500)],
        [page(total=None)],
        [page(total=1)],
        [page(">a\nAC", 2)],
        [page(">a\nAC", 2, True), page(">b\nAC", 3)],
        [page("<html>error</html>", 1)],
        [page(">a", 1)],
        [page(), page()],
        [page(), page(">a\nAC", 2, True), requests.ConnectionError()],
    ],
)
def test_failure_preserves_previous_outputs(download, tmp_path, responses):
    main, get = download
    get.side_effect = responses
    fasta = tmp_path / "all_proteomes.fasta"
    report = tmp_path / "proteome_download_report.csv"
    for path in (fasta, report):
        path.write_text("original")
    with pytest.raises(SystemExit, match="downloads failed"):
        main()
    assert get.call_count == len(responses)
    assert fasta.read_text() == report.read_text() == "original"
    row = pd.read_csv(report.with_suffix(".failed.csv")).iloc[0]
    assert row.final_status == "failed"
    assert pd.notna(row.error)


def test_pagination_and_confirmed_empty_fallback(download, tmp_path):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\n A \nB\nA\n")
    get.side_effect = [
        page(">a > description\nAC", 2, True),
        page(">b\nDE", 2),
        page(),
        page(">c\nFG", 1),
    ]
    main()
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert report.proteome_id.tolist() == ["A", "B"]
    assert {"uniprotkb_error", "uniprotkb_records"}.isdisjoint(report.columns)
    assert report.n_records.tolist() == [2, 1]
    assert report.source_database.tolist() == ["UniProtKB", "UniParc"]
    assert (tmp_path / "all_proteomes.fasta").read_text() == (
        ">a > description PROTEOME=A SOURCE_DB=UniProtKB\nAC\n"
        ">b PROTEOME=A SOURCE_DB=UniProtKB\nDE\n"
        ">c PROTEOME=B SOURCE_DB=UniParc\nFG\n"
    )
