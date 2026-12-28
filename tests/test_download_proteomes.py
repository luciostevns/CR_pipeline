"""Offline checks for step 03. All outputs go to pytest's temporary directory."""

import hashlib
import json
import runpy
import sqlite3
from contextlib import closing
from pathlib import Path
from unittest.mock import Mock

import pandas as pd
import pytest
import requests

from crossreactivity import uniprot

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/pipeline/03_download_proteomes.py"


def page(text="", total=0, more=False, status=200):
    response = requests.Response()
    response.headers["X-UniProt-Release"] = "2026_01"
    response.headers["X-UniProt-Release-Date"] = "01-Jan-2026"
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
    monkeypatch.setattr(uniprot, "time", Mock())
    get = Mock()
    monkeypatch.setattr(requests.Session, "get", get)
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nTEST\n")
    return main, get


@pytest.mark.parametrize(
    "responses",
    [
        [page(">a\nAC", 2, True), requests.Timeout(), requests.Timeout(), requests.Timeout()],
        [page(">a\nAC", 2, True), page(status=503)],
        [page(status=500)],
        [page(total=None)],
        [page(total=1)],
        [page(">a\nAC", 2), page(">a\nAC", None)],
        [page(">a\nAC", 1), page(">a\nAC", None, True)],
        [page(">a\nAC", 1), page(">a", None)],
        [page(">a\nAC", 1), page("", None)],
        [page(">a\nAC", 1), page("<html>", None)],
        [page(">a\nAC", 0)],
        [page(">a\nAC", 2, True), page(">b\nAC", 3)],
        [page("<html>error</html>", 1)],
        [page(">a", 1)],
        [page(), page()],
        [page(), page(">a\nAC", 2, True), *[requests.ConnectionError()] * 3],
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


def test_stream_and_confirmed_empty_fallback(download, tmp_path):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\n a \nB\nA\n none \n")
    get.side_effect = [
        page(">a > description\nAC", 2, True),
        page(">b\nDE\n>a > description\nAC", None),
        page(),
        page(">c\nFG", 1),
        page(">c\nFG", None),
    ]
    main()
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert [call.args[0].split("/")[-2:] for call in get.call_args_list] == [
        ["uniprotkb", "search"],
        ["uniprotkb", "stream"],
        ["uniprotkb", "search"],
        ["uniparc", "search"],
        ["uniparc", "stream"],
    ]
    assert get.call_args_list[0].kwargs["params"]["size"] == 1
    assert "size" not in get.call_args_list[1].kwargs["params"]
    assert report.proteome_id.tolist() == ["A", "B"]
    assert {"uniprotkb_error", "uniprotkb_records"}.isdisjoint(report.columns)
    assert report.n_records.tolist() == [2, 1]
    assert report.source_database.tolist() == ["UniProtKB", "UniParc"]
    assert (tmp_path / "all_proteomes.fasta").read_text() == (
        ">a > description PROTEOME=A SOURCE_DB=UniProtKB\nAC\n"
        ">b PROTEOME=A SOURCE_DB=UniProtKB\nDE\n"
        ">c PROTEOME=B SOURCE_DB=UniParc\nFG\n"
    )


def test_timing_survives_interrupt_and_includes_fallback(download, tmp_path, monkeypatch):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nA\nB\n")
    result = page(">a\nAC", 1)
    result.raw = Mock(retries=Mock(history=("retry",)))
    get.side_effect = [page(), page(">a\nAC", 1), result, KeyboardInterrupt()]
    clock = Mock(side_effect=range(20))
    monkeypatch.setitem(main.__globals__, "perf_counter", clock)
    monkeypatch.setattr(uniprot, "perf_counter", clock)

    with pytest.raises(KeyboardInterrupt):
        main()

    log = pd.read_csv(tmp_path / "proteome_download_report.partial.csv")
    assert log.proteome_id.tolist() == ["A"]
    row = log.iloc[0]
    assert row.requests == 3
    assert row.observed_retries == 1
    assert row.decoded_bytes == 2 * len(result.content)
    assert row.http_seconds == 3
    assert row.elapsed_seconds == 7
    assert not (tmp_path / "all_proteomes.fasta").exists()
    assert not (tmp_path / "proteome_download_report.csv").exists()

    get.reset_mock()
    get.side_effect = [page(">b\nDE", 1), page(">b\nDE", None)]
    main()
    assert get.call_count == 2
    assert (tmp_path / "all_proteomes.fasta").read_text() == (
        ">a PROTEOME=A SOURCE_DB=UniParc\nAC\n>b PROTEOME=B SOURCE_DB=UniProtKB\nDE\n"
    )
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert report.reused.tolist() == [True, False]
    assert not (tmp_path / "proteome_download.partial.sqlite").exists()


@pytest.mark.parametrize(
    "error",
    [
        requests.exceptions.ChunkedEncodingError("Response ended prematurely"),
        requests.ConnectionError("Read timed out"),
        requests.Timeout(),
    ],
)
def test_retry_only_interrupted_stream(download, tmp_path, error):
    main, get = download
    get.side_effect = [page(">a\nAC", 2, True), error, page(">a\nAC\n>b\nFG", 2)]
    main()
    assert get.call_args_list[1] == get.call_args_list[2]
    row = pd.read_csv(tmp_path / "proteome_download_report.csv").iloc[0]
    assert "n_pages" not in row.index
    assert (row.requests, row.observed_retries) == (3, 1)
    assert row.release == "2026_01"


def test_resume_failed_validation_in_original_order(download, tmp_path):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nA\nB\n")
    get.side_effect = [page(">a", 1), page(">b\nFG", 1), page(">b\nFG", None)]
    with pytest.raises(SystemExit, match="1 downloads failed"):
        main()
    get.side_effect = [page(">a\nAC", 1), page(">a\nAC", None)]
    main()
    assert get.call_count == 5
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert report.reused.tolist() == [False, True]
    assert report.proteome_id.tolist() == ["A", "B"]


@pytest.mark.parametrize("first", [page(), page(">a\nAC", 2, True)])
def test_release_change_in_lookup_or_stream(download, tmp_path, first):
    main, get = download
    changed = page(">b\nFG", 1 if not first.content else 2)
    changed.headers["X-UniProt-Release"] = "2026_02"
    get.side_effect = [first, changed]
    with pytest.raises(SystemExit, match="ReleaseError"):
        main()
    assert not (tmp_path / "all_proteomes.fasta").exists()


def test_release_change_across_runs(download, tmp_path):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nA\nB\n")
    get.side_effect = [page(">a\nAC", 1), page(">a\nAC", None), KeyboardInterrupt()]
    with pytest.raises(KeyboardInterrupt):
        main()
    changed = page(">b\nDE", 1)
    changed.headers["X-UniProt-Release-Date"] = "01-Feb-2026"
    get.side_effect = [changed]
    with pytest.raises(SystemExit, match="ReleaseError"):
        main()
    assert not (tmp_path / "all_proteomes.fasta").exists()


def test_missing_release(download):
    main, get = download
    result = page(">a\nAC", 1)
    del result.headers["X-UniProt-Release"]
    get.return_value = result
    with pytest.raises(SystemExit, match="Missing UniProt release"):
        main()


def test_corrupt_checkpoint_never_published(download, tmp_path):
    main, get = download
    (tmp_path / "proteome_ids.csv").write_text("Proteome_ID\nA\nB\n")
    get.side_effect = [page(">a\nAC", 1), page(">a\nAC", None), KeyboardInterrupt()]
    with pytest.raises(KeyboardInterrupt):
        main()
    with closing(sqlite3.connect(tmp_path / "proteome_download.partial.sqlite")) as db:
        db.execute("UPDATE completed SET fasta = ?", (b"damaged",))
        db.commit()
    with pytest.raises(SystemExit, match="Damaged checkpoint"):
        main()
    assert not (tmp_path / "all_proteomes.fasta").exists()


def test_unrelated_checkpoint_does_not_pin_release(download, tmp_path):
    main, get = download
    ids = tmp_path / "proteome_ids.csv"
    ids.write_text("Proteome_ID\nA\nB\n")
    get.side_effect = [page(">a\nAC", 1), page(">a\nAC", None), KeyboardInterrupt()]
    with pytest.raises(KeyboardInterrupt):
        main()
    ids.write_text("Proteome_ID\nB\n")
    changed = page(">b\nDE", 1)
    changed.headers["X-UniProt-Release"] = "2026_02"
    get.side_effect = [changed, changed]
    main()
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert report.proteome_id.tolist() == ["B"]
    assert report.release.tolist() == ["2026_02"]


def test_resume_legacy_report_after_new_row(download, tmp_path):
    main, get = download
    ids = tmp_path / "proteome_ids.csv"
    ids.write_text("Proteome_ID\nA\nB\n")
    get.side_effect = [page(">a\nAC", 1), page(">a\nAC", None), KeyboardInterrupt()]
    with pytest.raises(KeyboardInterrupt):
        main()
    with closing(sqlite3.connect(tmp_path / "proteome_download.partial.sqlite")) as db:
        metadata, fasta = db.execute("SELECT metadata, fasta FROM completed").fetchone()
        legacy = json.dumps({**json.loads(metadata), "n_pages": 1})
        digest = hashlib.sha256(legacy.encode() + fasta).hexdigest()
        db.execute("UPDATE completed SET metadata=?, digest=?", (legacy, digest))
        db.commit()
    ids.write_text("Proteome_ID\nB\nA\n")
    get.side_effect = [page(">b\nDE", 1), page(">b\nDE", None)]
    main()
    report = pd.read_csv(tmp_path / "proteome_download_report.csv")
    assert "n_pages" not in report.columns
    assert report.reused.tolist() == [False, True]
