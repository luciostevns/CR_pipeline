"""Download and validate proteome FASTA records before replacing the combined dataset."""

import csv
import hashlib
import json
import sqlite3
import time
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import Any

import pandas as pd
import requests
from tqdm import tqdm

from crossreactivity.paths import PROTEOMES_DIR, REPORTS_DIR, UNIPROT_RAW_DIR
from crossreactivity.uniprot import (
    UNIPROT_BASE_URL,
    get_uniprot_response,
    get_uniprot_stream,
    make_uniprot_session,
    result_count,
)
from crossreactivity.utils import clean_id

REQUEST_TIMEOUT = 300
REQUEST_DELAY_SECONDS = 0.2

Release = tuple[str, str]
DownloadRow = dict[str, Any]


def load_proteome_ids() -> list[str]:
    """Return unique, normalized IDs in input order."""
    ids = pd.read_csv(PROTEOMES_DIR / "proteome_ids.csv", dtype=str)["Proteome_ID"]
    return clean_id(ids).dropna().drop_duplicates().tolist()


def validate_and_count_fasta_records(text: str) -> int:
    """Check FASTA headers and sequence lines, returning zero for an empty response."""
    records = 0
    has_sequence = False
    for line in text.splitlines():
        if line.startswith(">"):
            if not line[1:].strip() or (records and not has_sequence):
                raise ValueError("Invalid FASTA header or missing sequence")
            records += 1
            has_sequence = False
        elif line.strip():
            if not records or not line.isascii() or not line.isalpha():
                raise ValueError("Invalid FASTA sequence")
            has_sequence = True
    if records and not has_sequence:
        raise ValueError("Missing FASTA sequence")
    return records


def format_proteome_fasta(text: str, proteome_id: str, source: str, expected: int) -> bytes:
    """Sort and tag validated records within a single proteome."""
    # Only a '>' at the start of a line begins a record. Descriptions can contain '>'.
    records = ("\n" + text).split("\n>")[1:]
    if len(records) != expected:
        raise ValueError("Invalid FASTA record boundaries")
    tags = f" PROTEOME={proteome_id} SOURCE_DB={source}"
    # Preserve proteome input order and make the order within each proteome stable.
    output = []
    for record in sorted(records):
        header, sequence = record.split("\n", 1)
        output.append(f">{header}{tags}\n{sequence}\n")
    return "".join(output).encode()


def fetch_proteome_fasta(
    session: requests.Session, row: DownloadRow, release: Release | None
) -> bytes:
    """Probe the count before streaming, since /stream can omit X-Total-Results."""
    query = {"query": f"proteome:{row['proteome_id']}", "format": "fasta"}
    for source in ("UniProtKB", "UniParc"):
        row.update(source_database=source, expected_records=None)
        base = f"{UNIPROT_BASE_URL}/{source.lower()}"
        probe = get_uniprot_response(
            session,
            f"{base}/search",
            {**query, "size": 1},
            timeout=REQUEST_TIMEOUT,
            row=row,
            release=release,
        )
        release = (row["release"], row["release_date"])
        expected = row["expected_records"] = result_count(probe)
        if validate_and_count_fasta_records(probe.text) != min(1, expected):
            raise ValueError("Unexpected record count in search probe")
        if not expected:
            continue

        response = get_uniprot_stream(
            session, f"{base}/stream", query, probe, timeout=REQUEST_TIMEOUT, row=row
        )
        text = response.text.replace("\r\n", "\n").rstrip()
        count = row["n_records"] = validate_and_count_fasta_records(text)
        if count != expected:
            raise ValueError(f"Expected {expected} records, got {count}")
        return format_proteome_fasta(text, row["proteome_id"], source, expected)
    raise ValueError("No records in either database")


def download_one(
    session: requests.Session, proteome_id: str, release: Release | None
) -> tuple[DownloadRow, bytes]:
    """Return one complete tagged FASTA and its diagnostics, or a failure row."""
    row = dict(
        proteome_id=proteome_id,
        source_database="",
        final_status="failed",
        reused=False,
        release="",
        release_date="",
        status_code=None,
        expected_records=None,
        n_records=0,
        requests=0,
        observed_retries=0,
        decoded_bytes=0,
        http_seconds=0.0,
        elapsed_seconds=0.0,
        error_type="",
        error="",
    )
    started = perf_counter()
    fasta = b""
    try:
        fasta = fetch_proteome_fasta(session, row, release)
        row["final_status"] = "success"
    except (requests.RequestException, ValueError) as exc:
        row["error_type"] = type(exc).__name__
        row["error"] = str(exc) or type(exc).__name__
    row["elapsed_seconds"] = round(perf_counter() - started, 6)
    row["http_seconds"] = round(row["http_seconds"], 6)
    return row, fasta


def load_checkpoint(
    cache: sqlite3.Connection, pid: str, metadata: str, release: Release
) -> tuple[DownloadRow, bytes]:
    """Verify the original checkpoint bytes before adapting older report fields."""
    fasta, digest = cache.execute(
        "SELECT fasta, digest FROM completed WHERE id=?", (pid,)
    ).fetchone()
    if hashlib.sha256(metadata.encode() + fasta).hexdigest() != digest:
        raise SystemExit(
            f"Damaged checkpoint for {pid}. Move the checkpoint aside before restarting."
        )
    row = json.loads(metadata)
    if row["proteome_id"] != pid:
        raise SystemExit(
            f"Checkpoint ID mismatch for {pid}. Move the checkpoint aside before restarting."
        )
    if (row["release"], row["release_date"]) != release:
        raise SystemExit("Mixed releases in checkpoint. Move it aside before restarting.")
    row.pop("n_pages", None)
    row["reused"] = True
    return row, fasta


def save_checkpoint(cache: sqlite3.Connection, row: DownloadRow, fasta: bytes) -> None:
    """Commit one complete proteome so an interrupted run can resume."""
    metadata = json.dumps(row)
    digest = hashlib.sha256(metadata.encode() + fasta).hexdigest()
    with cache:
        cache.execute(
            "INSERT INTO completed VALUES (?, ?, ?, ?)",
            (row["proteome_id"], metadata, fasta, digest),
        )


def download_proteomes(
    ids: list[str], staged: Path, progress: Path, cache: sqlite3.Connection
) -> pd.DataFrame:
    """Commit a complete proteome at a time. Rebuild the output in input order."""
    cache.execute(
        "CREATE TABLE IF NOT EXISTS completed (id TEXT PRIMARY KEY, metadata TEXT, fasta BLOB, digest TEXT)"
    )
    saved = dict(cache.execute("SELECT id, metadata FROM completed"))
    # Pin the release before fetching any missing IDs, even if they come first.
    first_saved = next((pid for pid in ids if pid in saved), None)
    release = None
    if first_saved is not None:
        previous = json.loads(saved[first_saved])
        release = (previous["release"], previous["release_date"])

    rows = []
    with (
        make_uniprot_session(user_agent="crossreactivity-proteome-download/1.0") as session,
        staged.open("wb") as out,
        progress.open("w", newline="", encoding="utf-8") as log,
    ):
        for pid in tqdm(ids, desc="Downloading proteomes", unit="proteome"):
            if pid in saved:
                assert release is not None
                row, fasta = load_checkpoint(cache, pid, saved[pid], release)
            else:
                row, fasta = download_one(session, pid, release)
                if fasta:
                    release = (row["release"], row["release_date"])
                    save_checkpoint(cache, row, fasta)

            if not rows:
                writer = csv.DictWriter(log, fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            log.flush()
            rows.append(row)
            if row["error_type"] == "ReleaseError":
                raise SystemExit(
                    f"ReleaseError for {pid}: {row['error']}. FASTA unchanged. See {progress}"
                )
            out.write(fasta)
            if not row["reused"]:
                time.sleep(REQUEST_DELAY_SECONDS)
    return pd.DataFrame(rows)


def main() -> None:
    """Publish only a complete download. Keep checkpoints on failure or cancellation."""
    ids = load_proteome_ids()
    if not ids:
        raise SystemExit("No proteome IDs to download")

    output = UNIPROT_RAW_DIR / "all_proteomes.fasta"
    checkpoint = UNIPROT_RAW_DIR / "proteome_download.partial.sqlite"
    report = REPORTS_DIR / "proteome_download_report.csv"
    progress = report.with_suffix(".partial.csv")
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    UNIPROT_RAW_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Live report: {progress}")
    print(f"Resume checkpoint: {checkpoint}")

    with TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / output.name
        with closing(sqlite3.connect(checkpoint)) as cache:
            rows = download_proteomes(ids, staged, progress, cache)
        failures = (rows["final_status"] == "failed").sum()
        if failures:
            failed = report.with_suffix(".failed.csv")
            progress.replace(failed)
            raise SystemExit(
                f"{failures} downloads failed. FASTA unchanged. Rerun to resume. See {failed}"
            )
        staged.replace(output)
        progress.replace(report)
        checkpoint.unlink()

    print(f"Saved FASTA: {output}")
    print(f"Saved report: {report}")
    print(f"Total protein records: {rows['n_records'].sum()}")
    print(rows["source_database"].value_counts())


if __name__ == "__main__":
    main()
