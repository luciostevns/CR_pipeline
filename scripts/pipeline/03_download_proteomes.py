"""Download and validate proteome FASTA records before replacing the combined dataset."""

import csv
import hashlib
import json
import sqlite3
import time
from contextlib import closing
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import pandas as pd
import requests
from tqdm import tqdm

from crossreactivity.paths import PROTEOMES_DIR, REPORTS_DIR, UNIPROT_RAW_DIR
from crossreactivity.uniprot import make_uniprot_session

UNIPROTKB_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPARC_SEARCH_URL = "https://rest.uniprot.org/uniparc/search"


def load_proteome_ids() -> list[str]:
    """Return unique, nonblank IDs in input order."""
    proteome_ids_path = PROTEOMES_DIR / "proteome_ids.csv"

    proteome_ids = pd.read_csv(proteome_ids_path, dtype=str)["Proteome_ID"].dropna().str.strip()

    proteome_ids = proteome_ids[proteome_ids != ""]

    return proteome_ids.drop_duplicates().tolist()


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


def validate_response(response: requests.Response, previous_total: int | None) -> int:
    """Check the HTTP status and return the result total shared by all pages."""
    if response.status_code != 200:
        raise ValueError(f"HTTP {response.status_code}")

    total = response.headers.get("X-Total-Results", "")
    if not total.isdecimal():
        raise ValueError("Missing or invalid X-Total-Results")
    expected = int(total)
    if previous_total is not None and expected != previous_total:
        raise ValueError("X-Total-Results changed during pagination")
    return expected


class ReleaseError(ValueError):
    """The release is unknown or changed during a download."""


def get_page(session, url, params, row):
    """Retry interrupted bodies that escape the session's HTTP retry policy."""
    row["status_code"] = None
    for attempt in range(3):
        row["requests"] += 1
        started = perf_counter()
        try:
            response = session.get(url, params=params, timeout=300)
        except (
            requests.Timeout,
            requests.ConnectionError,
            requests.exceptions.ChunkedEncodingError,
        ) as exc:
            if attempt == 2 or isinstance(
                exc, (requests.exceptions.SSLError, requests.exceptions.ProxyError)
            ):
                raise
        else:
            row["status_code"] = response.status_code
            row["decoded_bytes"] += len(response.content)
            retries = getattr(response.raw, "retries", None)
            row["observed_retries"] += len(getattr(retries, "history", ()))
            return response
        finally:
            row["http_seconds"] += perf_counter() - started
        row["observed_retries"] += 1
        time.sleep(2**attempt)


def fetch_proteome_fasta(session, row, release):
    """Check all pages against one release, including empty UniProtKB lookups."""
    for source, url in (("UniProtKB", UNIPROTKB_SEARCH_URL), ("UniParc", UNIPARC_SEARCH_URL)):
        row.update(source_database=source, expected_records=None)
        params = {"query": f"proteome:{row['proteome_id']}", "format": "fasta", "size": 500}
        pages = []
        seen_links = set()
        while url:
            response = get_page(session, url, params, row)
            expected = validate_response(response, row["expected_records"])
            row["expected_records"] = expected
            version = response.headers.get("X-UniProt-Release", "").strip()
            date = response.headers.get("X-UniProt-Release-Date", "").strip()
            if not version or not date:
                raise ReleaseError("Missing UniProt release or release date")
            pinned = release or (row["release"], row["release_date"])
            if pinned[0] and pinned != (version, date):
                raise ReleaseError(f"Expected {pinned}, received {(version, date)}")
            row.update(release=version, release_date=date)

            text = response.text.rstrip()
            count = validate_and_count_fasta_records(text)
            if not count and expected:
                raise ValueError("Unexpected empty FASTA page")
            if count:
                pages.append(text)
                row["n_pages"] += 1
                row["n_records"] += count
            url = response.links.get("next", {}).get("url")
            if url and (url in seen_links or row["n_records"] >= expected):
                raise ValueError("Repeated or unexpected next page")
            seen_links.add(url)
            params = None

        if row["n_records"] != expected:
            raise ValueError(f"Expected {expected} records, got {row['n_records']}")
        if pages:
            return pages
    raise ValueError("No records in either database")


def write_fasta_pages(
    fasta_pages: list[str],
    proteome_id: str,
    source_database: str,
    output_handle,
) -> None:
    """Append the proteome ID and source database to each FASTA header."""
    for page in fasta_pages:
        for line in page.splitlines():
            if line.startswith(">"):
                output_handle.write(f"{line} PROTEOME={proteome_id} SOURCE_DB={source_database}\n")
            else:
                output_handle.write(f"{line}\n")


def download_one(session, proteome_id, release):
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
        n_pages=0,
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
        pages = fetch_proteome_fasta(session, row, release)
        with StringIO() as output:
            write_fasta_pages(pages, proteome_id, row["source_database"], output)
            fasta = output.getvalue().encode()
        row["final_status"] = "success"
    except (requests.RequestException, ValueError) as exc:
        row["error_type"] = type(exc).__name__
        row["error"] = str(exc) or type(exc).__name__
    row["elapsed_seconds"] = round(perf_counter() - started, 6)
    row["http_seconds"] = round(row["http_seconds"], 6)
    return row, fasta


def download_proteomes(ids, staged, progress, cache):
    """Commit a complete proteome at a time. Rebuild the output in input order."""
    cache.execute(
        "CREATE TABLE IF NOT EXISTS completed (id TEXT PRIMARY KEY, metadata TEXT, fasta BLOB, digest TEXT)"
    )
    saved = dict(cache.execute("SELECT id, metadata FROM completed"))
    release = None
    if saved:
        previous = json.loads(next(iter(saved.values())))
        release = (previous["release"], previous["release_date"])

    rows = []
    with (
        make_uniprot_session(user_agent="crossreactivity-proteome-download/1.0") as session,
        staged.open("wb") as out,
        progress.open("w", newline="", encoding="utf-8") as log,
    ):
        for pid in tqdm(ids, desc="Downloading proteomes", unit="proteome"):
            if pid in saved:
                row = json.loads(saved[pid])
                fasta, digest = cache.execute(
                    "SELECT fasta,digest FROM completed WHERE id=?", (pid,)
                ).fetchone()
                if (
                    hashlib.sha256(saved[pid].encode() + fasta).hexdigest() != digest
                    or row["proteome_id"] != pid
                ):
                    raise SystemExit(
                        f"Damaged checkpoint for {pid}. Move the checkpoint aside before restarting."
                    )
                if (row["release"], row["release_date"]) != release:
                    raise SystemExit(
                        "Mixed releases in checkpoint. Move it aside before restarting."
                    )
                row["reused"] = True
            else:
                row, fasta = download_one(session, pid, release)
                if fasta:
                    release = (row["release"], row["release_date"])
                    metadata = json.dumps(row)
                    with cache:
                        cache.execute(
                            "INSERT INTO completed VALUES (?, ?, ?, ?)",
                            (
                                pid,
                                metadata,
                                fasta,
                                hashlib.sha256(metadata.encode() + fasta).hexdigest(),
                            ),
                        )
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
                time.sleep(0.2)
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
