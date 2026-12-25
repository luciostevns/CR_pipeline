"""Download and validate proteome FASTA records before replacing the combined dataset."""

import time
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3.util.retry import Retry

from crossreactivity.paths import PROTEOMES_DIR, REPORTS_DIR, UNIPROT_RAW_DIR

UNIPROTKB_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPARC_SEARCH_URL = "https://rest.uniprot.org/uniparc/search"


def load_proteome_ids() -> list[str]:
    """Return unique, nonblank IDs in input order."""
    proteome_ids_path = PROTEOMES_DIR / "proteome_ids.csv"

    proteome_ids = pd.read_csv(proteome_ids_path, dtype=str)["Proteome_ID"].dropna().str.strip()

    proteome_ids = proteome_ids[proteome_ids != ""]

    return proteome_ids.drop_duplicates().tolist()


def make_session() -> requests.Session:
    """Create a session with retries for transient request failures."""
    session = requests.Session()

    retry = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=2,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
        raise_on_status=False,
    )

    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)

    session.headers.update({"User-Agent": "crossreactivity-proteome-download/1.0"})

    return session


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


def fetch_fasta_paginated(
    session: requests.Session,
    url: str,
    proteome_id: str,
    size: int = 500,
    timeout: int = 300,
) -> tuple[list[str], dict]:
    """Collect all pages, discarding partial results and recording any error."""
    params = {
        "query": f"proteome:{proteome_id}",
        "format": "fasta",
        "size": size,
    }

    metadata = {
        "proteome_id": proteome_id,
        "status_code": None,
        "expected_records": None,
        "n_pages": 0,
        "n_records": 0,
        "error": "",
        "response_preview": "",
    }

    fasta_pages = []
    seen_links = set()

    try:
        while True:
            metadata["status_code"] = None
            metadata["response_preview"] = ""
            response = session.get(url, params=params, timeout=timeout)
            metadata["status_code"] = response.status_code
            text = response.text.rstrip()
            metadata["response_preview"] = text[:300].replace("\n", " ")
            expected = validate_response(response, metadata["expected_records"])
            metadata["expected_records"] = expected

            count = validate_and_count_fasta_records(text)
            if not count and expected:
                raise ValueError("Unexpected empty FASTA page")
            if count:
                fasta_pages.append(text)
                metadata["n_pages"] += 1
                metadata["n_records"] += count

            next_link = response.links.get("next", {}).get("url")
            if not next_link:
                if metadata["n_records"] != expected:
                    raise ValueError(f"Expected {expected} records, got {metadata['n_records']}")
                return fasta_pages, metadata
            if next_link in seen_links or metadata["n_records"] >= expected:
                raise ValueError("Repeated or unexpected next page")
            seen_links.add(next_link)
            url, params = next_link, None

    except requests.Timeout:
        metadata["error"] = "timeout"
    except requests.RequestException as exc:
        metadata["error"] = f"request error: {exc}"
    except ValueError as exc:
        metadata["error"] = str(exc)
    return [], metadata


def fetch_proteome_fasta(
    session: requests.Session,
    proteome_id: str,
) -> tuple[list[str], dict]:
    """Use UniParc only after a confirmed zero-result UniProtKB search."""
    pages, metadata = fetch_fasta_paginated(session, UNIPROTKB_SEARCH_URL, proteome_id)
    metadata["source_database"] = "UniProtKB"
    if not metadata["error"] and metadata["expected_records"] == 0:
        pages, metadata = fetch_fasta_paginated(session, UNIPARC_SEARCH_URL, proteome_id)
        metadata["source_database"] = "UniParc"
        if not metadata["error"] and not pages:
            metadata["error"] = "No records in either database"

    metadata["final_status"] = "failed" if metadata["error"] else "success"
    return pages, metadata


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


def download_proteomes(proteome_ids: list[str], staged_file: Path) -> pd.DataFrame:
    """Write successful downloads to a temporary FASTA and report every attempt."""
    report_rows = []
    with make_session() as session, staged_file.open("w", encoding="utf-8") as out:
        for proteome_id in tqdm(proteome_ids, desc="Downloading proteomes", unit="proteome"):
            pages, metadata = fetch_proteome_fasta(session, proteome_id)
            if metadata["final_status"] == "success":
                write_fasta_pages(pages, proteome_id, metadata["source_database"], out)
            report_rows.append(metadata)
            time.sleep(0.2)

    return pd.DataFrame(report_rows)


def main() -> None:
    """Replace the FASTA and report only after all downloads succeed."""
    proteome_ids = load_proteome_ids()

    output_file = UNIPROT_RAW_DIR / "all_proteomes.fasta"
    report_file = REPORTS_DIR / "proteome_download_report.csv"

    report_file.parent.mkdir(parents=True, exist_ok=True)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    if not proteome_ids:
        raise SystemExit("No proteome IDs to download")

    with TemporaryDirectory(dir=output_file.parent) as tmp:
        staged = Path(tmp) / output_file.name
        report = download_proteomes(proteome_ids, staged)
        failures = (report["final_status"] == "failed").sum()
        if failures:
            failure_file = report_file.with_suffix(".failed.csv")
            report.to_csv(failure_file, index=False)
            raise SystemExit(f"{failures} downloads failed. FASTA unchanged. See {failure_file}")

        with TemporaryDirectory(dir=report_file.parent) as report_tmp:
            staged_report = Path(report_tmp) / report_file.name
            report.to_csv(staged_report, index=False)
            staged.replace(output_file)
            staged_report.replace(report_file)

    print(f"Saved FASTA: {output_file}")
    print(f"Saved report: {report_file}")
    print(f"Total protein records: {report['n_records'].sum()}")
    print(report["source_database"].value_counts())


if __name__ == "__main__":
    main()
