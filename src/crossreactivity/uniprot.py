"""Shared UniProt HTTP configuration and FASTA retrieval."""

import time
from time import perf_counter
from typing import Any

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

UNIPROT_BASE_URL = "https://rest.uniprot.org"


def make_uniprot_session(*, user_agent: str, accept: str | None = None) -> requests.Session:
    """Create a session that retries temporary UniProt API failures."""
    session = requests.Session()

    retry = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=2,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
        respect_retry_after_header=True,
        raise_on_status=False,
    )

    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)

    session.headers["User-Agent"] = user_agent
    if accept is not None:
        session.headers["Accept"] = accept
    return session


class ReleaseError(ValueError):
    """The release is unknown or changed during a download."""


def response_release(response: requests.Response) -> tuple[str, str]:
    version = response.headers.get("X-UniProt-Release", "").strip()
    date = response.headers.get("X-UniProt-Release-Date", "").strip()
    if not version or not date:
        raise ReleaseError("Missing UniProt release or release date")
    return version, date


def get_uniprot_response(
    session: requests.Session,
    url: str,
    params: dict[str, Any] | None = None,
    *,
    timeout: float,
    row: dict[str, Any] | None = None,
    release: tuple[str, str] | None = None,
) -> requests.Response:
    """Retry interrupted responses and optionally record diagnostics."""
    for attempt in range(3):
        if row is not None:
            row["status_code"] = None
            row["requests"] += 1
            started = perf_counter()
        try:
            response = session.get(url, params=params, timeout=timeout)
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
            break
        finally:
            if row is not None:
                row["http_seconds"] += perf_counter() - started
        if row is not None:
            row["observed_retries"] += 1
        time.sleep(2**attempt)

    if row is not None:
        row["status_code"] = response.status_code
        row["decoded_bytes"] += len(response.content)
        retries = getattr(response.raw, "retries", None)
        row["observed_retries"] += len(getattr(retries, "history", ()))
    response.raise_for_status()
    if response.status_code != 200:
        raise requests.HTTPError(f"Unexpected HTTP {response.status_code}", response=response)
    actual = response_release(response)
    if release is not None and release != actual:
        raise ReleaseError(f"Expected {release}, received {actual}")
    if row is not None:
        row["release"], row["release_date"] = actual
    return response


def result_count(response: requests.Response) -> int:
    """Only search responses reliably provide the total."""
    total = response.headers.get("X-Total-Results", "")
    if not total.isdecimal():
        raise ValueError("Missing or invalid X-Total-Results")
    return int(total)


def get_uniprot_stream(
    session: requests.Session,
    url: str,
    params: dict[str, Any],
    probe: requests.Response,
    *,
    timeout: float,
    row: dict[str, Any] | None = None,
) -> requests.Response:
    """Check a full response against its count probe and release."""
    release = response_release(probe)
    response = get_uniprot_response(session, url, params, timeout=timeout, row=row, release=release)
    if "next" in response.links:
        raise ValueError("Unexpected pagination in UniProt stream")
    if "X-Total-Results" in response.headers and result_count(response) != result_count(probe):
        raise ValueError("Stream total differs from search probe")
    return response


def fetch_uniprot_fasta(session: requests.Session, protein_id: str, timeout: int = 60) -> str:
    url = f"{UNIPROT_BASE_URL}/uniprotkb/{protein_id}.fasta"
    text = get_uniprot_response(session, url, timeout=timeout).text
    if not text.startswith(">"):
        raise ValueError("Invalid UniProt FASTA response")
    return text
