"""Shared UniProt HTTP configuration and FASTA retrieval."""

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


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


def fetch_uniprot_fasta(protein_id: str, timeout: int = 60) -> str | None:
    url = f"https://rest.uniprot.org/uniprotkb/{protein_id}.fasta"
    try:
        r = requests.get(url, timeout=timeout)
        if r.status_code == 200 and r.text.startswith(">"):
            return r.text
    except Exception:
        pass
    return None
