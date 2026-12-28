from unittest.mock import Mock

import pytest
import requests

from crossreactivity import uniprot


@pytest.mark.parametrize("accept", [None, "application/json"])
def test_uniprot_session(accept):
    with uniprot.make_uniprot_session(user_agent="example", accept=accept) as session:
        assert session.headers["User-Agent"] == "example"
        assert session.headers["Accept"] == (accept or "*/*")
        for scheme in ("http", "https"):
            retry = session.get_adapter(f"{scheme}://example.org").max_retries
            assert retry.total == retry.connect == retry.read == 5
            assert retry.backoff_factor == 2
            assert retry.respect_retry_after_header
            assert not retry.raise_on_status
            assert set(retry.allowed_methods) == {"GET"}
            assert set(retry.status_forcelist) == {429, 500, 502, 503, 504}


@pytest.mark.parametrize(
    "status,text,release,error",
    [
        (200, ">example", True, None),
        (200, "invalid", True, ValueError),
        (404, ">example", True, requests.HTTPError),
        (206, ">example", True, requests.HTTPError),
        (200, ">example", False, uniprot.ReleaseError),
    ],
)
def test_fasta_without_diagnostics(monkeypatch, status, text, release, error):
    response = requests.Response()
    response.status_code = status
    response._content = text.encode()
    if release:
        response.headers.update(
            {"X-UniProt-Release": "2026_01", "X-UniProt-Release-Date": "01-Jan-2026"}
        )
    session = Mock()
    session.get.return_value = response
    monkeypatch.setattr(uniprot, "perf_counter", Mock(side_effect=AssertionError))
    if error:
        with pytest.raises(error):
            uniprot.fetch_uniprot_fasta(session, "TEST")
    else:
        assert uniprot.fetch_uniprot_fasta(session, "TEST", timeout=5) == text
        session.get.assert_called_once_with(
            "https://rest.uniprot.org/uniprotkb/TEST.fasta", params=None, timeout=5
        )
