from unittest.mock import Mock

import pytest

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
    "status, text, expected",
    [(200, ">example\nXYZ", ">example\nXYZ"), (200, "invalid", None), (404, ">example", None)],
)
def test_text_response(monkeypatch, status, text, expected):
    get = Mock(return_value=Mock(status_code=status, text=text))
    monkeypatch.setattr(uniprot.requests, "get", get)
    assert uniprot.fetch_uniprot_fasta("TEST", timeout=5) == expected
    assert get.call_args.kwargs["timeout"] == 5
