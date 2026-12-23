import pytest
import requests


@pytest.fixture(autouse=True)
def block_http(monkeypatch):
    """Fail on accidental requests, even when a client catches Exception."""

    def blocked(*args, **kwargs):
        pytest.fail("Unexpected HTTP request. Mock the client in the test.")

    monkeypatch.setattr(requests.Session, "request", blocked)
