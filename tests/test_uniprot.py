from unittest.mock import Mock

import pytest
import requests

from crossreactivity import uniprot


@pytest.mark.parametrize(
    "name, expected",
    [(None, None), ("  ", None), (" Example ", "Example"), (" A  B  C ", "A B")],
)
def test_name_formatting(name, expected):
    assert uniprot.extract_genus_species(name) == expected


def test_metadata_response():
    session = Mock(spec=requests.Session)
    session.get.return_value.json.return_value = {
        "taxonomy": {"scientificName": "Example name extra"},
        "strain": "example",
    }
    result = uniprot.fetch_proteome_metadata("TEST", session=session, timeout=5)
    assert session.get.call_args.kwargs["timeout"] == 5
    assert result == {
        "Proteome_ID": "TEST",
        "Scientific_name": "Example name extra",
        "Genus_species": "Example name",
        "Strain": "example",
    }


def test_metadata_timeout(capsys):
    session = Mock(spec=requests.Session)
    session.get.side_effect = requests.Timeout("offline")
    result = uniprot.fetch_proteome_metadata("TEST", session=session)
    assert result["Proteome_ID"] == "TEST"
    assert all(result[key] is None for key in ("Scientific_name", "Genus_species", "Strain"))
    assert "TEST" in capsys.readouterr().out


@pytest.mark.parametrize(
    "status, text, expected",
    [(200, ">example\nXYZ", ">example\nXYZ"), (200, "invalid", None), (404, ">example", None)],
)
def test_text_response(monkeypatch, status, text, expected):
    get = Mock(return_value=Mock(status_code=status, text=text))
    monkeypatch.setattr(uniprot.requests, "get", get)
    assert uniprot.fetch_uniprot_fasta("TEST", timeout=5) == expected
    assert get.call_args.kwargs["timeout"] == 5
