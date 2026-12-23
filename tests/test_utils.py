import pandas as pd
import pytest

from crossreactivity import utils


@pytest.mark.parametrize("value", [None, pd.NA, float("nan"), "", "  ", " NaN "])
def test_clean_id_missing(value):
    assert utils.clean_id(value) is None


@pytest.mark.parametrize("value, expected", [(" aBc ", "ABC"), ("001", "001"), (42, "42")])
def test_clean_id(value, expected):
    assert utils.clean_id(value) == expected


@pytest.fixture
def lookup(tmp_path, monkeypatch):
    monkeypatch.setattr(utils, "EXTERNAL_DIR", tmp_path)
    return tmp_path / "gram_status.csv"


def test_missing_lookup_preserves_index(lookup):
    names = pd.Series(["example", "other"], index=[9, 3])
    with pytest.warns(UserWarning, match="missing"):
        result = utils.get_gram_status(names)
    pd.testing.assert_series_equal(result, pd.Series(pd.NA, index=names.index, dtype="string"))


def test_partial_lookup_preserves_order_and_missing_values(lookup):
    lookup.write_text("Pathogen_Organism,Gram_status\n A ,Positive\nB,negative\n")
    names = pd.Series(["B", "unknown", " A", "B"], index=[7, 2, 4, 8])
    with pytest.warns(UserWarning, match="without Gram status"):
        result = utils.get_gram_status(names)
    expected = pd.Series(
        ["negative", pd.NA, "positive", "negative"], index=names.index, dtype="string"
    )
    pd.testing.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "contents, message",
    [
        ("other,Gram_status\n", "must contain"),
        ("Pathogen_Organism,Gram_status\nA,positive\n A,negative\n", "unique"),
        ("Pathogen_Organism,Gram_status\n ,positive\n", "nonempty"),
        ("Pathogen_Organism,Gram_status\nA,other\n", "positive or negative"),
    ],
)
def test_invalid_lookup(lookup, contents, message):
    lookup.write_text(contents)
    with pytest.raises(ValueError, match=message):
        utils.get_gram_status(pd.Series(["A"]))
