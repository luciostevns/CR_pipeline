import pandas as pd
import pytest

from crossreactivity import utils


@pytest.mark.parametrize(
    "value", [None, pd.NA, float("nan"), "", "  ", " NaN ", " na ", "None", "NULL"]
)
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
        ("other,Gram_status\n", "missing columns: Pathogen_Organism"),
        ("Pathogen_Organism,Gram_status\nA,positive\n A,negative\n", "unique"),
        ("Pathogen_Organism,Gram_status\n ,positive\n", "nonempty"),
        ("Pathogen_Organism,Gram_status\nA,other\n", "positive or negative"),
    ],
)
def test_invalid_lookup(lookup, contents, message):
    lookup.write_text(contents)
    with pytest.raises(ValueError, match=message):
        utils.get_gram_status(pd.Series(["A"]))


def test_require_columns_allows_extra_fields():
    utils.require_columns(pd.DataFrame(columns=["id", "other"]), ["id"], "example")


@pytest.mark.parametrize("error_type", [ValueError, KeyError])
def test_require_columns_names_all_missing_fields(error_type):
    with pytest.raises(error_type, match="example is missing columns: a, z"):
        utils.require_columns(
            pd.DataFrame(columns=["id"]), ["z", "id", "a"], "example", error_type=error_type
        )


def test_clean_id_series_matches_scalars_and_preserves_index():
    values = pd.Series(
        [" 00a ", None, pd.NA, float("nan"), "", " NA ", "None", "null", "NaN", 42],
        index=[9, 8, 7, 6, 5, 4, 3, 2, 1, 1],
        name="id",
    )
    expected = pd.Series(
        [utils.clean_id(v) for v in values], index=values.index, name="id", dtype="string"
    )
    pd.testing.assert_series_equal(utils.clean_id(values), expected)
