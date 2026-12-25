import pytest

from crossreactivity.config import config, load_config


def test_config_structure():
    required = {
        "filtering": ("min_epitope_length", "max_epitope_length"),
        "matching": ("min_match_length",),
    }
    for section, keys in required.items():
        for key in keys:
            assert type(config[section][key]) is int, f"{section}.{key}"


@pytest.mark.parametrize("contents", ["", "[]", "key: [", "{}"])
def test_invalid_config_names_file(tmp_path, contents):
    path = tmp_path / "invalid.yaml"
    path.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match="invalid.yaml"):
        load_config(path)


def test_missing_config_names_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="missing.yaml"):
        load_config(tmp_path / "missing.yaml")
