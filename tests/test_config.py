from crossreactivity.config import config


def test_config_structure():
    required = {
        "filtering": ("min_epitope_length", "max_epitope_length"),
        "matching": ("overlap_min_sticking_out", "min_match_length"),
    }
    for section, keys in required.items():
        for key in keys:
            assert type(config[section][key]) is int, f"{section}.{key}"
