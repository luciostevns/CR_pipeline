"""Load the project configuration independently of the working directory."""

from pathlib import Path

import yaml

from .paths import PROJECT_ROOT

CONFIG_PATH = PROJECT_ROOT / "config" / "config.yaml"


def load_config(path: Path) -> dict:
    """Read UTF-8 YAML and identify invalid configuration files by path."""
    try:
        settings = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (yaml.YAMLError, UnicodeDecodeError) as exc:
        raise ValueError(f"Invalid configuration in {path}: {exc}") from exc
    if not isinstance(settings, dict) or not settings:
        raise ValueError(f"Expected a nonempty YAML mapping in {path}")
    return settings


config = load_config(CONFIG_PATH)
