import subprocess
import sys
from pathlib import Path


def test_imports_outside_project(tmp_path):
    root = Path(__file__).resolve().parents[1]
    code = """
import sys
from pathlib import Path
from crossreactivity import config, paths, uniprot, utils

assert paths.PROJECT_ROOT == Path(sys.argv[1])
assert config.CONFIG_PATH == paths.PROJECT_ROOT / "config/config.yaml"
assert config.config
"""
    subprocess.run([sys.executable, "-B", "-c", code, str(root)], cwd=tmp_path, check=True)
    assert not list(tmp_path.iterdir())


def test_script_imports_are_idle(tmp_path, monkeypatch):
    """Import every Python entry point without reading datasets or producing outputs."""
    import runpy
    import socket

    import matplotlib.pyplot as plt
    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    scripts = sorted((root / "scripts").rglob("*.py"))
    assert scripts

    def unexpected(*args, **kwargs):
        raise AssertionError("Unexpected data access, network request or plot during import")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pd, "read_csv", unexpected)
    monkeypatch.setattr(pd.DataFrame, "to_csv", unexpected)
    monkeypatch.setattr(socket.socket, "connect", unexpected)
    monkeypatch.setattr(plt, "show", unexpected)
    monkeypatch.setattr(plt, "subplots", unexpected)
    for script in scripts:
        namespace = runpy.run_path(str(script))
        assert callable(namespace.get("main")), script
    assert not list(tmp_path.iterdir())
