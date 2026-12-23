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
