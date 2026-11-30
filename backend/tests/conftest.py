"""Keep module bootstrap and each test out of the local research database."""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
_state = tempfile.TemporaryDirectory(prefix="halo-pytest-")
_template = Path(_state.name) / "seed.db"
os.environ["HALO_DB_PATH"] = str(_template)


@pytest.fixture(autouse=True)
def isolated_database(monkeypatch, tmp_path):
    from backend.app.core import persistence
    from backend.app.main import app  # noqa: F401 - create the seeded template on first use
    path = tmp_path / "graph.db"
    shutil.copyfile(_template, path)
    monkeypatch.setattr(persistence, "DB_PATH", path)
