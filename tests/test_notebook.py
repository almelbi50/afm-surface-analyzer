"""Runs the Colab notebook end to end (Colab upload/download and ipywidgets stubbed) in a subprocess."""
import os
import subprocess
import sys

import pytest

from conftest import HERE


def test_notebook_end_to_end(tmp_path):
    pytest.importorskip("pymupdf")
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    out = subprocess.run([sys.executable, os.path.join(HERE, "notebook_e2e.py")], cwd=tmp_path, env=env,
                         capture_output=True, text=True, encoding="utf-8", timeout=600)
    assert out.returncode == 0 and "NOTEBOOK E2E OK" in out.stdout, out.stdout[-2000:] + out.stderr[-2000:]
