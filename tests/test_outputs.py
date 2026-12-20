"""Outputs: PDF reports (English and Arabic), CSV tables, figure and command-line interface."""
import os
import subprocess
import sys

import pytest

from conftest import DATA, ROOT

FILE = os.path.join(DATA, "02_selfaffine_H0.5_matrix_m.txt")


@pytest.fixture(scope="module")
def result(afm):
    return afm.analyze(afm.read_file(FILE))


@pytest.mark.parametrize("lang", ["en", "ar"])
def test_pdf_report(afm, result, tmp_path, lang):
    p = os.path.join(tmp_path, f"report_{lang}.pdf")
    afm.build_pdf_report(p, [result], lang=lang)
    with open(p, "rb") as fh:
        head = fh.read(5)
    assert head == b"%PDF-" and os.path.getsize(p) > 20_000


def test_pdf_text_and_links(afm, result, tmp_path):
    pymupdf = pytest.importorskip("pymupdf")
    p = os.path.join(tmp_path, "r.pdf")
    afm.build_pdf_report(p, [result], lang="en")
    doc = pymupdf.open(p)
    text = "".join(pg.get_text() for pg in doc)
    assert "Sq" in text and "Hurst" in text
    for pg in doc:
        for link in pg.get_links():
            assert not link.get("uri", "https://").startswith("file:")


def test_csv_and_figure(afm, result, tmp_path):
    csv = afm.tables_csv(result)
    assert "Sq" in csv and "Sdr" in csv
    fig = afm.make_figure(result)
    fig.savefig(os.path.join(tmp_path, "f.png"), dpi=60)
    assert os.path.getsize(os.path.join(tmp_path, "f.png")) > 5_000


def test_parameter_table_has_iso_parameters(afm, result):
    symbols = {row[0] for row in afm.parameter_table(result)}
    for s in ("Sa", "Sq", "Ssk", "Sku", "Sp", "Sv", "Sz", "S10z", "Sal", "Str", "Std", "Sdq", "Sdr"):
        assert s in symbols


def test_cli(tmp_path):
    pdf, csv = os.path.join(tmp_path, "c.pdf"), os.path.join(tmp_path, "c.csv")
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "src"), PYTHONIOENCODING="utf-8")
    out = subprocess.run([sys.executable, "-m", "afm_surface_analyzer", FILE, "--pdf", pdf, "--csv", csv,
                          "--source", "synthetic test surface"],
                         capture_output=True, text=True, encoding="utf-8", env=env, check=True).stdout
    assert "Sq" in out and os.path.exists(pdf) and os.path.exists(csv)
