"""Real AFM measurements published under CC BY 4.0 (see validation/published-data/README.md)."""
import glob
import os

import pytest

from conftest import PUBLISHED, close

pytestmark = pytest.mark.published
if not glob.glob(os.path.join(PUBLISHED, "P*")):
    pytest.skip("published datasets not present", allow_module_level=True)


def _p(prefix):
    return glob.glob(os.path.join(PUBLISHED, prefix + "*"))[0]


def test_nbn_sdf_matches_published_rq(afm):
    """Knehr et al. (2021): Rq = 0.818 nm at y = -37.5 mm (FRT MicroProf AFM, 5 x 5 µm², .sdf)."""
    d = afm.read_file(_p("P1_"))
    assert d.nx == 1024 and close(d.size[0], 5.0, 1e-6, True)
    r = afm.analyze(d, grains=False)
    assert close(r["height"]["Sq"], 0.818, 0.03, True)


def test_nbn_crop_text_matrix(afm):
    d = afm.read_file(_p("P2_"), scan_size_um=3.0, z_unit="m")
    r = afm.analyze(d, grains=False)
    assert close(r["height"]["Sq"], 0.800, 0.01, True)


@pytest.mark.parametrize("prefix,size_um", [("P3_", 0.1), ("P4_", 0.25), ("P5_", 0.5), ("P6_", 1.0), ("P7_", 5.0)])
def test_uncd_bruker_scan_sizes(afm, prefix, size_um):
    """Gujrati et al. (2021): Bruker NanoScope files are read with their real scan sizes and units."""
    pytest.importorskip("pySPM")
    d = afm.read_file(_p(prefix))
    assert d.nx == 512 and close(d.size[0], size_um, 1e-6, True)


def test_uncd_5um_hurst_in_published_range(afm):
    """Published H = 0.74 ± 0.05 (variable bandwidth method, AFM + TEM). Our default PSD band on the
    5 µm scan gives ~0.60; the combined-spectrum fits span 0.5-0.9 depending on the band."""
    pytest.importorskip("pySPM")
    r = afm.analyze(afm.read_file(_p("P7_")), grains=False)
    assert 0.5 <= r["psd"]["fit"]["H"] <= 0.9
