"""Optional cross-check against an installed Gwyddion 2.x (Windows), called through ctypes.
Skipped automatically when Gwyddion is not installed (e.g. on CI). Set GWYDDION_DIR if Gwyddion is not in
C:\\Program Files\\Gwyddion."""
import glob
import os
import sys

import numpy as np
import pytest

from conftest import DATA, PUBLISHED, ROOT

pytestmark = pytest.mark.gwyddion
sys.path.insert(0, os.path.join(ROOT, "validation"))
try:
    import gwy_ctypes as G
except Exception as e:  # noqa: BLE001 - any failure to load the DLLs means "not available"
    pytest.skip(f"Gwyddion not available: {type(e).__name__}", allow_module_level=True)

FILES = sorted(glob.glob(os.path.join(DATA, "0*"))) + sorted(glob.glob(os.path.join(PUBLISHED, "P*")))
NM = {"Sa", "Sq", "Sp", "Sv", "Sz"}


@pytest.mark.parametrize("path", FILES, ids=[os.path.basename(f)[:3] for f in FILES])
def test_parameters_match_gwyddion(afm, path):
    name = os.path.basename(path)
    if name[:3] in ("P3_", "P4_", "P5_", "P6_", "P7_"):      # Bruker files
        pytest.importorskip("pySPM")
    d = afm.read_afm(name, open(path, "rb").read(), scan_size_um={"07_": 2.0, "P2_": 3.0}.get(name[:3]))
    r = afm.analyze(d, level="plane", grains=False)
    field = G.from_numpy(d.z * 1e-9, d.size[0] * 1e-6, d.size[1] * 1e-6)
    G.plane_level(field)
    g = G.stats(field)
    ours = {**r["height"], **r["hybrid"]}
    for k in ("Sa", "Sq", "Ssk", "Sku", "Sp", "Sv", "Sz", "Sdq"):
        gw = g[k] * 1e9 if k in NM else g[k]
        assert abs(ours[k] - gw) <= 1e-6 * max(1.0, abs(gw)) + 1e-4 * abs(gw), (k, ours[k], gw)
    assert abs(ours["Sdr"] - g["Sdr"] * 100) <= 0.01 * abs(g["Sdr"] * 100) + 1e-6, (ours["Sdr"], g["Sdr"] * 100)
