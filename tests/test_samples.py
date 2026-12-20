"""The eight sample files in tests/data, analysed with the settings of the answer key (truth.json)."""
import json
import math
import os

import numpy as np
import pytest

from conftest import DATA

TRUTH = json.load(open(os.path.join(DATA, "truth.json"), encoding="utf-8"))


@pytest.mark.parametrize("name", sorted(TRUTH))
def test_sample(afm, name):
    t = dict(TRUTH[name])
    s = dict(t["settings"]); size = s.pop("scan_size_um", None)
    content = open(os.path.join(DATA, name), "rb").read()
    if size:   # a text file without dimensions must be refused with a clear message
        with pytest.raises(ValueError):
            afm.read_afm(name, content)
    d = afm.read_afm(name, content, size)
    r = afm.analyze(d, **s)
    got = {**r["height"], **r["hybrid"], **r["spatial"], "H": r["psd"]["fit"]["H"], "Df": r["psd"]["fit"]["Df"],
           "size_um": d.size[0]}
    g = r["grains"]
    got["N"] = g["count"] + (g["n_border"] if name.startswith("05") else 0)
    if "cap_radius_um" in t:
        z = r["z"]; zb = np.median(z[z < g["threshold_nm"]])
        ht = g["threshold_nm"] - zb
        t["d_eq"] = 2 * t["cap_radius_um"] * math.sqrt(max(0, 1 - (ht / t["cap_height_nm"]) ** 2))
        got["d_eq"] = g["d_mean"]
    bad = []
    for k, tol in t["tol"].items():
        err = abs(got[k] - t[k]) / (abs(t[k]) if k in t.get("rel", []) else 1)
        if not (np.isfinite(got[k]) and err <= tol):
            bad.append(f"{k}: got {got[k]:.4g}, expected {t[k]:.4g}")
    assert not bad, bad
