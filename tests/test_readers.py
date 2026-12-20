"""File readers: round trips through each supported text/binary format with known units."""
import io
import os

import numpy as np
import pytest

from conftest import close, selfaffine

ZM = selfaffine(64, 5 / 64, 0.5, 5, 3)          # nm
XS = np.arange(64) * 5e-6 / 64                   # m


def test_matrix_with_header(afm):
    buf = io.StringIO()
    np.savetxt(buf, ZM * 1e-9, header="Channel: Height\nWidth: 5.000 um\nHeight: 5.000 um\nValue units: m",
               comments="# ")
    d = afm.read_afm("matrix.txt", buf.getvalue().encode())
    assert d.nx == 64 and close(d.size[0], 5, 1e-9) and close(np.std(d.z), 5, 0.01, True)


def test_xyz_in_metres(afm):
    t = "".join(f"{XS[i]:.6e}\t{XS[j]:.6e}\t{ZM[j, i] * 1e-9:.6e}\n" for j in range(64) for i in range(64))
    d = afm.read_afm("xyz_m.txt", t.encode())
    assert close(d.size[0], 5, 1e-6, True) and close(np.std(d.z), 5, 0.01, True)


def test_xyz_in_micrometres(afm):
    t = "".join(f"{XS[i] * 1e6:.6f} {XS[j] * 1e6:.6f} {ZM[j, i]:.6f}\n" for j in range(64) for i in range(64))
    d = afm.read_afm("xyz_um.txt", t.encode())
    assert close(d.dx, 5 / 64, 1e-4, True)


def test_gwy_round_trip(afm, tmp_path):
    gwyfile = pytest.importorskip("gwyfile")
    from gwyfile.objects import GwyContainer, GwyDataField, GwySIUnit
    obj = GwyContainer()
    obj["/0/data/title"] = "Height"
    obj["/0/data"] = GwyDataField(ZM * 1e-9, xreal=5e-6, yreal=5e-6, si_unit_xy=GwySIUnit(unitstr="m"),
                                  si_unit_z=GwySIUnit(unitstr="m"))
    p = os.path.join(tmp_path, "s.gwy")
    obj.tofile(p)
    d = afm.read_file(p)
    assert close(d.size[0], 5, 1e-9) and close(np.std(d.z), 5, 0.01, True)


def test_text_without_size_is_refused(afm):
    buf = io.StringIO(); np.savetxt(buf, ZM)
    with pytest.raises(ValueError):
        afm.read_afm("bare.txt", buf.getvalue().encode())
    d = afm.read_afm("bare.txt", buf.getvalue().encode(), scan_size_um=2.0, z_unit="nm")
    assert close(d.size[0], 2.0, 1e-9)


def test_unsupported_binary_is_refused(afm):
    with pytest.raises(ValueError):
        afm.read_afm("x.bin", b"\x00\x01" * 1000)


def test_too_small_image_is_refused(afm):
    with pytest.raises(ValueError):
        afm.read_afm("tiny.txt", b"Width: 1 um\nHeight: 1 um\n" + b"\n".join(b"1 2 3 4" for _ in range(4)))
