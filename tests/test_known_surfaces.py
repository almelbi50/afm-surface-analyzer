"""Known-answer tests on synthetic surfaces whose parameters are known analytically."""
import math

import numpy as np
import pytest

from conftest import close, selfaffine

N, L, AMP, LAM = 256, 5.0, 10.0, 0.5          # sinusoidal grating: 256 px over 5 µm, A = 10 nm, λ = 0.5 µm
DX = L / N
X = np.arange(N) * DX
GRATING = AMP * np.sin(2 * np.pi * X / LAM)[None, :].repeat(N, 0)


@pytest.fixture(scope="module")
def grating(afm):
    return afm.analyze(afm.AFMData("grating", GRATING, DX, DX), level="none", grains=False)


@pytest.mark.parametrize("key,true,tol,rel", [
    ("Sa", 20 / math.pi, 0.01, True),
    ("Sq", 10 / math.sqrt(2), 0.005, True),
    ("Ssk", 0.0, 0.01, False),
    ("Sku", 1.5, 0.01, True),
    ("Sz", 20.0, 0.01, True),
    ("S10z", 20.0, 0.01, True),
])
def test_grating_height(grating, key, true, tol, rel):
    assert close(grating["height"][key], true, tol, rel)


def test_grating_hybrid(grating):
    k = 2 * math.pi * AMP * 1e-3 / LAM
    assert close(grating["hybrid"]["Sdq"], k / math.sqrt(2), 0.01, True)
    sdr = np.mean(np.sqrt(1 + (k * np.cos(np.linspace(0, 2 * np.pi, 100001))) ** 2) - 1) * 100
    assert close(grating["hybrid"]["Sdr"], sdr, 0.02, True)


def test_grating_spatial(grating):
    s = grating["spatial"]
    assert close(s["Sal"], LAM * math.acos(0.2) / (2 * math.pi), 0.03, True)
    assert close(s["Std"], 90.0, 2.0)          # ridges run along y


def test_plane_levelling_removes_tilt(afm):
    z = GRATING + 50 * X[None, :] + 20 * X[:, None]
    r = afm.analyze(afm.AFMData("tilt", z, DX, DX), grains=False)
    assert close(r["height"]["Sq"], 10 / math.sqrt(2), 0.01, True)


@pytest.mark.parametrize("hurst", [0.3, 0.5, 0.8])
def test_selfaffine_hurst(afm, hurst):
    z = selfaffine(512, 5 / 512, hurst, 5.0, 7)
    r = afm.analyze(afm.AFMData("sa", z, 5 / 512, 5 / 512), grains=False)
    assert close(r["psd"]["fit"]["H"], hurst, 0.05)
    assert close(r["height"]["Sq"], 5.0, 0.02, True)
    assert close(r["hhcf"]["alpha"], hurst, 0.1)          # HHCF α is biased toward 0.5 on finite images
    f, p = r["psd"]["f"], r["psd"]["psd"]
    integral = np.trapezoid(p * 2 * np.pi * f, f) if hasattr(np, "trapezoid") else np.trapz(p * 2 * np.pi * f, f)
    assert close(integral, r["height"]["Sq"] ** 2, 0.15, True)   # Parseval: ∫ PSD 2πf df ≈ Sq²


def test_gaussian_filter_transmission(afm):
    """ISO 16610-61 Gaussian filter transmits 50 % of the amplitude at the cut-off wavelength."""
    fl = afm.gaussian_lowpass(np.sin(2 * np.pi * X / 0.5)[None, :].repeat(N, 0), DX, DX, 0.5)
    assert close(np.ptp(fl[N // 2, 20:-20]) / 2, 0.5, 0.02)


def test_sdq_band_limited_truth(afm):
    """Sdq of periodic sums of plane waves with an exactly known rms slope."""
    rng = np.random.default_rng(1)
    n, size = 512, 5.0
    dx = size / n
    x = np.arange(n) * dx
    xx, yy = np.meshgrid(x, x)
    for frac, tol in ((0.1, 0.02), (0.3, 0.02), (0.6, 0.04), (0.9, 0.07)):
        z = np.zeros((n, n)); g2 = 0.0
        for _ in range(300):
            kx, ky = rng.integers(-int(frac * n / 2 * 0.7), int(frac * n / 2 * 0.7) + 1, 2)
            if kx == 0 and ky == 0:
                continue
            a = rng.normal() / math.hypot(kx, ky) ** 1.5
            fx, fy = kx / size, ky / size
            z += a * np.cos(2 * math.pi * (fx * xx + fy * yy) + rng.random() * 2 * math.pi)
            g2 += a * a / 2 * (2 * math.pi) ** 2 * (fx * fx + fy * fy)
        assert close(afm.hybrid_parameters(z, dx, dx)["Sdq"], math.sqrt(g2) * 1e-3, tol, True), frac


def _caps(centres, radius, height, rng, n=512, size=5.0):
    dx = size / n
    xx, yy = np.meshgrid(np.arange(n) * dx, np.arange(n) * dx)
    z = np.zeros((n, n))
    for cx, cy in centres:
        z = np.maximum(z, height * np.sqrt(np.clip(1 - ((xx - cx) ** 2 + (yy - cy) ** 2) / radius ** 2, 0, None)))
    return z + rng.normal(0, 0.3, z.shape), dx


def test_isolated_grains(afm):
    rng = np.random.default_rng(1)
    r0, cs = 0.15, []
    while len(cs) < 40:
        p = rng.uniform(0.3, 4.7, 2)
        if all(math.hypot(*(p - q)) > 2.6 * r0 for q in cs):
            cs.append(p)
    z, dx = _caps(cs, r0, 20.0, rng)
    r = afm.analyze(afm.AFMData("caps", z, dx, dx))
    g = r["grains"]
    assert g["count"] == 40
    hcap = g["threshold_nm"] - np.median(r["z"][z < 1])
    assert close(g["d_mean"], 2 * r0 * math.sqrt(max(0, 1 - (hcap / 20) ** 2)), 0.03, True)


def test_touching_grains(afm):
    rng = np.random.default_rng(1)
    rr, centres = 0.2, []
    for j in range(20):
        for i in range(20):
            cx = 0.25 + i * 2 * rr + (j % 2) * rr; cy = 0.25 + j * rr * math.sqrt(3)
            if cx < 4.75 and cy < 4.75:
                centres.append((cx, cy))
    z, dx = _caps(centres, rr, 20.0, rng)
    g = afm.analyze(afm.AFMData("touch", z, dx, dx))["grains"]
    assert abs(g["count"] + g["n_border"] - len(centres)) <= 2
    assert g["n_border"] == 0
