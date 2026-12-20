import os
import sys

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
PUBLISHED = os.path.join(ROOT, "validation", "published-data")
sys.path.insert(0, os.path.join(ROOT, "src"))   # run the tests without installing the package


def selfaffine(n, dx, hurst, sigma, seed):
    """Periodic self-affine surface with PSD ~ f^-(2H+2), scaled to rms height sigma."""
    rng = np.random.default_rng(seed)
    fx = np.fft.fftfreq(n, dx)
    f = np.hypot(*np.meshgrid(fx, fx))
    f[0, 0] = np.inf
    amp = f ** (-(hurst + 1))
    z = np.real(np.fft.ifft2(amp * np.exp(2j * np.pi * rng.random((n, n)))))
    z -= z.mean()
    return z / z.std() * sigma


def close(got, true, tol, rel=False):
    err = abs(got - true) / (abs(true) if rel else 1)
    return bool(np.isfinite(got) and err <= tol)


@pytest.fixture(scope="session")
def afm():
    import afm_surface_analyzer
    return afm_surface_analyzer
