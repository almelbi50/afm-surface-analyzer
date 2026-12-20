"""Sdq against an exactly known slope: periodic sums of plane waves with a chosen highest frequency.
Compares the tool with Gwyddion. python validation/sdq_truth.py (the Gwyddion column needs a Windows Gwyddion install)"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "src")); sys.path.insert(0, HERE)
from afm_surface_analyzer import core as A
try:
    import gwy_ctypes as G
except Exception:
    G = None
rng = np.random.default_rng(1); N = 512; L = 5.0; dx = L / N
x = np.arange(N) * dx; X, Y = np.meshgrid(x, x)
worst = 0
for frac in (0.1, 0.3, 0.6, 0.9):
    z = np.zeros((N, N)); g2 = 0
    for _ in range(300):
        kx, ky = rng.integers(-int(frac * N / 2 * 0.7), int(frac * N / 2 * 0.7) + 1, 2)
        if kx == 0 and ky == 0: continue
        a = rng.normal() / math.hypot(kx, ky) ** 1.5; ph = rng.random() * 2 * math.pi
        fx, fy = kx / L, ky / L
        z += a * np.cos(2 * math.pi * (fx * X + fy * Y) + ph); g2 += a * a / 2 * (2 * math.pi) ** 2 * (fx * fx + fy * fy)
    true = math.sqrt(g2) * 1e-3
    ours = A.hybrid_parameters(z, dx, dx)["Sdq"]
    line = f"highest f ≤ {frac:.1f}·fN  true {true:.5f}  tool {ours:.5f} ({(ours / true - 1) * 100:+.1f} %)"
    if G:
        gw = G.stats(G.from_numpy(z * 1e-9, L * 1e-6, L * 1e-6))["Sdq"]
        line += f"  Gwyddion {gw:.5f} ({(gw / true - 1) * 100:+.1f} %)"
    print(line)
    worst = max(worst, abs(ours / true - 1))
print("worst tool error", f"{worst * 100:.1f} %")
