"""Cross-check AFM Surface Analyzer V2 against Gwyddion (installed desktop build, called through ctypes).
For every sample: (1) file reading — Gwyddion's own loader vs ours, pixel by pixel;
(2) the same processing (least-squares plane) in both, then Sa, Sq, Ssk, Sku, Sp, Sv, Sz, Sdq, Sdr;
(3) radial PSD from each program, Hurst exponent fitted in the same band with the same fit routine.
python validation/compare_gwyddion.py  ->  validation/comparison.csv + comparison.json
Needs a Windows install of Gwyddion 2.x (set GWYDDION_DIR if it is not in C:\\Program Files\\Gwyddion)."""
import csv, glob, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src")); sys.path.insert(0, HERE)
from afm_surface_analyzer import core as A
import gwy_ctypes as G

OUT = HERE
FILES = sorted(glob.glob(os.path.join(ROOT, "tests", "data", "0*"))) + \
        sorted(glob.glob(os.path.join(HERE, "published-data", "P*")))
KEYS = ["Sa", "Sq", "Ssk", "Sku", "Sp", "Sv", "Sz", "Sdq", "Sdr"]
NM = {"Sa", "Sq", "Sp", "Sv", "Sz"}


def fit_H(f, p, lo, hi):
    """Same routine as the tool: log grid, equal weight per decade."""
    m = (f >= lo) & (f <= hi) & (p > 0)
    if m.sum() < 5: return float("nan")
    lf, lp = np.log10(f[m]), np.log10(p[m])
    g = np.linspace(lf.min(), lf.max(), min(40, int(m.sum())))
    return (-np.polyfit(g, np.interp(g, lf, lp), 1)[0] - 2) / 2


rows = []
for path in FILES:
    name = os.path.basename(path)
    d = A.read_afm(name, open(path, "rb").read(), scan_size_um={"07_": 2.0, "P2_": 3.0}.get(name[:3]))
    r = A.analyze(d, level="plane", grains=False)
    z_ours = np.asarray(d.z, float) if hasattr(d, "z") else None
    raw = d.z_nm if hasattr(d, "z_nm") else z_ours
    xr, yr = d.size[0] * 1e-6, d.size[1] * 1e-6

    # ---- (1) reading
    read = "Gwyddion cannot open it without a dialog: our data passed to Gwyddion"
    field = None; read_ok = None
    try:
        chans = G.load(path)
    except RuntimeError:
        chans = []
    if chans:
        best = None
        for title, f in chans:
            zg = G.to_numpy(f) * 1e9
            if zg.shape != raw.shape: continue
            for tag, zz in (("", zg), (" (rows flipped)", zg[::-1])):
                e = np.max(np.abs((zz - zz.mean()) - (raw - raw.mean()))) / max(np.std(raw), 1e-12)
                if best is None or e < best[0]: best = (e, title, f, tag)
        if best:
            e, title, field, tag = best
            gx, gy = G.size_m(field)
            size_err = max(abs(gx / xr - 1), abs(gy / yr - 1))
            read_ok = e < 1e-4 and size_err < 1e-4
            read = (f"channel '{title}'{tag}: max |Δz| = {e:.1e}·Sq, size Δ = {size_err:.1e}"
                    + (" — identical" if read_ok else " — DIFFERENT"))
            if tag:   # use the same orientation as ours for the parameters
                field = G.from_numpy(G.to_numpy(field)[::-1], gx, gy)
        else:
            read = f"Gwyddion read {len(chans)} channel(s), none with our shape {raw.shape}"
    if field is None:
        field = G.from_numpy(raw * 1e-9, xr, yr)

    # ---- (2) same processing, parameters
    G.plane_level(field)
    g = G.stats(field)
    gw = {k: (g[k] * 1e9 if k in NM else g[k] * 100 if k == "Sdr" else g[k]) for k in KEYS}
    ours = {**r["height"], **r["hybrid"]}

    # ---- (3) PSD → H in the tool's band
    fit = r["psd"]["fit"]
    k, W = G.rpsdf(field)
    fg = k / (2 * math.pi) * 1e-6
    # Gwyddion's radial PSDF is integrated over the angle: W_r(k) = ∫ W(k,φ) k dφ, so divide by k
    Hg = fit_H(fg, W / k, fit["f_lo"], fit["f_hi"])
    Ho = fit["H"]

    row = dict(file=name, read=read, read_ok=read_ok, band=f"{fit['f_lo']:.3g}–{fit['f_hi']:.3g} µm⁻¹")
    for kk in KEYS:
        row[f"{kk}_ours"], row[f"{kk}_gwy"] = ours[kk], gw[kk]
        row[f"{kk}_rel"] = (ours[kk] - gw[kk]) / abs(gw[kk]) * 100 if gw[kk] else float("nan")
    row.update(H_ours=Ho, H_gwy=Hg, H_diff=Ho - Hg)
    rows.append(row)
    print(f"{name[:44]:44s} read:{'ok ' if read_ok else ('-- ' if read_ok is None else 'BAD')} "
          + " ".join(f"{kk} {row[kk + '_rel']:+.2f}%" for kk in ("Sa", "Sq", "Ssk", "Sku", "Sz", "Sdq", "Sdr"))
          + f"  H {Ho:.3f}/{Hg:.3f}")

with open(os.path.join(OUT, "comparison.csv"), "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
import json; json.dump(rows, open(os.path.join(OUT, "comparison.json"), "w", encoding="utf-8"), default=float, ensure_ascii=False, indent=1)
