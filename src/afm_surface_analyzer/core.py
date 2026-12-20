# ==============================================================================
# Phy-Lab AFM Surface Analyzer  -  V2.1
# phy-lab.com
#
# What it does
#   1. Reads AFM height data: Gwyddion (.gwy), Bruker/NanoScope (.spm, .000 …),
#      Gwyddion/ASCII height matrices and XYZ text files, with their real units.
#   2. Levels the surface (plane or 2nd-order polynomial, optional row alignment) and,
#      only if you ask for it, applies ISO 16610-61 Gaussian filters
#      (L-filter: removes waviness longer than λc; S-filter: removes noise shorter than λs).
#   3. Computes ISO 25178 areal parameters
#        height:   Sa, Sq, Ssk, Sku, Sp, Sv, Sz, S10z
#        spatial:  Sal, Str, Std
#        hybrid:   Sdq, Sdr
#   4. Spectral and scaling analysis: radial PSD, Hurst exponent H and fractal dimension Df,
#      height-height correlation function (HHCF) with roughness exponent α and correlation length ξ.
#   5. Grain analysis (threshold + watershed): count, density, equivalent diameter, circularity.
#   6. Exports a branded PDF report (phy-lab.com identity), figures and CSV tables.
#
# Units used everywhere:  lateral x, y in µm  ·  heights z in nm
# ==============================================================================

import io, os, re, math, struct, datetime, tempfile
import numpy as np
from scipy import ndimage as ndi
from scipy import stats

VERSION = "2.1"

# ------------------------------------------------------------------ settings --
ACF_THRESHOLD = 0.2          # ISO 25178: Sal is where the ACF first decays to 0.2
MIN_GRAIN_PX = 9             # grains smaller than this (pixels) are ignored
PSD_FIT = (0.02, 0.25)       # default PSD fit range, as fractions of the Nyquist frequency

_LEN_TO_UM = {"m": 1e6, "mm": 1e3, "um": 1.0, "µm": 1.0, "μm": 1.0, "~m": 1.0, "nm": 1e-3, "pm": 1e-6,
              "a": 1e-4, "å": 1e-4, "angstrom": 1e-4}
_LEN_TO_NM = {k: v * 1e3 for k, v in _LEN_TO_UM.items()}


def _unit(s):
    s = (s or "").strip().lower().replace("micron", "um").replace("µ", "u").replace("μ", "u")
    return {"um": "um", "u": "um"}.get(s, s)


class AFMData:
    """Height map z (nm) on a regular grid with pixel steps dx, dy (µm)."""

    def __init__(self, name, z_nm, dx_um, dy_um, channel="Height", notes=None):
        self.name, self.channel = name, channel
        self.z = np.asarray(z_nm, float)
        self.dx, self.dy = float(dx_um), float(dy_um)
        self.notes = list(notes or [])
        self.source = ""          # optional: where the sample comes from (lab, paper, DOI); printed in the report
        self.published = []       # optional: published values to compare with (see comparison_rows)

    @property
    def ny(self): return self.z.shape[0]

    @property
    def nx(self): return self.z.shape[1]

    @property
    def size(self): return self.nx * self.dx, self.ny * self.dy


# ================================================================ readers ===
def read_afm(name, content, scan_size_um=None, z_unit=None):
    """Read one AFM file. content: bytes. scan_size_um / z_unit override what the file says."""
    ext = os.path.splitext(name)[1].lower()
    if ext == ".gwy" or content[:4] == b"GWYP":
        d = _read_gwy(name, content)
    elif ext == ".sdf" or content[:5] in (b"bBCR-", b"aBCR-"):
        d = _read_sdf(name, content)
    elif ext == ".spm" or re.fullmatch(r"\.\d{3}", ext) or content[:40].lstrip().startswith(b"\\*File list"):
        d = _read_bruker(name, content)
    else:
        if b"\x00" in content[:2000]:
            raise ValueError(f"{name}: binary format not supported. Export the height channel from your AFM "
                             "software (or Gwyddion) as .gwy, .sdf, an ASCII height matrix or XYZ text.")
        d = _read_text(name, content.decode("utf-8", errors="ignore"), scan_size_um, z_unit)
        return _finish(d)
    if scan_size_um:
        sx, sy = (scan_size_um, scan_size_um) if np.isscalar(scan_size_um) else scan_size_um
        d.dx, d.dy = sx / d.nx, sy / d.ny
        d.notes.append(f"scan size set by user: {sx:g} × {sy:g} µm")
    if z_unit:
        d.notes.append(f"z unit '{z_unit}' ignored: binary files carry their own unit")
    return _finish(d)


def _finish(d):
    bad = ~np.isfinite(d.z)
    if bad.all():
        raise ValueError(f"{d.name}: no valid height values")
    if bad.any():
        d.z[bad] = np.nanmean(d.z)
        d.notes.append(f"{bad.sum()} invalid pixels replaced by the mean height")
    if min(d.z.shape) < 16:
        raise ValueError(f"{d.name}: image too small ({d.nx}×{d.ny} px); at least 16×16 is needed")
    return d


# ---- Gwyddion native (.gwy) -------------------------------------------------
def _gwy_object(buf, p):
    end = buf.index(b"\0", p); oname = buf[p:end].decode("latin1"); p = end + 1
    size = struct.unpack_from("<I", buf, p)[0]; p += 4
    stop, comp = p + size, {}
    while p < stop:
        end = buf.index(b"\0", p); key = buf[p:end].decode("latin1"); p = end + 1
        t = chr(buf[p]); p += 1
        val, p = _gwy_value(buf, p, t)
        comp[key] = val
    return {"__class__": oname, **comp}, stop


def _gwy_value(buf, p, t):
    fmt = {"b": "<?", "c": "<c", "i": "<i", "q": "<q", "d": "<d"}
    if t in fmt:
        return struct.unpack_from(fmt[t], buf, p)[0], p + struct.calcsize(fmt[t])
    if t == "s":
        end = buf.index(b"\0", p); return buf[p:end].decode("utf-8", "replace"), end + 1
    if t == "o":
        return _gwy_object(buf, p)
    if t in "CIQD":
        n = struct.unpack_from("<I", buf, p)[0]; p += 4
        dt = {"C": "u1", "I": "<i4", "Q": "<i8", "D": "<f8"}[t]
        arr = np.frombuffer(buf, dtype=dt, count=n, offset=p).copy()
        return arr, p + n * np.dtype(dt).itemsize
    if t in "SO":
        n = struct.unpack_from("<I", buf, p)[0]; p += 4; out = []
        for _ in range(n):
            v, p = _gwy_value(buf, p, t.lower()); out.append(v)
        return out, p
    raise ValueError(f"unknown .gwy component type '{t}'")


def _read_gwy(name, content):
    if content[:4] != b"GWYP":
        raise ValueError(f"{name}: not a Gwyddion .gwy file")
    top, _ = _gwy_object(content, 4)
    chans = []
    for k, v in top.items():
        m = re.fullmatch(r"/(\d+)/data", k)
        if m and isinstance(v, dict) and v.get("__class__") == "GwyDataField":
            chans.append((int(m.group(1)), top.get(f"/{m.group(1)}/data/title", f"channel {m.group(1)}"), v))
    if not chans:
        raise ValueError(f"{name}: no image channel found in the .gwy file")
    chans.sort()
    pick = next((c for c in chans if re.search(r"height|topo|^z\b|zsensor", str(c[1]), re.I)), chans[0])
    _, title, f = pick
    nx, ny = int(f["xres"]), int(f["yres"])
    z = np.asarray(f["data"], float).reshape(ny, nx)
    uxy = _unit((f.get("si_unit_xy") or {}).get("unitstr", "m")) or "m"
    uz = _unit((f.get("si_unit_z") or {}).get("unitstr", "m")) or "m"
    notes = [f"Gwyddion file, channel '{title}' ({len(chans)} channel(s) in file)"]
    if uz not in _LEN_TO_NM:
        raise ValueError(f"{name}: channel '{title}' has unit '{uz}', not a height")
    kxy = _LEN_TO_UM.get(uxy, 1e6)
    return AFMData(name, z * _LEN_TO_NM[uz], float(f["xreal"]) * kxy / nx, float(f["yreal"]) * kxy / ny,
                   str(title), notes)


# ---- Surface Data File, ISO 25178-71 / BCR (.sdf) ---------------------------
_SDF_TYPES = {0: "u1", 1: "<u2", 2: "<u4", 3: "<f4", 4: "i1", 5: "<i2", 6: "<i4", 7: "<f8"}


def _read_sdf(name, content):
    """Binary ('bBCR') or ASCII ('aBCR') surface data file. Scales are in metres."""
    if content[:5] == b"bBCR-":
        manuf = content[8:18].decode("latin1", "replace").strip()
        nx, ny = struct.unpack_from("<HH", content, 42)
        xs, ys, zs, _zres = struct.unpack_from("<dddd", content, 46)
        comp, dtype, _chk = struct.unpack_from("<BBB", content, 78)
        if comp != 0:
            raise ValueError(f"{name}: compressed SDF files are not supported")
        dt = np.dtype(_SDF_TYPES[dtype])
        n = nx * ny
        if len(content) < 81 + n * dt.itemsize:
            raise ValueError(f"{name}: SDF file is shorter than its header says")
        raw = np.frombuffer(content, dtype=dt, count=n, offset=81).astype(float)
    elif content[:5] == b"aBCR-":
        text = content.decode("latin1", "replace")
        head, _, rest = text.partition("*")
        hd = {}
        for line in head.splitlines()[1:]:
            k, _, v = line.partition("=")
            if _:
                hd[k.strip().lower()] = v.strip()
        manuf = hd.get("manufacid", "")
        nx, ny = int(hd["numpoints"]), int(hd["numprofiles"])
        xs, ys, zs = (float(hd[k]) for k in ("xscale", "yscale", "zscale"))
        vals = rest.split("*")[0].split()
        raw = np.array(vals[:nx * ny], float)
        if raw.size != nx * ny:
            raise ValueError(f"{name}: SDF file has {raw.size} values, header says {nx * ny}")
    else:
        raise ValueError(f"{name}: not an SDF (BCR) file")
    z = raw.reshape(ny, nx) * zs * 1e9                   # m → nm
    return AFMData(name, z, xs * 1e6, ys * 1e6, "Height",
                   [f"SDF file ({manuf or 'unknown maker'}), {nx}×{ny} points, step {xs * 1e9:.4g} nm, "
                    f"z step {zs * 1e9:.4g} nm"])


# ---- Bruker / NanoScope (via pySPM) ----------------------------------------
def _read_bruker(name, content):
    try:
        import pySPM
    except ImportError as e:
        raise ValueError("Bruker files need the pySPM package (pip install pySPM)") from e
    tmp = os.path.join(tempfile.mkdtemp(prefix="afm_"), os.path.basename(name))
    with open(tmp, "wb") as fh:
        fh.write(content)
    scan = pySPM.Bruker(tmp)
    img, used = None, None
    for ch in ("Height Sensor", "Height", "Z Sensor", "Topography"):
        try:
            img = scan.get_channel(ch); used = ch; break
        except Exception:  # noqa: BLE001 - pySPM raises a bare Exception when absent
            continue
    if img is None:
        raise ValueError(f"{name}: no height channel (Height Sensor / Height / Z Sensor) in the file")
    real = img.size["real"]
    kxy = _LEN_TO_UM.get(_unit(real.get("unit", "um")))
    kz = _LEN_TO_NM.get(_unit(img.zscale))
    if kxy is None or kz is None:
        raise ValueError(f"{name}: unexpected units (lateral '{real.get('unit')}', z '{img.zscale}')")
    z = np.asarray(img.pixels, float) * kz
    ny, nx = z.shape
    return AFMData(name, z, real["x"] * kxy / nx, real["y"] * kxy / ny, used,
                   [f"Bruker file, channel '{used}', z unit '{img.zscale}', scan {real['x']:g} × "
                    f"{real['y']:g} {real.get('unit')}"])


# ---- text: height matrix or XYZ ---------------------------------------------
_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def _header_value(lines, key):
    for l in lines:
        m = re.match(rf"\s*[#%;]?\s*{key}\s*[:=]\s*([-+0-9.eE]+)\s*([^\s]*)", l, re.I)
        if m:
            return float(m.group(1)), m.group(2)
    return None, None


def _read_text(name, text, scan_size_um=None, z_unit=None):
    lines = text.splitlines()
    head = [l for l in lines[:60] if l.strip() and not _NUM.match(l.strip().replace(",", "."))]
    rows = []
    for l in lines:
        s = l.strip()
        if not s or s[0] in "#%;" or s[0].isalpha():
            continue
        if ";" in s or "\t" in s:
            s = s.replace(",", ".") if ";" in s and s.count(",") >= s.count(";") else s
        s = re.sub(r"[;,\t]", " ", s)
        try:
            rows.append([float(v) for v in s.split()])
        except ValueError:
            continue
    if not rows:
        raise ValueError(f"{name}: no numeric data found")
    ncol = {len(r) for r in rows}
    notes = []
    w, wu = _header_value(head, "Width"); h, hu = _header_value(head, "Height")
    vu = None
    for l in head:
        m = re.search(r"(?:value|z)[ _-]?units?\s*[:=]\s*([^\s]+)", l, re.I)
        if m:
            vu = _unit(m.group(1))
    if len(ncol) == 1 and ncol.pop() == 3 and len(rows) > 50:
        return _xyz(name, np.array(rows), scan_size_um, z_unit or vu, notes)
    width = max(len(r) for r in rows)
    rows = [r for r in rows if len(r) == width]
    z = np.array(rows, float)
    notes.append(f"ASCII height matrix {z.shape[1]}×{z.shape[0]}")
    # lateral size
    if scan_size_um:
        sx, sy = (scan_size_um, scan_size_um) if np.isscalar(scan_size_um) else scan_size_um
        notes.append(f"scan size set by user: {sx:g} × {sy:g} µm")
    elif w is not None:
        kx = _LEN_TO_UM.get(_unit(wu), None) or 1.0
        sx = w * kx; sy = (h * (_LEN_TO_UM.get(_unit(hu), None) or 1.0)) if h is not None else sx * z.shape[0] / z.shape[1]
        notes.append(f"scan size from header: {sx:g} × {sy:g} µm")
    else:
        raise ValueError(f"{name}: height matrix without scan size. Enter the scan size (µm) and run again.")
    # z unit
    zu = _unit(z_unit) if z_unit else vu
    if zu in _LEN_TO_NM:
        z = z * _LEN_TO_NM[zu]; notes.append(f"z unit: {zu}" + (" (set by user)" if z_unit else " (from header)"))
    else:
        z, why = _guess_z(z); notes.append(why)
    return AFMData(name, z, sx / z.shape[1], sy / z.shape[0], "Height", notes)


def _guess_z(z):
    span = np.nanmax(z) - np.nanmin(z)
    if span < 1e-4:
        return z * 1e9, "z unit guessed: m (values < 1e-4); set the z unit if this is wrong"
    if span < 0.05:
        return z * 1e3, "z unit guessed: µm (range < 0.05); set the z unit if this is wrong"
    return z, "z unit assumed: nm; set the z unit if this is wrong"


def _xyz(name, a, scan_size_um, z_unit, notes):
    x, y, zz = a[:, 0], a[:, 1], a[:, 2]

    def grid(v):
        u = np.unique(np.round(v, 12))
        if len(u) < 2:
            return u, 0.0
        step = np.median(np.diff(u))
        idx = np.round((v - u[0]) / step).astype(int)
        return idx, step

    ix, sx_step = grid(x); iy, sy_step = grid(y)
    nx, ny = ix.max() + 1, iy.max() + 1
    if nx * ny != len(zz) or nx < 2 or ny < 2:
        raise ValueError(f"{name}: XYZ points do not form a regular grid ({len(zz)} points)")
    z = np.full((ny, nx), np.nan); z[iy, ix] = zz
    span = max(nx * sx_step, ny * sy_step)
    if span < 1e-3:
        kxy, lab = 1e6, "m"
    elif span > 2000:
        kxy, lab = 1e-3, "nm"
    else:
        kxy, lab = 1.0, "µm"
    notes.append(f"XYZ file {nx}×{ny}, lateral unit guessed: {lab}")
    dx, dy = sx_step * kxy, sy_step * kxy
    if scan_size_um:
        sx, sy = (scan_size_um, scan_size_um) if np.isscalar(scan_size_um) else scan_size_um
        dx, dy = sx / nx, sy / ny; notes.append(f"scan size set by user: {sx:g} × {sy:g} µm")
    zu = _unit(z_unit) if z_unit else None
    if zu in _LEN_TO_NM:
        z = z * _LEN_TO_NM[zu]; notes.append(f"z unit: {zu}")
    elif lab == "m":
        z = z * 1e9; notes.append("z unit: m (same as lateral)")
    else:
        z, why = _guess_z(z); notes.append(why)
    return AFMData(name, z, dx, dy, "Height", notes)


# ============================================================= processing ===
def level(d, method="plane", align_rows=False):
    """Return levelled z. method: 'plane', 'poly2' or 'none'. align_rows: subtract each row's median first."""
    raw = d.z
    if method == "none":
        z = raw - np.median(raw, axis=1, keepdims=True) if align_rows else raw.copy()
        return z - z.mean()
    yy, xx = np.mgrid[0:d.ny, 0:d.nx]
    x = (xx * d.dx).ravel(); y = (yy * d.dy).ravel()
    cols = [np.ones_like(x), x, y]
    if method == "poly2":
        cols += [x * x, x * y, y * y]
    A = np.c_[tuple(cols)]

    def background(z):
        coef, *_ = np.linalg.lstsq(A, z.ravel(), rcond=None)
        return (A @ coef).reshape(z.shape)

    # row offsets are measured on the residual after the background fit (a row median taken on a
    # tilted or bowed row is not a stable reference), then the background is refitted; 4 passes
    offsets = np.zeros((d.ny, 1))
    for _ in range(4 if align_rows else 1):
        B = background(raw - offsets)
        if align_rows:
            offsets = offsets + np.median(raw - offsets - B, axis=1, keepdims=True)
    z = raw - offsets
    return z - background(z)


def gaussian_lowpass(z, dx, dy, cutoff_um):
    """ISO 16610-61 areal Gaussian low-pass: 50 % transmission at wavelength = cutoff.
    Mirror padding avoids wrap-around artefacts at the image edges."""
    ny, nx = z.shape
    zp = np.pad(z, ((ny // 2, ny // 2), (nx // 2, nx // 2)), mode="reflect")
    fy = np.fft.fftfreq(zp.shape[0], dy); fx = np.fft.fftfreq(zp.shape[1], dx)
    f2 = fy[:, None] ** 2 + fx[None, :] ** 2
    w = np.exp(-math.log(2) * cutoff_um ** 2 * f2)
    out = np.real(np.fft.ifft2(np.fft.fft2(zp) * w))
    return out[ny // 2: ny // 2 + ny, nx // 2: nx // 2 + nx]


def preprocess(d, method="plane", align_rows=False, l_cutoff_um=0.0, s_cutoff_um=0.0):
    """Levelling + optional L-filter (removes waviness λ > λc) + optional S-filter (removes noise λ < λs)."""
    z = level(d, method, align_rows)
    steps = [f"levelling: {method}" + (" + row alignment (median)" if align_rows else "")]
    if s_cutoff_um and s_cutoff_um > 0:
        z = gaussian_lowpass(z, d.dx, d.dy, s_cutoff_um)
        steps.append(f"S-filter (Gaussian low-pass) λs = {s_cutoff_um:g} µm")
    if l_cutoff_um and l_cutoff_um > 0:
        z = z - gaussian_lowpass(z, d.dx, d.dy, l_cutoff_um)
        steps.append(f"L-filter (Gaussian, removes waviness) λc = {l_cutoff_um:g} µm")
    if len(steps) == 1:
        steps.append("no filter (raw primary surface after levelling)")
    return z - z.mean(), steps


# ========================================================= ISO 25178 ======
def height_parameters(z):
    zc = z - z.mean()
    sq = math.sqrt(np.mean(zc ** 2))
    sp, sv = float(zc.max()), float(-zc.min())
    out = dict(Sa=float(np.mean(np.abs(zc))), Sq=sq, Sp=sp, Sv=sv, Sz=sp + sv,
               Ssk=float(np.mean(zc ** 3) / sq ** 3) if sq > 0 else float("nan"),
               Sku=float(np.mean(zc ** 4) / sq ** 4) if sq > 0 else float("nan"))
    out["S10z"] = _s10z(zc)
    return out


def _s10z(zc):
    """Mean of the 5 highest peaks + mean depth of the 5 deepest pits (local extrema at least
    1/50 of the image apart and above the 5 % of Sz pruning level)."""
    from skimage.feature import peak_local_max
    sep = max(2, min(zc.shape) // 50)
    sz = zc.max() - zc.min()
    out = []
    for s in (zc, -zc):
        pk = peak_local_max(s, min_distance=sep, exclude_border=False)
        v = np.sort(s[tuple(pk.T)])[::-1] if len(pk) else np.array([])
        v = v[v > 0.05 * sz]
        if len(v) < 5:
            return float("nan")
        out.append(v[:5].mean())
    return float(sum(out))


def hybrid_parameters(z, dx, dy):
    """Sdq (root-mean-square gradient, dimensionless) and Sdr (developed area ratio, %).
    Heights converted from nm to µm so the gradient is dimensionless.
    Sdq: forward differences between neighbouring pixels (central differences damp detail of
    2–3 px and underestimate the slope of rough surfaces). Sdr: true area of the triangulated
    surface, each cell of four pixels split into four triangles around its mean-height centre."""
    zu = z * 1e-3
    gx = np.diff(zu, axis=1) / dx
    gy = np.diff(zu, axis=0) / dy
    sdq = math.sqrt(np.mean(gx ** 2) + np.mean(gy ** 2))
    a, b, c, d = zu[:-1, :-1], zu[:-1, 1:], zu[1:, 1:], zu[1:, :-1]
    m = (a + b + c + d) / 4
    hx, hy = dx / 2, dy / 2

    corners = [(a, -hx, -hy), (b, hx, -hy), (c, hx, hy), (d, -hx, hy)]
    area = 0.0
    for k in range(4):
        z0, x0, y0 = corners[k]; z1, x1, y1 = corners[(k + 1) % 4]
        v0 = np.stack(np.broadcast_arrays(x0, y0, z0 - m)); v1 = np.stack(np.broadcast_arrays(x1, y1, z1 - m))
        cr = np.cross(v0, v1, axis=0)
        area += 0.5 * np.sqrt((cr ** 2).sum(axis=0)).sum()
    sdr = (area / (a.size * dx * dy) - 1) * 100
    return dict(Sdq=float(sdq), Sdr=float(sdr))


def acf_2d(z):
    """Normalised areal autocorrelation, zero lag at the centre, unbiased (overlap-normalised),
    computed with zero padding so lags do not wrap around."""
    ny, nx = z.shape
    zc = z - z.mean()
    F = np.fft.fft2(zc, s=(2 * ny, 2 * nx))
    a = np.real(np.fft.ifft2(np.abs(F) ** 2))
    ones = np.fft.fft2(np.ones_like(zc), s=(2 * ny, 2 * nx))
    n = np.real(np.fft.ifft2(np.abs(ones) ** 2))
    a = np.fft.fftshift(a / np.maximum(n, 1))
    a = a[ny // 2: ny // 2 + ny + 1, nx // 2: nx // 2 + nx + 1]     # lags −N/2 … +N/2
    return a / a[ny // 2, nx // 2]


def spatial_parameters(z, dx, dy, acf=None):
    """Sal (fastest decay of the ACF to 0.2), Str (Sal / slowest decay) and Std (texture direction)."""
    acf = acf_2d(z) if acf is None else acf
    cy, cx = (np.array(acf.shape) - 1) // 2
    rmax = min(cx * dx, cy * dy)
    rs = np.arange(0, rmax, min(dx, dy) / 2)
    lengths = []
    for ang in np.radians(np.arange(0, 180, 1.0)):
        px = cx + rs * math.cos(ang) / dx; py = cy + rs * math.sin(ang) / dy
        prof = ndi.map_coordinates(acf, [py, px], order=1)
        below = np.nonzero(prof < ACF_THRESHOLD)[0]
        if len(below) and below[0] > 0:
            k = below[0]
            r0, r1, a0, a1 = rs[k - 1], rs[k], prof[k - 1], prof[k]
            lengths.append(r0 + (a0 - ACF_THRESHOLD) * (r1 - r0) / (a0 - a1))
        else:
            lengths.append(np.inf)
    lengths = np.array(lengths)
    finite = np.isfinite(lengths)
    sal = float(lengths[finite].min()) if finite.any() else float("nan")
    if finite.all():
        str_, str_note = float(sal / lengths.max()), ""
    else:   # slowest direction never decays inside the image: Str is at most Sal / r_max
        str_ = float(sal / rmax) if finite.any() else float("nan")
        str_note = (f"the ACF does not fall to {ACF_THRESHOLD} in every direction inside the image; "
                    "Str is an upper bound (strongly anisotropic surface)")
    return dict(Sal=sal, Str=str_, Std=_std(z, dx, dy)), dict(acf=acf, str_note=str_note,
                                                               decay=lengths, angles=np.arange(0, 180, 1.0))


def _std(z, dx, dy):
    """Texture direction (°, 0–180, from the x axis): angle of the dominant lay, i.e. 90° from the
    direction of maximum spectral power."""
    ny, nx = z.shape
    P = np.abs(np.fft.fftshift(np.fft.fft2(z - z.mean()))) ** 2
    fy = np.fft.fftshift(np.fft.fftfreq(ny, dy)); fx = np.fft.fftshift(np.fft.fftfreq(nx, dx))
    FX, FY = np.meshgrid(fx, fy)
    r = np.hypot(FX, FY)
    m = r > 2 * max(fx[1] - fx[0], fy[1] - fy[0])
    th = (np.degrees(np.arctan2(FY, FX)) % 180)[m]
    hist, edges = np.histogram(th, bins=180, range=(0, 180), weights=P[m])
    hist = ndi.uniform_filter1d(hist, 3, mode="wrap")
    peak = (edges[np.argmax(hist)] + 0.5)
    return float((peak + 90) % 180)


# ===================================================== spectral / scaling ===
def psd_radial(z, dx, dy):
    """Radially averaged 2-D PSD (nm²·µm²), Hann window, normalised so that ∫∫PSD dfx dfy = Sq².
    Bin width = 1/L (the frequency resolution). Returns f (µm⁻¹) and PSD(f)."""
    ny, nx = z.shape
    w = np.outer(np.hanning(ny), np.hanning(nx))
    F = np.fft.fft2((z - z.mean()) * w)
    P2 = np.abs(F) ** 2 * dx * dy / (nx * ny * np.mean(w ** 2))
    fx = np.fft.fftfreq(nx, dx); fy = np.fft.fftfreq(ny, dy)
    fr = np.hypot(fx[None, :], fy[:, None])
    df = max(1 / (nx * dx), 1 / (ny * dy))
    fmax = min(0.5 / dx, 0.5 / dy)
    k = np.floor(fr / df + 0.5).astype(int)
    nb = int(fmax / df)
    sel = (k >= 1) & (k <= nb)
    s = np.bincount(k[sel], P2[sel], nb + 1); c = np.bincount(k[sel], None, nb + 1)
    good = c > 0; good[0] = False
    return np.arange(nb + 1)[good] * df, s[good] / c[good]


def fractal_from_psd(f, psd, dx, dy, fit=PSD_FIT):
    """Fit PSD ∝ f^slope in the given range (fractions of the Nyquist frequency).
    Self-affine 2-D surface: slope = −(2H + 2)  →  H = (−slope − 2)/2,  Df = 3 − H."""
    fn = min(0.5 / dx, 0.5 / dy)
    lo, hi = fit[0] * fn, fit[1] * fn
    m = (f >= lo) & (f <= hi) & (psd > 0)
    out = dict(f_lo=lo, f_hi=hi, n=int(m.sum()))
    if m.sum() < 5:
        out.update(slope=np.nan, intercept=np.nan, H=np.nan, Df=np.nan, r2=np.nan, ok=False,
                   note="too few frequencies in the fit range")
        return out
    lf, lp = np.log10(f[m]), np.log10(psd[m])          # equal weight per decade: log grid
    grid = np.linspace(lf.min(), lf.max(), min(40, int(m.sum())))
    res = stats.linregress(grid, np.interp(grid, lf, lp))
    H = (-res.slope - 2) / 2
    ok = 0 < H < 1
    out.update(slope=float(res.slope), intercept=float(res.intercept), H=float(H),
               Df=float(3 - H) if 0 < H < 1 else float("nan"),
               r2=float(res.rvalue ** 2), ok=bool(ok),
               note="" if ok else "H outside 0–1: the surface is not self-affine in this range; Df is not meaningful")
    return out


def hhcf(z, dx):
    """Height-height correlation G(r) = <[z(x+r) − z(x)]²> along the fast-scan (x) direction,
    roughness exponent α (fit G ∝ r^2α well below the saturation) and correlation length ξ
    where G(ξ) = 2Sq²(1 − 1/e)."""
    ny, nx = z.shape
    rs = np.unique(np.round(np.logspace(0, np.log10(nx // 2), 60)).astype(int))
    h = np.array([np.mean((z[:, r:] - z[:, :-r]) ** 2) for r in rs])
    r_um = rs * dx
    sq2 = 2 * np.mean((z - z.mean()) ** 2)
    target = sq2 * (1 - 1 / math.e)
    above = np.nonzero(h >= target)[0]
    if len(above) and above[0] > 0:
        k = above[0]
        xi = float(np.exp(np.interp(target, [h[k - 1], h[k]], np.log(r_um[[k - 1, k]]))))
    elif len(above):
        xi = float(r_um[0])
    else:
        xi = float("nan")
    # fit from 2 px (the first pixel is dominated by sampling) up to 30 % of the plateau
    m = (h < 0.3 * sq2) & (rs >= 2)
    m &= np.arange(len(rs)) < (above[0] if len(above) else len(rs))
    out = dict(r=r_um, h=h, plateau=sq2, xi=xi, n=int(m.sum()))
    if m.sum() >= 4:
        res = stats.linregress(np.log10(r_um[m]), np.log10(h[m]))
        out.update(alpha=float(res.slope / 2), A=float(10 ** res.intercept), r2=float(res.rvalue ** 2),
                   r_fit=(float(r_um[m][0]), float(r_um[m][-1])))
    else:
        out.update(alpha=float("nan"), A=float("nan"), r2=float("nan"), r_fit=(np.nan, np.nan))
    return out


# ================================================================ grains ===
def grains(z, dx, dy, threshold="otsu", min_px=MIN_GRAIN_PX, exclude_border=True, smooth_px=1.0):
    """Grain analysis: threshold mask, touching grains split by watershed on the distance map.
    threshold: 'otsu' or a number = height in % of the range (0 = lowest point, 100 = highest)."""
    from skimage.filters import threshold_otsu
    from skimage.segmentation import watershed
    from skimage.feature import peak_local_max
    from skimage.measure import regionprops
    zs = ndi.gaussian_filter(z, smooth_px) if smooth_px else z
    if threshold == "otsu":
        t = float(threshold_otsu(zs)); how = "Otsu"
    else:
        t = float(zs.min() + float(threshold) / 100 * (zs.max() - zs.min())); how = f"{float(threshold):g} % of range"
    mask = zs > t
    lab0, _ = ndi.label(mask)
    dist = ndi.distance_transform_edt(mask, sampling=(dy, dx))
    pk = peak_local_max(dist, min_distance=3, labels=lab0, exclude_border=False,
                        threshold_abs=1.5 * min(dx, dy))
    markers = np.zeros(z.shape, int)
    markers[tuple(pk.T)] = np.arange(1, len(pk) + 1)
    lab = watershed(-dist, markers, mask=mask)
    rest = mask & (lab == 0)
    if rest.any():
        r, _ = ndi.label(rest); lab[rest] = r[rest] + lab.max()
    border = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]).tolist()) - {0}
    px_area = dx * dy
    rows, n_border = [], 0
    for rp in regionprops(lab, intensity_image=z):
        if rp.area < min_px:
            continue
        if rp.label in border:
            n_border += 1
            if exclude_border:
                continue
        area = rp.area * px_area
        per = rp.perimeter * math.sqrt(dx * dy)
        rows.append(dict(label=rp.label, area_um2=area, d_eq_um=2 * math.sqrt(area / math.pi),
                         height_nm=float(rp.intensity_max - t), z_max_nm=float(rp.intensity_max),
                         circularity=float(min(1.0, 4 * math.pi * area / per ** 2)) if per > 0 else np.nan,
                         cx_um=rp.centroid[1] * dx, cy_um=rp.centroid[0] * dy))
    A = z.shape[0] * z.shape[1] * px_area
    n_in = len(rows) if exclude_border else len(rows) - n_border
    d = np.array([r["d_eq_um"] for r in rows])
    return dict(rows=rows, labels=lab, threshold_nm=t, threshold_how=how, count=len(rows),
                n_border=n_border, exclude_border=exclude_border, min_px=min_px,
                density_um2=(n_in + 0.5 * n_border) / A,     # grains cut by the edge count as half
                coverage=float(mask.mean()),
                d_mean=float(d.mean()) if len(d) else np.nan, d_median=float(np.median(d)) if len(d) else np.nan,
                d_std=float(d.std(ddof=1)) if len(d) > 1 else np.nan)


def bearing_curve(z, n=201):
    """Abbott–Firestone curve: material ratio (%) vs height (nm)."""
    zs = np.sort(z.ravel())[::-1]
    mr = np.linspace(0, 100, n)
    idx = np.clip((mr / 100 * (zs.size - 1)).astype(int), 0, zs.size - 1)
    return mr, zs[idx]


# ============================================================== analysis ===
DEFAULTS = dict(level="plane", align_rows=False, l_cutoff_um=0.0, s_cutoff_um=0.0,
                psd_fit=PSD_FIT, grains=True, grain_threshold="otsu", min_grain_px=MIN_GRAIN_PX,
                exclude_border=True)


def analyze(d, **opts):
    o = {**DEFAULTS, **opts}
    z, steps = preprocess(d, o["level"], o["align_rows"], o["l_cutoff_um"], o["s_cutoff_um"])
    res = dict(data=d, z=z, steps=steps, opts=o, warnings=[])
    res["height"] = height_parameters(z)
    res["hybrid"] = hybrid_parameters(z, d.dx, d.dy)
    sp, extra = spatial_parameters(z, d.dx, d.dy)
    res["spatial"], res["acf"] = sp, extra
    if extra["str_note"]:
        res["warnings"].append(extra["str_note"])
    f, p = psd_radial(z, d.dx, d.dy)
    res["psd"] = dict(f=f, psd=p, fit=fractal_from_psd(f, p, d.dx, d.dy, o["psd_fit"]))
    if res["psd"]["fit"]["note"]:
        res["warnings"].append("PSD: " + res["psd"]["fit"]["note"])
    res["hhcf"] = hhcf(z, d.dx)
    res["bearing"] = bearing_curve(z)
    res["grains"] = grains(z, d.dx, d.dy, o["grain_threshold"], o["min_grain_px"], o["exclude_border"]) \
        if o["grains"] else None
    if o["l_cutoff_um"]:
        res["warnings"].append(f"L-filter on: all parameters describe only wavelengths shorter than "
                               f"{o['l_cutoff_um']:g} µm. Compare samples only at the same cutoff.")
    g = res["grains"]
    if g and (res["height"]["Ssk"] < 0.3 or g["coverage"] > 0.6):
        res["warnings"].append("grain analysis: the surface does not look like separate grains on a flat base "
                               "(Ssk near 0 or below, or most of the area above the threshold); grain numbers may "
                               "not be meaningful. Switch the grain analysis off or set the threshold yourself.")
    if np.isnan(res["height"]["S10z"]):
        res["warnings"].append("S10z: fewer than 5 distinct peaks or pits")
    return res


def parameter_table(res):
    """Rows (symbol, value, unit, meaning) for screen, CSV and report."""
    h, y, s = res["height"], res["hybrid"], res["spatial"]
    fr, hh = res["psd"]["fit"], res["hhcf"]
    T = [("Sa", h["Sa"], "nm", "arithmetic mean height"),
         ("Sq", h["Sq"], "nm", "root-mean-square height"),
         ("Ssk", h["Ssk"], "", "skewness of the height distribution"),
         ("Sku", h["Sku"], "", "kurtosis of the height distribution (3 = Gaussian)"),
         ("Sp", h["Sp"], "nm", "maximum peak height"),
         ("Sv", h["Sv"], "nm", "maximum pit depth"),
         ("Sz", h["Sz"], "nm", "maximum height (Sp + Sv)"),
         ("S10z", h["S10z"], "nm", "ten-point height (5 peaks + 5 pits)"),
         ("Sdq", y["Sdq"], "", "root-mean-square gradient"),
         ("Sdr", y["Sdr"], "%", "developed interfacial area ratio"),
         ("Sal", s["Sal"], "µm", "autocorrelation length (ACF falls to 0.2)"),
         ("Str", (f"≤ {fmt(s['Str'])}" if res["acf"]["str_note"] and np.isfinite(s["Str"]) else s["Str"]), "",
          "texture aspect ratio (1 = isotropic)"),
         ("Std", s["Std"], "°", "texture direction"),
         ("H", fr["H"] if fr["ok"] else (f"({fmt(fr['H'])})" if np.isfinite(fr["H"]) else None), "",
          "Hurst exponent from the PSD slope" + ("" if fr["ok"] else "; not self-affine, see notes")),
         ("Df", fr["Df"], "", "fractal dimension (3 − H)"),
         ("α", hh["alpha"], "", "roughness exponent from the HHCF"),
         ("ξ", hh["xi"], "µm", "lateral correlation length (HHCF)")]
    g = res.get("grains")
    if g:
        T += [("N", g["count"], "", "grains measured (not cut by the image edge)"),
              ("ρ", g["density_um2"], "µm⁻²", "grain density"),
              ("d_eq", g["d_mean"], "µm", "mean equivalent diameter at the threshold"),
              ("coverage", g["coverage"] * 100, "%", "area above the grain threshold")]
    return T


def fmt(v):
    if v is None:
        return "—"
    if isinstance(v, str):
        return v
    if isinstance(v, (int, np.integer)):
        return f"{int(v):d}"
    if not np.isfinite(v):
        return "—"
    a = abs(v)
    if a == 0:
        return "0"
    if a >= 1000 or a < 0.01:
        return f"{v:.3g}"
    return f"{v:.4g}" if a < 100 else f"{v:.1f}"


def tables_csv(res):
    out = io.StringIO()
    out.write("parameter,value,unit,meaning\n")
    for sym, v, u, m in parameter_table(res):
        out.write(f"{sym},{'' if v is None else v},{u},{m}\n")
    g = res.get("grains")
    if g and g["rows"]:
        out.write("\ngrain,area_um2,d_eq_um,height_above_threshold_nm,circularity,x_um,y_um\n")
        for i, r in enumerate(g["rows"], 1):
            out.write(f"{i},{r['area_um2']:.5g},{r['d_eq_um']:.5g},{r['height_nm']:.4g},{r['circularity']:.3f},"
                      f"{r['cx_um']:.4g},{r['cy_um']:.4g}\n")
    return out.getvalue()


# ================================================================ figures ===
PHY = dict(ink="#05264B", indigo="#232762", deep="#1D3C70", steel="#4A73A6", sky="#6192C3",
           glow="#6CBADD", mist="#DCE7F2", haze="#EEF3F8", paper="#F7F9FB", white="#FFFFFF",
           slate="#4B5B6E", rule="#B9CADC", warm="#C8553D")
SITE_URL = "https://phy-lab.com"
TOOLS_URL = "https://phy-lab.com/category/assistant-tools/for-masters-students/"


def _cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("phy_afm", [PHY["ink"], PHY["deep"], PHY["steel"], PHY["glow"],
                                                         "#BFE3F2", PHY["white"]])


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5, width=0.5, labelsize=7)
    ax.grid(True, color=PHY["mist"], lw=0.5)
    ax.set_axisbelow(True)


def plot_map(ax, res, title=True, cbar=True):
    d, z = res["data"], res["z"]
    sx, sy = d.size
    lo, hi = np.percentile(z, [0.5, 99.5])
    im = ax.imshow(z, cmap=_cmap(), origin="lower", extent=[0, sx, 0, sy], vmin=lo, vmax=hi,
                   interpolation="nearest")
    ax.set_xlabel("x (µm)", fontsize=7.5); ax.set_ylabel("y (µm)", fontsize=7.5)
    ax.tick_params(length=2.5, width=0.5, labelsize=7)
    if title:
        ax.set_title("Height map (levelled)", fontsize=8, color=PHY["ink"], loc="left")
    if cbar:
        cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label("z (nm)", fontsize=7); cb.ax.tick_params(labelsize=6.5, length=2)
        cb.outline.set_linewidth(0.4)
    return im


def plot_3d(ax, res):
    from matplotlib.colors import Normalize
    d, z = res["data"], res["z"]
    step = max(1, max(z.shape) // 128)
    zz = z[::step, ::step]
    X, Y = np.meshgrid(np.arange(zz.shape[1]) * d.dx * step, np.arange(zz.shape[0]) * d.dy * step)
    lo, hi = np.percentile(z, [0.5, 99.5])
    cols = _cmap()(Normalize(lo, hi)(zz))
    ax.plot_surface(X, Y, zz, facecolors=cols, rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False,
                    rasterized=True)
    sx, sy = d.size
    ax.set_box_aspect((1, sy / sx, 0.35))
    ax.set_xlabel("x (µm)", fontsize=6.5, labelpad=-6); ax.set_ylabel("y (µm)", fontsize=6.5, labelpad=-6)
    ax.set_zlabel("z (nm)", fontsize=6.5, labelpad=-6)
    ax.tick_params(labelsize=5.5, pad=-2)
    from matplotlib.ticker import MaxNLocator
    ax.zaxis.set_major_locator(MaxNLocator(3))
    ax.view_init(elev=38, azim=-58)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor(PHY["white"]); a.pane.set_edgecolor(PHY["mist"])
    ax.set_title("3-D view (z exaggerated)", fontsize=8, color=PHY["ink"], loc="left")


def plot_hist(ax, res):
    z = res["z"]
    ax.hist(z.ravel(), bins=120, color=PHY["steel"], alpha=0.9, density=True)
    sq = res["height"]["Sq"]
    t = np.linspace(z.min(), z.max(), 300)
    ax.plot(t, np.exp(-t ** 2 / (2 * sq ** 2)) / (sq * math.sqrt(2 * math.pi)), color=PHY["ink"], lw=1,
            ls="--", label="Gaussian, same Sq")
    ax.set_xlabel("z (nm)", fontsize=7.5); ax.set_ylabel("probability density (1/nm)", fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False)
    ax.set_title("Height distribution", fontsize=8, color=PHY["ink"], loc="left"); _style(ax)


def plot_bearing(ax, res):
    mr, zb = res["bearing"]
    ax.plot(mr, zb, color=PHY["deep"], lw=1.4)
    ax.set_xlabel("material ratio (%)", fontsize=7.5); ax.set_ylabel("z (nm)", fontsize=7.5)
    ax.set_xlim(0, 100)
    ax.set_title("Bearing (Abbott–Firestone) curve", fontsize=8, color=PHY["ink"], loc="left"); _style(ax)


def plot_acf(ax, res):
    d, acf = res["data"], res["acf"]["acf"]
    cy, cx = (np.array(acf.shape) - 1) // 2
    ext = [-cx * d.dx, (acf.shape[1] - 1 - cx) * d.dx, -cy * d.dy, (acf.shape[0] - 1 - cy) * d.dy]
    ax.imshow(acf, cmap=_cmap(), origin="lower", extent=ext, vmin=-0.5, vmax=1)
    ax.contour(acf, levels=[ACF_THRESHOLD], colors=[PHY["warm"]], linewidths=0.9, origin="lower", extent=ext)
    sal = res["spatial"]["Sal"]
    if np.isfinite(sal):
        lim = min(ext[1], max(4 * sal, 0.15 * ext[1]))
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim * d.size[1] / d.size[0], lim * d.size[1] / d.size[0])
    ax.set_xlabel("τx (µm)", fontsize=7.5); ax.set_ylabel("τy (µm)", fontsize=7.5)
    ax.tick_params(length=2.5, width=0.5, labelsize=7)
    ax.set_title(f"Autocorrelation (red: ACF = {ACF_THRESHOLD})", fontsize=8, color=PHY["ink"], loc="left")


def plot_psd(ax, res):
    p, fit = res["psd"], res["psd"]["fit"]
    ax.loglog(p["f"], p["psd"], ".", ms=2.2, color=PHY["steel"], label="radial PSD")
    if np.isfinite(fit["slope"]):
        ff = np.array([fit["f_lo"], fit["f_hi"]])
        ax.loglog(ff, 10 ** fit["intercept"] * ff ** fit["slope"], color=PHY["warm"], lw=1.4,
                  label=f"fit: slope {fit['slope']:.2f} → H = {fit['H']:.2f}")
        ax.axvspan(fit["f_lo"], fit["f_hi"], color=PHY["haze"], zorder=0)
    ax.set_xlabel("spatial frequency f (µm⁻¹)", fontsize=7.5); ax.set_ylabel("PSD (nm²·µm²)", fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False, loc="lower left")
    ax.set_title("Power spectral density", fontsize=8, color=PHY["ink"], loc="left"); _style(ax)


def plot_hhcf(ax, res):
    hh = res["hhcf"]
    ax.loglog(hh["r"], hh["h"], "o", ms=2.4, color=PHY["steel"], label="G(r) along x")
    ax.axhline(hh["plateau"], color=PHY["slate"], lw=0.8, ls=":", label="2·Sq² (saturation)")
    if np.isfinite(hh["alpha"]):
        rr = np.array(hh["r_fit"])
        ax.loglog(rr, hh["A"] * rr ** (2 * hh["alpha"]), color=PHY["warm"], lw=1.4,
                  label=f"fit r^2α → α = {hh['alpha']:.2f}")
    if np.isfinite(hh["xi"]):
        ax.axvline(hh["xi"], color=PHY["deep"], lw=0.8, ls="--", label=f"ξ = {hh['xi']:.3g} µm")
    ax.set_xlabel("r (µm)", fontsize=7.5); ax.set_ylabel("G(r) (nm²)", fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    ax.set_title("Height–height correlation", fontsize=8, color=PHY["ink"], loc="left"); _style(ax)


def plot_grains(ax, res):
    from skimage.segmentation import find_boundaries
    g, d = res["grains"], res["data"]
    plot_map(ax, res, title=False, cbar=False)
    keep = np.isin(g["labels"], [r["label"] for r in g["rows"]])
    b = find_boundaries(np.where(keep, g["labels"], 0), mode="inner")
    ov = np.zeros(b.shape + (4,)); ov[b] = (1.0, 0.55, 0.2, 1.0)
    ax.imshow(ov, origin="lower", extent=[0, d.size[0], 0, d.size[1]], interpolation="nearest")
    ax.set_title(f"Grains ({g['count']} measured, threshold {g['threshold_how']})", fontsize=8,
                 color=PHY["ink"], loc="left")


def plot_grain_hist(ax, res):
    g = res["grains"]
    dd = [r["d_eq_um"] for r in g["rows"]]
    if dd:
        ax.hist(dd, bins=min(30, max(6, len(dd) // 3)), color=PHY["steel"])
        ax.axvline(g["d_mean"], color=PHY["warm"], lw=1.2, label=f"mean {g['d_mean']:.3g} µm")
        ax.legend(fontsize=6.5, frameon=False)
    ax.set_xlabel("equivalent diameter (µm)", fontsize=7.5); ax.set_ylabel("grains", fontsize=7.5)
    ax.set_title("Grain size distribution", fontsize=8, color=PHY["ink"], loc="left"); _style(ax)


def make_figure(res, fig=None):
    """Overview figure for the screen / PNG export."""
    import matplotlib.pyplot as plt
    fig = fig or plt.figure(figsize=(13, 8.2), dpi=110)
    gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.32)
    plot_map(fig.add_subplot(gs[0, 0]), res)
    plot_3d(fig.add_subplot(gs[0, 1], projection="3d"), res)
    plot_acf(fig.add_subplot(gs[0, 2]), res)
    plot_hist(fig.add_subplot(gs[1, 0]), res)
    plot_psd(fig.add_subplot(gs[1, 1]), res)
    plot_hhcf(fig.add_subplot(gs[1, 2]), res)
    fig.suptitle(f"{res['data'].name}  ·  Sq = {fmt(res['height']['Sq'])} nm  ·  Sa = {fmt(res['height']['Sa'])} nm",
                 fontsize=11, color=PHY["ink"], x=0.06, ha="left")
    return fig


# ============================================================= PDF report ===
def _brand_files():
    """(regular_ttf, bold_ttf, logo_png) or None. Colab: BRAND_ASSETS (base64) from the setup cell;
    locally: ./assets next to this file."""
    import base64
    g = globals()
    if "BRAND_ASSETS" in g:
        d = tempfile.mkdtemp(prefix="phylab_"); out = []
        for key, fn in (("tosh_regular", "ToshA-Regular.ttf"), ("tosh_bold", "ToshA-Bold.ttf"),
                        ("logo", "phy-lab-logo.png")):
            p = os.path.join(d, fn)
            with open(p, "wb") as f:
                f.write(base64.b64decode(g["BRAND_ASSETS"][key]))
            out.append(p)
        return tuple(out)
    here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in g else os.getcwd()
    a = os.path.join(here, "assets")
    cand = (os.path.join(a, "ToshA-Regular.ttf"), os.path.join(a, "ToshA-Bold.ttf"),
            os.path.join(a, "phy-lab-logo-720.png"))
    return cand if all(os.path.exists(c) for c in cand) else None


class _Page:
    W, H, M = 8.27, 11.69, 0.62          # A4 (inches) and side margin

    def __init__(self, pdf, fonts, logo, date):
        self.pdf, self.fonts, self.logo, self.date = pdf, fonts, logo, date
        self.pages, self.fig = [], None

    def fx(self, x): return x / self.W
    def fy(self, y): return 1 - y / self.H

    def new(self):
        import matplotlib.pyplot as plt
        if self.fig is not None:
            self.pages.append(self.fig)
        self.fig = plt.figure(figsize=(self.W, self.H))
        self.fig.patch.set_facecolor(PHY["white"])
        self._header()
        return self

    def text(self, x, y, s, size=9, color=None, weight="regular", ha="left", va="baseline", mono=False, url=None):
        kw = dict(fontsize=size, color=color or PHY["ink"], ha=ha, va=va)
        if mono:
            kw["family"] = "DejaVu Sans Mono"
        else:
            kw["fontproperties"] = self.fonts["bold" if weight == "bold" else "regular"]
        t = self.fig.text(self.fx(x), self.fy(y), s, **kw)
        if url:
            t.set_url(url)
        return t

    def rect(self, x, y, w, h, fc, ec="none", lw=0.6):
        from matplotlib.patches import Rectangle
        self.fig.add_artist(Rectangle((self.fx(x), self.fy(y + h)), w / self.W, h / self.H,
                                      transform=self.fig.transFigure, fc=fc, ec=ec, lw=lw))

    def hline(self, x0, x1, y, color=None, lw=0.6):
        from matplotlib.lines import Line2D
        self.fig.add_artist(Line2D([self.fx(x0), self.fx(x1)], [self.fy(y)] * 2,
                                   transform=self.fig.transFigure, color=color or PHY["rule"], lw=lw))

    def axes(self, x, y, w, h, **kw):
        return self.fig.add_axes([self.fx(x), self.fy(y + h), w / self.W, h / self.H], **kw)

    def _header(self):
        W, M = self.W, self.M
        self.rect(0, 0, W, 0.09, PHY["ink"])
        self.rect(M, 0.09, 1.6, 0.025, PHY["glow"])
        if self.logo is not None:
            h = 0.52; w = h * self.logo.shape[1] / self.logo.shape[0]
            ax = self.axes(W - M - w, 0.28, w, h); ax.imshow(self.logo); ax.axis("off")
        self.text(M, 0.47, "AFM SURFACE ANALYSIS REPORT", 8.5, PHY["steel"], "bold")
        self.text(M, 0.66, f"v{VERSION}  ·  {self.date}", 7.5, PHY["slate"], mono=True)
        self.hline(M, W - M, 0.98)
        self.y = 1.25

    def footer(self, i, n):
        W, M = self.W, self.M
        self.hline(M, W - M, self.H - 0.55)
        self.text(M, self.H - 0.36, "phy-lab.com", 8, PHY["steel"], "bold", url=SITE_URL)
        self.text(W / 2, self.H - 0.36, f"Phy-Lab AFM Surface Analyzer v{VERSION}", 7, PHY["slate"], ha="center")
        self.text(W - M, self.H - 0.36, f"Page {i} of {n}", 8, PHY["slate"], ha="right")

    def need(self, h):
        if self.y + h > self.H - 0.8:
            self.new()

    def section(self, num, title, keep=0.0, gap=0.0):
        self.need(0.6 + keep)
        self.y += 0.18
        self.text(self.M, self.y + 0.2, f"{num}", 15, PHY["glow"], "bold")
        self.text(self.M + 0.34, self.y + 0.2, title, 13, PHY["ink"], "bold")
        self.y += 0.42 + gap

    def paragraph(self, s, size=8.6, color=None, width=118, lh=0.18, indent=0.0):
        import textwrap
        for line in textwrap.wrap(s, width) or [""]:
            self.need(lh)
            self.text(self.M + indent, self.y + 0.12, line, size, color or PHY["slate"])
            self.y += lh

    def close(self):
        import matplotlib.pyplot as plt
        if self.fig is not None:
            self.pages.append(self.fig); self.fig = None
        n = len(self.pages)
        for i, f in enumerate(self.pages, 1):
            self.fig = f; self.footer(i, n); self.pdf.savefig(f)
        for f in self.pages:
            plt.close(f)


_GUIDE = [
    ("Sa, Sq", "average size of the height deviations. Sq is the standard deviation of z; Sa ≈ 0.8·Sq for "
               "Gaussian surfaces."),
    ("Ssk", "sign of the asymmetry: > 0 means sharp peaks on a flat base (grains, particles); < 0 means a "
            "plateau with pits or scratches."),
    ("Sku", "3 for a Gaussian surface; > 3 means few extreme peaks or pits, < 3 a bumpy, rounded surface."),
    ("Sp, Sv, Sz", "single extreme points, sensitive to dust and spikes. S10z averages 5 peaks and 5 pits "
                   "and is more robust."),
    ("Sdq, Sdr", "steepness and extra surface area. They grow with resolution: compare samples scanned with "
                 "the same pixel size."),
    ("Sal, Str, Std", "lateral scale of the features, isotropy (Str near 1 = same in all directions, near 0 = "
                      "lay or scratches) and the angle of that lay."),
    ("H, Df", "scaling of roughness with wavelength from the PSD; meaningful only when the fit is a straight "
              "line (self-affine surface) and 0 < H < 1."),
    ("α, ξ", "the same scaling seen in real space (HHCF) and the distance above which heights become "
             "uncorrelated. α is biased toward 0.5 on finite images; H from the PSD is the primary value."),
]


def build_pdf_report(path, results, lang="en"):
    """Branded A4 PDF. results: list of analyze() outputs (one or more files). lang: 'en' or 'ar' (right-to-left)."""
    if lang == "ar":
        return _build_pdf_report_ar(path, results if isinstance(results, list) else [results])
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.font_manager import FontProperties
    from matplotlib.backends.backend_pdf import PdfPages

    if isinstance(results, dict):
        results = [results]
    brand = _brand_files()
    if brand:
        for p in brand[:2]:
            font_manager.fontManager.addfont(p)
        fam = FontProperties(fname=brand[0]).get_name()
        reg = FontProperties(family=[fam, "DejaVu Sans"], weight="regular")
        bold = FontProperties(family=[fam, "DejaVu Sans"], weight="bold")
        logo = plt.imread(brand[2])
    else:
        reg = FontProperties(family="DejaVu Sans"); bold = FontProperties(family="DejaVu Sans", weight="bold")
        logo = None
    rc = {"axes.edgecolor": PHY["rule"], "axes.labelcolor": PHY["ink"], "xtick.color": PHY["slate"],
          "ytick.color": PHY["slate"], "axes.linewidth": 0.6, "font.size": 7.5, "pdf.fonttype": 42,
          "font.family": "DejaVu Sans"}

    with matplotlib.rc_context(rc), PdfPages(path, metadata={
            "Title": "AFM Surface Analysis Report", "Author": "Phy-Lab AFM Surface Analyzer",
            "Subject": "phy-lab.com", "Creator": f"Phy-Lab AFM Surface Analyzer v{VERSION}"}) as pdf:
        P = _Page(pdf, dict(regular=reg, bold=bold), logo, datetime.date.today().isoformat()).new()
        W, M = P.W, P.M
        CW = W - 2 * M

        P.text(M, P.y + 0.3, "AFM Surface Analysis Report", 19, PHY["ink"], "bold")
        P.text(M, P.y + 0.6, "Areal roughness parameters (ISO 25178-2), spectral and scaling analysis, grains",
               9.5, PHY["slate"])
        P.y += 0.85

        sec = 1
        if len(results) > 1:                                   # ---- comparison
            P.section(sec, "Comparison of samples"); sec += 1
            keys = ["Sa", "Sq", "Ssk", "Sku", "Sdq", "Sdr", "Sal", "H"]
            units = dict(Sa="nm", Sq="nm", Sdr="%", Sal="µm")
            colx = [M] + [M + 1.65 + i * (CW - 1.65) / len(keys) for i in range(len(keys))]
            P.rect(M, P.y, CW, 0.3, PHY["ink"])
            P.text(M + 0.08, P.y + 0.2, "Sample", 8, PHY["white"], "bold")
            for k, x in zip(keys, colx[1:]):
                P.text(x, P.y + 0.2, k + (f" ({units[k]})" if k in units else ""), 7.6, PHY["white"], "bold")
            P.y += 0.3
            for i, r in enumerate(results):
                P.need(0.26)
                if i % 2 == 0:
                    P.rect(M, P.y, CW, 0.26, PHY["haze"])
                vals = {**r["height"], **r["hybrid"], **r["spatial"],
                        "H": r["psd"]["fit"]["H"] if r["psd"]["fit"]["ok"] else None}
                nm = r["data"].name
                P.text(M + 0.08, P.y + 0.18, nm if len(nm) <= 22 else nm[:20] + "…", 7.6, PHY["ink"], "bold")
                for k, x in zip(keys, colx[1:]):
                    P.text(x, P.y + 0.18, fmt(vals[k]), 7.0, PHY["ink"], mono=True)
                P.y += 0.26
            P.y += 0.15
            allc = [c for r in results for c in comparison_rows(r)]
            if allc:
                P.text(M, P.y + 0.14, "Tool results against published values", 8.6, PHY["ink"], "bold"); P.y += 0.26
                _cmp_table(P, allc, with_sample=True)
                P.paragraph(_VERDICT_KEY[0], size=7.8)
                P.y += 0.12
            srcs = [(r["data"].name, r["data"].source) for r in results if r["data"].source]
            if srcs:
                P.text(M, P.y + 0.14, "Sample sources", 8.6, PHY["ink"], "bold"); P.y += 0.24
                for nm, sr in srcs:
                    P.paragraph(f"{nm}:  {sr}", width=112, indent=0.08)
                P.y += 0.1
            P.paragraph("Compare samples only when they were scanned with the same scan size and pixel size and "
                        "processed with the same levelling and filters: Sdq, Sdr, Sal and the spectral values "
                        "depend on both.")

        for r in results:
            d = r["data"]
            if r is not results[0] or len(results) > 1:
                P.new()
                sec = 1                                   # each sample is its own chapter
            sx, sy = d.size
            cells = [("File", d.name), ("Scan size", f"{sx:.4g} × {sy:.4g} µm"),
                     ("Pixels · step", f"{d.nx}×{d.ny} · {d.dx * 1000:.3g} nm"), ("Channel", d.channel)]
            cw = CW / 4
            P.rect(M, P.y, CW, 0.62, PHY["haze"])
            for k, (lab, val) in enumerate(cells):
                x = M + k * cw + 0.12
                P.text(x, P.y + 0.22, lab, 7.5, PHY["slate"])
                P.text(x, P.y + 0.47, val if len(val) <= 21 else val[:19] + "…", 8.5, PHY["ink"], "bold")
                if k:
                    P.rect(M + k * cw, P.y + 0.1, 0.008, 0.42, PHY["rule"])
            P.y += 0.85
            if d.source:
                P.text(M, P.y + 0.06, "Source", 8.6, PHY["ink"], "bold"); P.y += 0.14
                P.paragraph(d.source, width=112)
                P.y += 0.12

            P.section(sec, "Data and processing"); sec += 1
            for s in d.notes + r["steps"]:
                P.paragraph("•  " + s)
            for w in r["warnings"]:
                P.paragraph("!  " + w, color=PHY["warm"])
            P.y += 0.05

            cr = comparison_rows(r)
            if cr:
                P.section(sec, "Comparison with published results", keep=0.4 + 0.27 * len(cr)); sec += 1
                _cmp_table(P, cr)
                for c in cr:
                    if c["note"]:
                        P.paragraph(f"•  {c['label']}: {c['note']}")
                P.y += 0.04
                P.paragraph(_VERDICT_KEY[0], size=7.8)
                P.y += 0.05

            P.section(sec, "Topography", keep=3.0, gap=0.12); sec += 1
            h = 2.85
            plot_map(P.axes(M + 0.45, P.y, 2.9, h), r)
            plot_3d(P.axes(M + 3.75, P.y - 0.1, 3.3, h + 0.2, projection="3d"), r)
            P.y += h + 0.35

            P.section(sec, "ISO 25178 parameters", keep=1.0); sec += 1
            rows = parameter_table(r)
            cols = (M + 0.08, M + 1.0, M + 2.15, M + 2.75)
            P.rect(M, P.y, CW, 0.28, PHY["ink"])
            for x, t in zip(cols, ("Parameter", "Value", "Unit", "Meaning")):
                P.text(x, P.y + 0.19, t, 8, PHY["white"], "bold")
            P.y += 0.28
            for i, (sym, v, u, mean) in enumerate(rows):
                P.need(0.235)
                if i % 2 == 0:
                    P.rect(M, P.y, CW, 0.235, PHY["haze"])
                P.text(cols[0], P.y + 0.165, sym, 8.2, PHY["ink"], "bold")
                P.text(cols[1], P.y + 0.165, fmt(v), 8.2, PHY["ink"], mono=True)
                P.text(cols[2], P.y + 0.165, u, 8.2, PHY["slate"])
                P.text(cols[3], P.y + 0.165, mean, 8.2, PHY["slate"])
                P.y += 0.235
            P.y += 0.1

            P.section(sec, "Height distribution", keep=2.4, gap=0.12); sec += 1
            hh = 2.2
            plot_hist(P.axes(M + 0.45, P.y, 2.95, hh), r)
            plot_bearing(P.axes(M + 4.0, P.y, 2.95, hh), r)
            P.y += hh + 0.45

            P.section(sec, "Spatial structure: autocorrelation", keep=2.6, gap=0.12); sec += 1
            plot_acf(P.axes(M + 0.45, P.y, 2.6, 2.4), r)
            sp = r["spatial"]
            tx = M + 3.6; ty = P.y + 0.25
            for lab, val in (("Sal", f"{fmt(sp['Sal'])} µm"), ("Str", fmt(sp["Str"])),
                             ("Std", f"{fmt(sp['Std'])}°")):
                P.text(tx, ty, lab, 9, PHY["ink"], "bold"); P.text(tx + 0.6, ty, val, 9, PHY["ink"], mono=True)
                ty += 0.3
            Pyy = P.y; P.y = ty + 0.05
            import textwrap
            for s in textwrap.wrap("Sal is the shortest distance at which the autocorrelation falls to 0.2: the "
                                   "typical lateral size of the features. Str compares the fastest and the slowest "
                                   "decay: 1 for an isotropic surface, near 0 for a surface with a lay (polishing "
                                   "marks, grating). Std is the angle of that lay, measured from the x axis.", 62):
                P.text(tx, P.y, s, 8, PHY["slate"]); P.y += 0.18
            P.y = max(P.y, Pyy + 2.4) + 0.4

            P.section(sec, "Spectral and scaling analysis", keep=2.5, gap=0.12); sec += 1
            plot_psd(P.axes(M + 0.45, P.y, 2.95, 2.25), r)
            plot_hhcf(P.axes(M + 4.0, P.y, 2.95, 2.25), r)
            P.y += 2.25 + 0.5
            fr, hc = r["psd"]["fit"], r["hhcf"]
            P.paragraph(f"PSD fit {fr['f_lo']:.3g}–{fr['f_hi']:.3g} µm⁻¹ (wavelengths {1 / fr['f_hi']:.3g}–"
                        f"{1 / fr['f_lo']:.3g} µm): slope {fmt(fr['slope'])}, R² = {fmt(fr['r2'])}, "
                        f"H = {fmt(fr['H'])}, Df = {fmt(fr['Df'])}. For a self-affine surface the 2-D PSD falls "
                        "as f^−(2H+2), so H = (−slope − 2)/2 and Df = 3 − H.")
            P.paragraph(f"HHCF along the fast-scan direction: α = {fmt(hc['alpha'])} from r = "
                        f"{fmt(hc['r_fit'][0])}–{fmt(hc['r_fit'][1])} µm, correlation length ξ = {fmt(hc['xi'])} µm "
                        "(where G(r) reaches 2Sq²(1 − 1/e)).")

            g = r.get("grains")
            if g:
                P.section(sec, "Grain analysis", keep=3.0, gap=0.12); sec += 1
                plot_grains(P.axes(M + 0.45, P.y, 2.9, 2.9), r)
                plot_grain_hist(P.axes(M + 4.0, P.y + 0.1, 2.95, 2.3), r)
                P.y += 2.9 + 0.45
                P.paragraph(f"Threshold {g['threshold_how']} at z = {g['threshold_nm']:.3g} nm; touching grains split "
                            f"by watershed; grains under {g['min_px']} px ignored. {g['count']} grains measured"
                            + (f", {g['n_border']} cut by the image edge excluded from sizes and counted as half "
                               "in the density" if g["exclude_border"] else "") +
                            f". Density {fmt(g['density_um2'])} µm⁻², mean equivalent diameter "
                            f"{fmt(g['d_mean'])} ± {fmt(g['d_std'])} µm (median {fmt(g['d_median'])}), coverage "
                            f"{g['coverage'] * 100:.1f} %. The diameter is measured at the threshold height: "
                            "a lower threshold gives larger grains.")

        P.need(3.0) if len(results) == 1 else P.new()
        P.section("i", "How to read the parameters", keep=1.2)
        for sym, s in _GUIDE:
            P.need(0.4)
            P.text(M, P.y + 0.12, sym, 8.4, PHY["ink"], "bold")
            import textwrap
            for i, line in enumerate(textwrap.wrap(s, 100)):
                P.need(0.18)
                P.text(M + 1.15, P.y + 0.12, line, 8.4, PHY["slate"]); P.y += 0.18
            P.y += 0.06
        P.y += 0.15
        P.need(0.5)
        P.text(M, P.y + 0.12, "More research tools:", 8.4, PHY["slate"])
        P.text(M + 1.35, P.y + 0.12, "phy-lab.com", 8.4, PHY["steel"], "bold", url=TOOLS_URL)
        P.close()
    return path


# ========================================================= Arabic report ===
_AR_CHARS = re.compile(r"[؀-ۿ]")


def _has_ar(s):
    return bool(_AR_CHARS.search(s or ""))


def _native_shaping():
    import matplotlib
    major, minor = (int(v) for v in matplotlib.__version__.split(".")[:2])
    return (major, minor) >= (3, 11)          # matplotlib ≥ 3.11 shapes Arabic and applies bidi itself


def _ar(s):
    """Arabic for matplotlib: native on ≥ 3.11, otherwise reshape + bidi (arabic-reshaper, python-bidi).
    Keep formulas out of Arabic sentences: mixed runs reorder badly. Values go on their own LTR line."""
    if not _has_ar(s):
        return s
    if _native_shaping():
        return "‏" + s          # RLM: right-to-left base direction even when the line starts with Latin
    try:
        import arabic_reshaper
        from bidi.algorithm import get_display
    except ImportError:
        return s
    return get_display(arabic_reshaper.reshape(s), base_dir="R")


_LEVEL_AR = dict(plane="مستوى من الدرجة الأولى", poly2="سطح من الدرجة الثانية", none="دون تسوية")

_NOTE_AR = [
    (r"scan size set by user: (.+)", "طول المسح كما أدخله المستخدم", r"\1"),
    (r"scan size from header: (.+)", "طول المسح من ترويسة الملف", r"\1"),
    (r"z unit '(.+)' ignored: binary files carry their own unit",
     "أُهملت وحدة الارتفاع المدخلة لأن الملف الثنائي يحمل وحدته", r"\1"),
    (r"(\d+) invalid pixels replaced by the mean height", "بكسلات غير صالحة استُبدل بها متوسط الارتفاع", r"\1"),
    (r"ASCII height matrix (\S+)", "مصفوفة ارتفاعات نصية", r"\1"),
    (r"z unit: (\S+) \(set by user\)", "وحدة الارتفاع كما أدخلها المستخدم", r"\1"),
    (r"z unit: (\S+) \(from header\)", "وحدة الارتفاع من ترويسة الملف", r"\1"),
    (r"z unit: m \(same as lateral\)", "وحدة الارتفاع مثل الوحدة الأفقية", "m"),
    (r"z unit: (\S+)", "وحدة الارتفاع", r"\1"),
    (r"z unit guessed: (\S+) .*", "وحدة الارتفاع مستنتجة من مدى القيم، فغيّرها إن لم تكن صحيحة", r"\1"),
    (r"z unit assumed: nm.*", "وحدة الارتفاع مفترضة، فغيّرها إن لم تكن صحيحة", "nm"),
    (r"XYZ file (\S+), lateral unit guessed: (.+)", "ملف XYZ، والوحدة الأفقية مستنتجة", r"\1 · \2"),
    (r"Gwyddion file, channel '(.+)' \((\d+) channel\(s\) in file\)",
     "ملف Gwyddion: القناة المقروءة وعدد القنوات", r"\1 · \2"),
    (r"Bruker file, channel '(.+)', z unit '(.+)', scan (.+)",
     "ملف Bruker: القناة ووحدة الارتفاع وطول المسح", r"\1 · \2 · \3"),
    (r"SDF file \((.+)\), (\S+) points, step (.+), z step (.+)",
     "ملف SDF: الصانع والنقاط والخطوة الأفقية وخطوة الارتفاع", r"\1 · \2 · \3 · \4"),
    (r"S-filter \(Gaussian low-pass\) λs = (.+)", "مرشح S غاوسي يحذف الضجيج الأقصر من طول القطع", r"λs = \1"),
    (r"L-filter \(Gaussian, removes waviness\) λc = (.+)", "مرشح L غاوسي يحذف التموج الأطول من طول القطع",
     r"λc = \1"),
    (r"no filter \(raw primary surface after levelling\)", "دون مرشح: السطح الأولي بعد التسوية", ""),
    (r"the ACF does not fall to .*",
     "قيمة Str حد أعلى: دالة الارتباط الذاتي لا تنزل إلى العتبة في كل الاتجاهات داخل الصورة، فالسطح شديد الاتجاهية",
     ""),
    (r"PSD: too few frequencies in the fit range", "الطيف: الترددات في مدى الملاءمة أقل من اللازم", ""),
    (r"PSD: H outside 0–1.*",
     "الطيف: أس هيرست خارج المدى من الصفر إلى الواحد، فالسطح ليس ذاتي التشابه في هذا المدى ولا معنى للبعد الكسوري",
     ""),
    (r"L-filter on: .*? than (\S+) µm.*",
     "المرشح L مفعّل: المعاملات كلها تصف الأطوال الموجية الأقصر من طول القطع فقط، فلا تقارن إلا عينات بالقطع نفسه",
     r"λc = \1 µm"),
    (r"grain analysis: .*",
     "تحليل الحبيبات: السطح لا يبدو حبيبات منفصلة على قاعدة مستوية، فقد لا يكون لأرقام الحبيبات معنى. "
     "أوقف التحليل أو حدّد العتبة بنفسك", ""),
    (r"S10z: .*", "قيمة S10z غير متاحة: القمم أو الأودية المميزة أقل من خمس", ""),
]


def _note_ar(s):
    """English note/step/warning → (Arabic sentence without formulas, LTR value or '')."""
    m = re.fullmatch(r"levelling: (\w+)( \+ row alignment \(median\))?", s)
    if m:
        return ("التسوية: " + _LEVEL_AR.get(m.group(1), m.group(1))
                + ("، مع محاذاة الأسطر بالوسيط" if m.group(2) else "")), ""
    for pat, ar, val in _NOTE_AR:
        m = re.fullmatch(pat, s)
        if m:
            return ar, (m.expand(val) if val else "")
    return "", s


_MEAN_AR = dict(
    Sa="متوسط القيمة المطلقة للارتفاع", Sq="الجذر التربيعي لمتوسط مربع الارتفاع",
    Ssk="التواء توزيع الارتفاعات", Sku="تفلطح توزيع الارتفاعات، وقيمته 3 للسطح الغاوسي",
    Sp="ارتفاع أعلى قمة", Sv="عمق أعمق وادٍ", Sz="أقصى ارتفاع: أعلى قمة مع أعمق وادٍ",
    S10z="ارتفاع النقاط العشر: خمس قمم وخمسة أودية", Sdq="الجذر التربيعي لمتوسط مربع الميل",
    Sdr="نسبة المساحة الإضافية للسطح", Sal="طول الارتباط الذاتي عند العتبة 0.2",
    Str="نسبة تجانس النسيج، وتساوي 1 للسطح المتماثل", Std="اتجاه النسيج", H="أس هيرست من ميل الطيف",
    Df="البعد الكسوري", **{"α": "أس الخشونة من دالة الارتباط ارتفاع–ارتفاع", "ξ": "طول الارتباط الجانبي",
                           "N": "الحبيبات المقيسة غير المقطوعة بحافة الصورة", "ρ": "كثافة الحبيبات",
                           "d_eq": "متوسط القطر المكافئ عند العتبة", "coverage": "المساحة فوق عتبة الحبيبات"})

_GUIDE_AR = [
    ("Sa, Sq", "متوسط حجم انحرافات الارتفاع. Sq هو الانحراف المعياري للارتفاع، و Sa نحو 0.8 من Sq للسطح الغاوسي."),
    ("Ssk", "إشارة عدم التماثل: الموجبة تعني قممًا حادة على قاعدة مستوية مثل الحبيبات، والسالبة تعني هضبة فيها "
            "حفر أو خدوش."),
    ("Sku", "قيمته 3 للسطح الغاوسي. الأكبر منها يعني قممًا أو حفرًا متطرفة قليلة، والأصغر يعني سطحًا متموجًا "
            "مستدير النتوءات."),
    ("Sp, Sv, Sz", "نقاط متطرفة مفردة تتأثر بالغبار والنتوءات الشاذة. أما S10z فمتوسط خمس قمم وخمسة أودية، "
                   "فهو أثبت."),
    ("Sdq, Sdr", "حدة الميل والمساحة الإضافية للسطح. تكبران كلما صغر البكسل، فلا تقارن إلا عينات مقيسة بحجم "
                 "البكسل نفسه."),
    ("Sal, Str, Std", "الحجم الجانبي المعتاد للمعالم، وتماثل السطح في كل الاتجاهات: القريب من 1 متماثل، والقريب "
                      "من الصفر فيه خطوط أو خدوش. ثم زاوية تلك الخطوط."),
    ("H, Df", "كيف تتغير الخشونة مع الطول الموجي، من ميل الطيف. لهما معنى فقط إذا كانت الملاءمة خطًا مستقيمًا "
              "وكان أس هيرست بين الصفر والواحد."),
    ("α, ξ", "التدرج نفسه في الفضاء الحقيقي من دالة الارتباط ارتفاع–ارتفاع، والمسافة التي تفقد بعدها الارتفاعات "
             "ارتباطها. تميل α نحو 0.5 في الصور المحدودة، فالقيمة المرجعية هي أس هيرست من الطيف."),
]

_PLOT_AR = {
    "Height map (levelled)": "خريطة الارتفاع بعد التسوية",
    "3-D view (z exaggerated)": "منظر ثلاثي الأبعاد، والارتفاع مكبَّر",
    "Height distribution": "توزيع الارتفاعات",
    "Bearing (Abbott–Firestone) curve": "منحنى نسبة المادة",
    "Power spectral density": "كثافة القدرة الطيفية",
    "Height–height correlation": "دالة الارتباط ارتفاع–ارتفاع",
    "Grain size distribution": "توزيع أقطار الحبيبات",
    "probability density (1/nm)": "كثافة الاحتمال لكل نانومتر",
    "material ratio (%)": "نسبة المادة (%)",
    "spatial frequency f (µm⁻¹)": "التردد المكاني لكل ميكرومتر",
    "equivalent diameter (µm)": "القطر المكافئ بالميكرومتر",
    "grains": "عدد الحبيبات",
    "Gaussian, same Sq": "توزيع غاوسي بالقيمة Sq نفسها",
    "radial PSD": "الطيف الشعاعي",
    "G(r) along x": "G(r)",
    "2·Sq² (saturation)": "2·Sq²",
}


def _plot_ar(ax, fp):
    """Translate the texts of one report plot to Arabic (titles go to the right)."""
    def new_text(s):
        if s.startswith("Autocorrelation"):
            return "دالة الارتباط الذاتي، والخط الأحمر عند العتبة"
        if s.startswith("Grains ("):
            return "الحبيبات المقيسة"
        if s.startswith("mean "):
            return "⟨d⟩ = " + s[5:]
        if s.startswith("fit: "):
            return s[5:]
        if s.startswith("fit r^2α"):
            return s[4:]
        return _PLOT_AR.get(s, s)

    def apply(t):
        s = t.get_text(); n = new_text(s)
        if n != s:
            size = t.get_fontsize(); t.set_text(_ar(n))
            if _has_ar(n):
                t.set_fontproperties(fp); t.set_fontsize(size)

    left = ax._left_title
    title = left.get_text()
    if title:
        n = new_text(title)
        left.set_text("")
        ax.set_title(_ar(n), loc="right", fontsize=8.5, color=PHY["ink"], fontproperties=fp)
    apply(ax.xaxis.label); apply(ax.yaxis.label)
    leg = ax.get_legend()
    if leg:
        for t in leg.get_texts():
            apply(t)


class _PageAr(_Page):
    """Right-to-left page: Arabic text right-aligned, values and formulas on their own LTR runs."""

    @property
    def R(self): return self.W - self.M

    def text(self, x, y, s, size=9, color=None, weight="regular", ha="right", va="baseline", mono=False, url=None):
        return super().text(x, y, _ar(s), size, color, weight, ha, va, mono, url)

    def _header(self):
        W, M = self.W, self.M
        self.rect(0, 0, W, 0.09, PHY["ink"])
        self.rect(W - M - 1.6, 0.09, 1.6, 0.025, PHY["glow"])
        if self.logo is not None:
            h = 0.52; w = h * self.logo.shape[1] / self.logo.shape[0]
            ax = self.axes(W - M - w, 0.28, w, h); ax.imshow(self.logo); ax.axis("off")
        self.text(M, 0.47, "تقرير تحليل صور مجهر القوة الذرية", 9, PHY["steel"], "bold", ha="left")
        self.text(M, 0.68, f"v{VERSION}  ·  {self.date}", 7.5, PHY["slate"], ha="left", mono=True)
        self.hline(M, W - M, 0.98)
        self.y = 1.25

    def footer(self, i, n):
        W, M = self.W, self.M
        self.hline(M, W - M, self.H - 0.55)
        self.text(M, self.H - 0.36, "phy-lab.com", 8, PHY["steel"], "bold", ha="left", url=SITE_URL)
        self.text(W / 2, self.H - 0.36, f"Phy-Lab AFM Surface Analyzer v{VERSION}", 7, PHY["slate"], ha="center")
        self.text(W - M, self.H - 0.36, f"صفحة {i} من {n}", 8, PHY["slate"], ha="right")

    def section(self, num, title, keep=0.0, gap=0.0):
        self.need(0.6 + keep)
        self.y += 0.18
        self.text(self.R, self.y + 0.2, f"{num}", 15, PHY["glow"], "bold")
        self.text(self.R - 0.34, self.y + 0.2, title, 13, PHY["ink"], "bold")
        self.y += 0.42 + gap

    def paragraph(self, s, size=8.8, color=None, width=112, lh=0.2, indent=0.0):
        import textwrap
        if not _has_ar(s):                                   # an English paragraph stays left-to-right
            for line in textwrap.wrap(s, int(width * 1.04)) or [""]:
                self.need(lh)
                self.text(self.M + indent, self.y + 0.13, line, size - 0.3, color or PHY["slate"], ha="left")
                self.y += lh
            return
        for line in textwrap.wrap(s, width) or [""]:
            self.need(lh)
            self.text(self.R - indent, self.y + 0.13, line, size, color or PHY["slate"])
            self.y += lh

    def ltr(self, s, size=8.4, color=None, indent=0.0, lh=0.21):
        """A formula or values line, left-to-right, aligned to the right margin."""
        self.need(lh)
        self.text(self.R - indent, self.y + 0.14, s, size, color or PHY["ink"], mono=True)
        self.y += lh

    def kv(self, label, value, size=8.6, color=None, lh=0.21, shade=False):
        """Arabic label at the right, LTR value at the left of the same line."""
        self.need(lh)
        if shade:
            self.rect(self.M, self.y, self.W - 2 * self.M, lh, PHY["haze"])
        self.text(self.R - 0.08, self.y + 0.145, label, size, color or PHY["slate"])
        if value:
            self.text(self.M + 0.08, self.y + 0.145, value, size - 0.4, PHY["ink"], ha="left", mono=True)
        self.y += lh


def _report_fonts():
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.font_manager import FontProperties
    brand = _brand_files()
    if brand:
        for p in brand[:2]:
            font_manager.fontManager.addfont(p)
        fam = FontProperties(fname=brand[0]).get_name()
        reg = FontProperties(family=[fam, "DejaVu Sans"], weight="regular")
        bold = FontProperties(family=[fam, "DejaVu Sans"], weight="bold")
        return reg, bold, plt.imread(brand[2])
    return FontProperties(family="DejaVu Sans"), FontProperties(family="DejaVu Sans", weight="bold"), None


def _build_pdf_report_ar(path, results):
    """Arabic (right-to-left) version of the report: same pages and values as the English one."""
    import textwrap
    import matplotlib
    from matplotlib.backends.backend_pdf import PdfPages

    reg, bold, logo = _report_fonts()
    rc = {"axes.edgecolor": PHY["rule"], "axes.labelcolor": PHY["ink"], "xtick.color": PHY["slate"],
          "ytick.color": PHY["slate"], "axes.linewidth": 0.6, "font.size": 7.5, "pdf.fonttype": 42,
          "font.family": "DejaVu Sans"}
    with matplotlib.rc_context(rc), PdfPages(path, metadata={
            "Title": "AFM Surface Analysis Report (Arabic)", "Author": "Phy-Lab AFM Surface Analyzer",
            "Subject": "phy-lab.com", "Creator": f"Phy-Lab AFM Surface Analyzer v{VERSION}"}) as pdf:
        P = _PageAr(pdf, dict(regular=reg, bold=bold), logo, datetime.date.today().isoformat()).new()
        W, M, R = P.W, P.M, P.R
        CW = W - 2 * M

        P.text(R, P.y + 0.32, "تقرير تحليل سطح بمجهر القوة الذرية", 19, PHY["ink"], "bold")
        P.text(R, P.y + 0.66, "معاملات الخشونة المساحية والتحليل الطيفي والتدرجي والحبيبات", 9.5, PHY["slate"])
        P.text(M, P.y + 0.66, "ISO 25178-2", 9, PHY["slate"], ha="left", mono=True)
        P.y += 0.95

        sec = 1
        if len(results) > 1:                                   # ---- comparison
            P.section(sec, "مقارنة العينات"); sec += 1
            keys = ["Sa", "Sq", "Ssk", "Sku", "Sdq", "Sdr", "Sal", "H"]
            units = dict(Sa="nm", Sq="nm", Sdr="%", Sal="µm")
            namew = 1.65
            step = (CW - namew) / len(keys)
            colx = [R - namew - i * step for i in range(len(keys))]      # right edge of each value column
            P.rect(M, P.y, CW, 0.3, PHY["ink"])
            P.text(R - 0.08, P.y + 0.2, "العينة", 8.4, PHY["white"], "bold")
            for k, x in zip(keys, colx):
                P.text(x - 0.08, P.y + 0.2, k + (f" ({units[k]})" if k in units else ""), 7.6, PHY["white"], "bold")
            P.y += 0.3
            for i, r in enumerate(results):
                P.need(0.26)
                if i % 2 == 0:
                    P.rect(M, P.y, CW, 0.26, PHY["haze"])
                vals = {**r["height"], **r["hybrid"], **r["spatial"],
                        "H": r["psd"]["fit"]["H"] if r["psd"]["fit"]["ok"] else None}
                nm = r["data"].name
                P.text(R - 0.08, P.y + 0.18, nm if len(nm) <= 22 else nm[:20] + "…", 7.6, PHY["ink"], "bold")
                for k, x in zip(keys, colx):
                    P.text(x - 0.08, P.y + 0.18, fmt(vals[k]), 7.0, PHY["ink"], mono=True)
                P.y += 0.26
            P.y += 0.15
            allc = [c for r in results for c in comparison_rows(r)]
            if allc:
                P.text(R, P.y + 0.14, "نتائج الأداة مقابل القيم المنشورة", 9, PHY["ink"], "bold"); P.y += 0.28
                _cmp_table(P, allc, rtl=True, with_sample=True)
                P.paragraph(_VERDICT_KEY[1], size=8.2)
                P.y += 0.12
            srcs = [(r["data"].name, r["data"].source) for r in results if r["data"].source]
            if srcs:
                P.text(R, P.y + 0.14, "مصادر العينات", 9, PHY["ink"], "bold"); P.y += 0.26
                for nm, sr in srcs:
                    P.ltr(nm, 7.8, PHY["steel"])
                    P.paragraph(sr, width=112)
                    P.y += 0.06
                P.y += 0.08
            P.paragraph("لا تقارن العينات إلا إذا قيست بطول المسح وحجم البكسل نفسيهما، وعولجت بالتسوية والمرشحات "
                        "نفسها، لأن معاملات الميل والمساحة وطول الارتباط والقيم الطيفية تعتمد على هذه الإعدادات.")

        for r in results:
            d = r["data"]
            if r is not results[0] or len(results) > 1:
                P.new()
                sec = 1
            sx, sy = d.size
            cells = [("الملف", d.name), ("طول المسح", f"{sx:.4g} × {sy:.4g} µm"),
                     ("البكسلات · الخطوة", f"{d.nx}×{d.ny} · {d.dx * 1000:.3g} nm"), ("القناة", d.channel)]
            cw = CW / 4
            P.rect(M, P.y, CW, 0.62, PHY["haze"])
            for k, (lab, val) in enumerate(cells):
                x = R - k * cw - 0.12
                P.text(x, P.y + 0.22, lab, 7.8, PHY["slate"])
                P.text(x, P.y + 0.47, val if len(val) <= 21 else val[:19] + "…", 8.5, PHY["ink"], "bold")
                if k:
                    P.rect(R - k * cw, P.y + 0.1, 0.008, 0.42, PHY["rule"])
            P.y += 0.85
            if d.source:
                P.text(R, P.y + 0.06, "المصدر", 9, PHY["ink"], "bold"); P.y += 0.16
                P.paragraph(d.source, width=112)
                P.y += 0.12

            P.section(sec, "البيانات والمعالجة"); sec += 1
            for s in d.notes + r["steps"]:
                ar, val = _note_ar(s)
                if ar:
                    P.kv("•  " + ar, val)
                else:
                    P.ltr(val, 7.8, PHY["slate"])
            for w in r["warnings"]:
                ar, val = _note_ar(w)
                if ar:
                    for i, line in enumerate(textwrap.wrap("!  " + ar, 104)):
                        P.kv(line, val if i == 0 else "", color=PHY["warm"])
                else:
                    P.ltr("! " + val, 7.8, PHY["warm"])
            P.y += 0.05

            cr = comparison_rows(r)
            if cr:
                P.section(sec, "المقارنة بالنتائج المنشورة", keep=0.4 + 0.27 * len(cr)); sec += 1
                _cmp_table(P, cr, rtl=True)
                for c in cr:
                    if c["note_ar"]:
                        P.paragraph("•  " + c["note_ar"])
                    elif c["note"]:
                        P.paragraph(c["note"])
                P.y += 0.04
                P.paragraph(_VERDICT_KEY[1], size=8.2)
                P.y += 0.05

            P.section(sec, "الطبوغرافيا", keep=3.0, gap=0.12); sec += 1
            h = 2.85
            ax = P.axes(M + 4.1, P.y, 2.85, h); plot_map(ax, r); _plot_ar(ax, reg)
            ax = P.axes(M - 0.1, P.y - 0.1, 3.3, h + 0.2, projection="3d"); plot_3d(ax, r); _plot_ar(ax, reg)
            P.y += h + 0.35

            P.section(sec, "معاملات ISO 25178", keep=1.0); sec += 1
            rows = parameter_table(r)
            cols = (R - 0.08, R - 0.95, R - 2.15, R - 2.75)      # right edges: symbol, value, unit, meaning
            P.rect(M, P.y, CW, 0.28, PHY["ink"])
            for x, t in zip(cols, ("المعامل", "القيمة", "الوحدة", "المعنى")):
                P.text(x, P.y + 0.19, t, 8.2, PHY["white"], "bold")
            P.y += 0.28
            for i, (sym, v, u, mean) in enumerate(rows):
                P.need(0.235)
                if i % 2 == 0:
                    P.rect(M, P.y, CW, 0.235, PHY["haze"])
                meaning = _MEAN_AR.get(sym, mean)
                if sym == "H" and not r["psd"]["fit"]["ok"]:
                    meaning += "، والسطح ليس ذاتي التشابه في هذا المدى"
                P.text(cols[0], P.y + 0.165, sym, 8.2, PHY["ink"], "bold")
                P.text(cols[1], P.y + 0.165, fmt(v), 8.2, PHY["ink"], mono=True)
                P.text(cols[2], P.y + 0.165, u, 8.2, PHY["slate"])
                P.text(cols[3], P.y + 0.165, meaning, 8.4, PHY["slate"])
                P.y += 0.235
            P.y += 0.1

            P.section(sec, "توزيع الارتفاعات", keep=2.4, gap=0.12); sec += 1
            hh = 2.2
            ax = P.axes(M + 4.0, P.y, 2.95, hh); plot_hist(ax, r); _plot_ar(ax, reg)
            ax = P.axes(M + 0.45, P.y, 2.95, hh); plot_bearing(ax, r); _plot_ar(ax, reg)
            P.y += hh + 0.45

            P.section(sec, "البنية المكانية: الارتباط الذاتي", keep=2.6, gap=0.12); sec += 1
            ax = P.axes(M + 4.3, P.y, 2.6, 2.4); plot_acf(ax, r); _plot_ar(ax, reg)
            sp = r["spatial"]
            tr = M + 3.55; ty = P.y + 0.25
            for lab, val in (("Sal", f"{fmt(sp['Sal'])} µm"), ("Str", fmt(sp["Str"])), ("Std", f"{fmt(sp['Std'])}°")):
                P.text(tr, ty, lab, 9, PHY["ink"], "bold"); P.text(tr - 0.6, ty, val, 9, PHY["ink"], mono=True)
                ty += 0.3
            Pyy = P.y; ty += 0.05
            for s in textwrap.wrap("Sal أقصر مسافة تنزل عندها دالة الارتباط الذاتي إلى 0.2، وهي الحجم الجانبي المعتاد "
                                   "للمعالم. Str تقارن أسرع اضمحلال بأبطئه: تساوي 1 للسطح المتماثل وتقترب من الصفر "
                                   "للسطح ذي الخطوط مثل آثار الصقل أو المحزوز. Std زاوية تلك الخطوط من المحور x.", 58):
                P.text(tr, ty, s, 8.3, PHY["slate"]); ty += 0.19
            P.y = max(ty, Pyy + 2.4) + 0.4

            P.section(sec, "التحليل الطيفي والتدرجي", keep=2.5, gap=0.12); sec += 1
            ax = P.axes(M + 4.0, P.y, 2.95, 2.25); plot_psd(ax, r); _plot_ar(ax, reg)
            ax = P.axes(M + 0.45, P.y, 2.95, 2.25); plot_hhcf(ax, r); _plot_ar(ax, reg)
            P.y += 2.25 + 0.5
            fr, hc = r["psd"]["fit"], r["hhcf"]
            P.kv("ملاءمة الطيف: مدى التردد والطول الموجي",
                 f"f = {fr['f_lo']:.3g}–{fr['f_hi']:.3g} µm⁻¹   λ = {1 / fr['f_hi']:.3g}–{1 / fr['f_lo']:.3g} µm")
            P.kv("الميل وجودة الملاءمة وأس هيرست والبعد الكسوري",
                 f"slope {fmt(fr['slope'])}   R² {fmt(fr['r2'])}   H {fmt(fr['H'])}   Df {fmt(fr['Df'])}")
            P.paragraph("للسطح ذاتي التشابه يتناقص الطيف ثنائي الأبعاد كقوة للتردد، ومن الميل يُحسب أس هيرست ثم البعد الكسوري:")
            P.ltr("PSD ∝ f^−(2H+2)      H = (−slope − 2)/2      Df = 3 − H")
            P.y += 0.06
            P.kv("دالة الارتباط ارتفاع–ارتفاع على اتجاه المسح السريع: أس الخشونة ومدى ملاءمته",
                 f"α {fmt(hc['alpha'])}   r = {fmt(hc['r_fit'][0])}–{fmt(hc['r_fit'][1])} µm")
            P.kv("طول الارتباط: المسافة التي تبلغ عندها الدالة القيمة في السطر التالي", f"ξ {fmt(hc['xi'])} µm")
            P.ltr("G(ξ) = 2Sq²(1 − 1/e)")

            g = r.get("grains")
            if g:
                P.section(sec, "تحليل الحبيبات", keep=3.0, gap=0.12); sec += 1
                ax = P.axes(M + 4.0, P.y, 2.9, 2.9); plot_grains(ax, r); _plot_ar(ax, reg)
                ax = P.axes(M + 0.45, P.y + 0.1, 2.95, 2.3); plot_grain_hist(ax, r); _plot_ar(ax, reg)
                P.y += 2.9 + 0.45
                how = g["threshold_how"].replace(" of range", " · range")
                kvs = [("طريقة العتبة", how), ("ارتفاع العتبة", f"{g['threshold_nm']:.3g} nm"),
                       ("الحبيبات المقيسة", f"{g['count']}"),
                       ("أصغر حبيبة تُحسب", f"{g['min_px']} px")]
                if g["exclude_border"]:
                    kvs.append(("حبيبات قطعتها حافة الصورة: تُستبعد من الأقطار وتُحسب نصف حبيبة في الكثافة",
                                f"{g['n_border']}"))
                kvs += [("الكثافة", f"{fmt(g['density_um2'])} µm⁻²"),
                        ("متوسط القطر المكافئ", f"{fmt(g['d_mean'])} ± {fmt(g['d_std'])} µm"),
                        ("وسيط القطر", f"{fmt(g['d_median'])} µm"),
                        ("التغطية", f"{g['coverage'] * 100:.1f} %")]
                for i, (lab, val) in enumerate(kvs):
                    P.kv(lab, val, shade=i % 2 == 0)
                P.y += 0.08
                P.paragraph("فُصلت الحبيبات المتلامسة بخوارزمية مستجمعات المياه على خريطة المسافة. يُقاس القطر عند "
                            "ارتفاع العتبة، فالعتبة الأدنى تعطي حبيبات أكبر.")

        P.need(3.0) if len(results) == 1 else P.new()
        P.section("i", "كيف تقرأ المعاملات", keep=1.2)
        for sym, s in _GUIDE_AR:
            P.need(0.42)
            P.text(R, P.y + 0.13, sym, 8.6, PHY["ink"], "bold")
            for line in textwrap.wrap(s, 92):
                P.need(0.2)
                P.text(R - 1.2, P.y + 0.13, line, 8.6, PHY["slate"]); P.y += 0.2
            P.y += 0.07
        P.y += 0.15
        P.need(0.5)
        P.text(R, P.y + 0.12, "أدوات بحثية أخرى:", 8.6, PHY["slate"])
        P.text(R - 1.25, P.y + 0.12, "phy-lab.com", 8.4, PHY["steel"], "bold", url=TOOLS_URL)
        P.close()
    return path


# ================================================ comparison with literature ===
_TOOL_KEYS = {"H": ("psd", "fit", "H"), "Df": ("psd", "fit", "Df"), "α": ("hhcf", "alpha"), "ξ": ("hhcf", "xi")}

_VERDICT = {
    "within": ("agrees ± unc.", "متفق ضمن الخطأ"),
    "agrees": ("agrees", "متفق"),
    "close": ("close", "قريب"),
    "differs": ("differs", "مختلف"),
    "inrange": ("in range", "داخل المدى"),
    "outrange": ("out of range", "خارج المدى"),
    "na": ("—", "—"),
}


def _tool_value(res, param):
    if param in _TOOL_KEYS:
        v = res
        for k in _TOOL_KEYS[param]:
            v = v[k]
        return v
    for grp in ("height", "hybrid", "spatial"):
        if param in res[grp]:
            return res[grp][param]
    return None


def comparison_rows(res):
    """Published values attached to the sample (d.published) next to the values of this analysis.

    d.published: list of dicts with
        param  — tool parameter (Sq, Sa, Sz, H, Sal …) whose value is compared,
        value  — published value; unc — its stated uncertainty (optional); unit,
        label  — text shown in the table (optional, default = param),
        tool   — explicit tool value, or a (low, high) range, when the comparison needs more than this
                 one image (optional),
        note / note_ar — what was compared and why the two may differ (English / Arabic)."""
    out = []
    for p in getattr(res["data"], "published", []) or []:
        unit, pub, unc = p.get("unit", ""), p["value"], p.get("unc")
        tool = p.get("tool", None)
        if tool is None:
            tool = _tool_value(res, p["param"])
        pub_s = f"{fmt(pub)}" + (f" ± {fmt(unc)}" if unc else "") + (f" {unit}" if unit else "")
        verdict, diff_s = "na", "—"
        if isinstance(tool, (tuple, list)):
            lo, hi = tool
            tool_s = f"{fmt(lo)}–{fmt(hi)}" + (f" {unit}" if unit else "")
            verdict = "inrange" if lo <= pub <= hi else "outrange"
        else:
            tool_s = fmt(tool) + (f" {unit}" if unit and tool is not None else "")
            if tool is not None and np.isfinite(tool):
                d = float(tool) - pub
                rel = d / pub * 100 if pub else np.nan
                diff_s = f"{d:+.3g}" + (f" ({rel:+.1f} %)" if np.isfinite(rel) else "")
                a = abs(rel) if np.isfinite(rel) else np.inf
                if unc and abs(d) <= unc:
                    verdict = "within"
                elif a <= 5:
                    verdict = "agrees"
                elif a <= 15:
                    verdict = "close"
                else:
                    verdict = "differs"
        out.append(dict(sample=res["data"].name, label=p.get("label", p["param"]), pub=pub_s, tool=tool_s,
                        diff=diff_s, verdict=verdict, note=p.get("note", ""), note_ar=p.get("note_ar", "")))
    return out


_VERDICT_COLOR = dict(within="#1E7B4F", agrees="#1E7B4F", inrange="#1E7B4F", close="#B7791F",
                      differs="#B4442A", outrange="#B4442A", na="#5B6B7F")


def _cmp_table(P, rows, rtl=False, with_sample=False):
    """Published vs tool table (English left-to-right or Arabic right-to-left)."""
    W, M = P.W, P.M
    CW = W - 2 * M
    widths = ([1.45] if with_sample else []) + [1.15, 1.05, 0.95, 1.3]
    widths.append(CW - sum(widths))
    heads = (["Sample"] if with_sample else []) + ["Parameter", "Published", "This tool", "Difference", "Verdict"]
    if rtl:
        heads = (["العينة"] if with_sample else []) + ["المعامل", "القيمة المنشورة", "قيمة الأداة", "الفرق", "الحكم"]
    edges, x = [], 0.0
    for w in widths:
        edges.append(x); x += w

    def X(i):                                     # start of column i in reading direction
        return (W - M - edges[i] - 0.08) if rtl else (M + edges[i] + 0.08)
    ha = "right" if rtl else "left"
    P.need(0.6)
    P.rect(M, P.y, CW, 0.3, PHY["ink"])
    for i, h in enumerate(heads):
        P.text(X(i), P.y + 0.2, h, 7.8 if not rtl else 8.0, PHY["white"], "bold", ha=ha)
    P.y += 0.3
    for j, r in enumerate(rows):
        P.need(0.27)
        if j % 2 == 0:
            P.rect(M, P.y, CW, 0.27, PHY["haze"])
        cells = ([r["sample"] if len(r["sample"]) <= 20 else r["sample"][:18] + "…"] if with_sample else []) + \
                [r["label"], r["pub"], r["tool"], r["diff"]]
        for i, c in enumerate(cells):
            mono = i >= (2 if with_sample else 1)
            P.text(X(i), P.y + 0.185, c, 7.3 if mono else 7.8, PHY["ink"], "bold" if i == 0 else "regular",
                   ha=ha, mono=mono)
        lab = _VERDICT[r["verdict"]][1 if rtl else 0]
        P.text(X(len(cells)), P.y + 0.185, lab, 7.6 if not rtl else 8.0, _VERDICT_COLOR[r["verdict"]], "bold", ha=ha)
        P.y += 0.27
    P.y += 0.12


_VERDICT_KEY = (
    "Verdict: \"agrees ± unc.\" when the difference lies inside the published uncertainty; otherwise \"agrees\" up "
    "to 5 %, \"close\" up to 15 %, \"differs\" above. A tool range is checked against the published value.",
    "الحكم: «متفق ضمن الخطأ» إذا وقع الفرق داخل الخطأ المنشور، وإلا فهو «متفق» إذا لم يتجاوز الفرق خمسة في المئة، "
    "و«قريب» حتى خمسة عشر في المئة، و«مختلف» فوق ذلك. وإذا أعطت الأداة مدى قيم فالحكم على وقوع القيمة المنشورة داخله.")


# ================================================================ Colab UI ===
def _ensure_arabic():
    """matplotlib < 3.11 does not shape Arabic: install the reshaper and bidi packages once."""
    if _native_shaping():
        return
    try:
        import arabic_reshaper  # noqa: F401
        import bidi  # noqa: F401
    except ImportError:
        import subprocess, sys
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "arabic-reshaper", "python-bidi"], check=False)


def _ensure_pyspm():
    try:
        import pySPM  # noqa: F401
    except ImportError:
        import subprocess, sys
        print("Installing pySPM for Bruker files …")
        subprocess.run([sys.executable, "-m", "pip", "-q", "install", "pySPM"], check=False)


def run_colab_app():
    import ipywidgets as W
    import matplotlib.pyplot as plt
    from IPython.display import display, clear_output
    from google.colab import files

    print(f"Phy-Lab AFM Surface Analyzer v{VERSION}")
    print("Upload one or more AFM files (.gwy, Bruker .spm/.001, ISO 25178-71 .sdf, ASCII height matrix .txt, XYZ .xyz/.txt).")
    uploaded = files.upload()
    if not uploaded:
        print("No file uploaded."); return
    if any(os.path.splitext(n)[1].lower() == ".spm" or re.fullmatch(r"\.\d{3}", os.path.splitext(n)[1])
           for n in uploaded):
        _ensure_pyspm()

    st = dict(description_width="150px"); lay = {"width": "430px"}
    level_dd = W.Dropdown(options=[("plane (1st order)", "plane"), ("polynomial, 2nd order", "poly2"),
                                   ("none", "none")], value="plane", description="Levelling:", style=st, layout=lay)
    rows_cb = W.Checkbox(value=False, description="Align rows (median), for scan-line steps", indent=False)
    lcut = W.FloatText(value=0.0, description="L-filter λc (µm):", style=st, layout=lay)
    scut = W.FloatText(value=0.0, description="S-filter λs (µm):", style=st, layout=lay)
    size_tx = W.FloatText(value=0.0, description="Scan size (µm):", style=st, layout=lay)
    zunit = W.Dropdown(options=[("from file / automatic", ""), ("nm", "nm"), ("µm", "um"), ("m", "m"),
                                ("Å", "a")], value="", description="z unit (text files):", style=st, layout=lay)
    psd_rng = W.FloatRangeSlider(value=PSD_FIT, min=0.005, max=0.5, step=0.005, readout_format=".3f",
                                 description="PSD fit (× Nyquist):", style=st, layout={"width": "600px"})
    gr_cb = W.Checkbox(value=True, description="Grain analysis", indent=False)
    gr_th = W.Text(value="otsu", description="Grain threshold:", style=st, layout=lay,
                   placeholder="otsu, or % of height range, e.g. 40")
    help_ = W.HTML("<small>Filters: 0 = off. Scan size: 0 = read from the file. "
                   "The L-filter removes waviness longer than λc; the S-filter removes noise shorter than λs. "
                   "Both are written in the report.</small>")
    src_tx = {n: W.Text(value="", description=(n if len(n) <= 22 else n[:20] + "…") + ":", style=st,
                        layout={"width": "600px"}, placeholder="optional: lab, sample, paper or DOI")
              for n in uploaded}
    pick = W.Dropdown(options=list(uploaded), description="Show file:", style=st, layout={"width": "600px"})
    run_bt = W.Button(description="Analyze", button_style="primary")
    pdf_bt = W.Button(description="Download PDF report", button_style="primary", layout={"width": "220px"})
    pdf_ar_bt = W.Button(description="Arabic PDF report", button_style="primary", layout={"width": "220px"})
    png_bt = W.Button(description="Download figure (300 dpi)", button_style="success", layout={"width": "220px"})
    csv_bt = W.Button(description="Download tables (CSV)", button_style="info", layout={"width": "220px"})
    out = W.Output()
    state = {}

    def options():
        th = gr_th.value.strip().lower().rstrip("%").strip()
        th = "otsu" if th in ("", "otsu") else float(th)
        return dict(level=level_dd.value, align_rows=rows_cb.value, l_cutoff_um=max(0.0, lcut.value),
                    s_cutoff_um=max(0.0, scut.value), psd_fit=tuple(psd_rng.value), grains=gr_cb.value,
                    grain_threshold=th)

    def on_run(_=None):
        with out:
            clear_output(wait=True)
            try:
                o = options()
            except ValueError:
                print("Grain threshold: write otsu or a number (percent of the height range)."); return
            res = {}
            for name, content in uploaded.items():
                try:
                    d = read_afm(name, content, size_tx.value or None, zunit.value or None)
                    d.source = src_tx[name].value.strip()
                    res[name] = analyze(d, **o)
                    print(f"✓ {name}: {d.nx}×{d.ny} px, {d.size[0]:.4g} × {d.size[1]:.4g} µm. " + "; ".join(d.notes))
                except Exception as e:  # noqa: BLE001
                    print(f"✗ {name}: {e}")
            if not res:
                return
            state["res"] = res
            r = res.get(pick.value) or next(iter(res.values()))
            fig = make_figure(r); plt.show(); state["fig"] = fig
            state["fig_name"] = re.sub(r"[^A-Za-z0-9_-]+", "_", r["data"].name.rsplit(".", 1)[0])[:40]
            print(f"\n{r['data'].name}")
            for sym, v, u, m in parameter_table(r):
                print(f"  {sym:<9}{fmt(v):>12} {u:<6} {m}")
            for w in r["warnings"]:
                print("  ! " + w)

    def stem():
        names = list(state["res"])
        s = names[0].rsplit(".", 1)[0] if len(names) == 1 else f"{len(names)}_samples"
        return re.sub(r"[^A-Za-z0-9_-]+", "_", s)[:40]

    def on_pdf(_):
        if "res" not in state:
            return
        path = f"AFM_Report_{stem()}.pdf"
        with out:
            print("Building PDF report …")
            build_pdf_report(path, list(state["res"].values()))
            print(f"Saved {path}")
        files.download(path)

    def on_pdf_ar(_):
        if "res" not in state:
            return
        path = f"AFM_Report_AR_{stem()}.pdf"
        with out:
            _ensure_arabic()
            print("Building Arabic PDF report …")
            build_pdf_report(path, list(state["res"].values()), lang="ar")
            print(f"Saved {path}")
        files.download(path)

    def on_png(_):
        if "fig" in state:
            p = f"AFM_{state['fig_name']}.png"
            state["fig"].savefig(p, dpi=300, bbox_inches="tight")
            files.download(p)

    def on_csv(_):
        for name, r in state.get("res", {}).items():
            p = "AFM_" + re.sub(r"[^A-Za-z0-9_-]+", "_", name.rsplit(".", 1)[0])[:40] + ".csv"
            with open(p, "w", encoding="utf-8-sig") as f:
                f.write(tables_csv(r))
            files.download(p)

    run_bt.on_click(on_run); pdf_bt.on_click(on_pdf); pdf_ar_bt.on_click(on_pdf_ar); png_bt.on_click(on_png); csv_bt.on_click(on_csv)
    pick.observe(lambda c: on_run(), names="value")
    display(W.VBox([W.HTML("<b>Processing</b>"), level_dd, rows_cb, lcut, scut, help_,
                    W.HTML("<b>File units (only if the file does not carry them)</b>"), size_tx, zunit,
                    W.HTML("<b>Sample source (optional, printed in the report)</b>"), *src_tx.values(),
                    W.HTML("<b>Analysis</b>"), psd_rng, gr_cb, gr_th, pick,
                    W.HBox([run_bt, pdf_bt, pdf_ar_bt]), W.HBox([png_bt, csv_bt])]), out)
    on_run()


# ============================================================ command line ===
def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=f"Phy-Lab AFM Surface Analyzer v{VERSION}")
    ap.add_argument("files", nargs="+")
    ap.add_argument("--level", default="plane", choices=["plane", "poly2", "none"])
    ap.add_argument("--align-rows", action="store_true")
    ap.add_argument("--l-cutoff", type=float, default=0.0, help="L-filter cutoff in µm (0 = off)")
    ap.add_argument("--s-cutoff", type=float, default=0.0, help="S-filter cutoff in µm (0 = off)")
    ap.add_argument("--scan-size", type=float, default=None, help="scan size in µm (text files without it)")
    ap.add_argument("--z-unit", default=None, help="z unit of text files: nm, um, m, a")
    ap.add_argument("--grain-threshold", default="otsu")
    ap.add_argument("--no-grains", action="store_true")
    ap.add_argument("--source", action="append", default=[],
                    help="sample source / reference printed in the report; repeat once per file, in order")
    ap.add_argument("--pdf", default=None, help="write the PDF report here")
    ap.add_argument("--lang", default="en", choices=["en", "ar"], help="report language")
    ap.add_argument("--csv", default=None, help="write the tables of the first file here")
    a = ap.parse_args(argv)
    th = a.grain_threshold if a.grain_threshold == "otsu" else float(a.grain_threshold)
    results = []
    for i, p in enumerate(a.files):
        with open(p, "rb") as fh:
            d = read_afm(os.path.basename(p), fh.read(), a.scan_size, a.z_unit)
        if i < len(a.source):
            d.source = a.source[i]
        r = analyze(d, level=a.level, align_rows=a.align_rows, l_cutoff_um=a.l_cutoff, s_cutoff_um=a.s_cutoff,
                    grains=not a.no_grains, grain_threshold=th)
        results.append(r)
        print(f"\n{d.name}: {d.nx}×{d.ny} px, {d.size[0]:.4g} × {d.size[1]:.4g} µm")
        for sym, v, u, m in parameter_table(r):
            print(f"  {sym:<9}{fmt(v):>12} {u:<6} {m}")
        for w in r["warnings"]:
            print("  ! " + w)
    if a.csv:
        with open(a.csv, "w", encoding="utf-8-sig") as f:
            f.write(tables_csv(results[0]))
    if a.pdf:
        build_pdf_report(a.pdf, results, a.lang); print("PDF:", a.pdf)


try:
    import google.colab  # noqa: F401
    _IN_COLAB = True
except ImportError:
    _IN_COLAB = False

if __name__ == "__main__":
    if _IN_COLAB:
        run_colab_app()
    else:
        main()
