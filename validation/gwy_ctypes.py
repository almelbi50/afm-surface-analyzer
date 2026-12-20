"""Minimal ctypes bridge to the installed Gwyddion 2.x libraries (no pygwy needed).
Loads files with Gwyddion's own file modules and calls its data-processing functions."""
import ctypes as C, os, shutil, tempfile
import numpy as np

GWY = os.environ.get("GWYDDION_DIR", r"C:\Program Files\Gwyddion")
BIN = os.path.join(GWY, "bin")
os.add_dll_directory(BIN)
os.environ["PATH"] = BIN + os.pathsep + os.environ["PATH"]
glib = C.CDLL(os.path.join(BIN, "libglib-2.0-0.dll"))
gobj = C.CDLL(os.path.join(BIN, "libgobject-2.0-0.dll"))
gwy = C.CDLL(os.path.join(BIN, "libgwyddion2-0.dll"))
proc = C.CDLL(os.path.join(BIN, "libgwyprocess2-0.dll"))
mod = C.CDLL(os.path.join(BIN, "libgwymodule2-0.dll"))
app = C.CDLL(os.path.join(BIN, "libgwyapp2-0.dll"))
draw = C.CDLL(os.path.join(BIN, "libgwydraw2-0.dll"))
P, D, I = C.c_void_p, C.c_double, C.c_int
glib.g_quark_from_string.restype = C.c_uint32; glib.g_quark_from_string.argtypes = [C.c_char_p]
gwy.gwy_container_contains.restype = I; gwy.gwy_container_contains.argtypes = [P, C.c_uint32]
gwy.gwy_container_get_object.restype = P; gwy.gwy_container_get_object.argtypes = [P, C.c_uint32]
gwy.gwy_container_gis_string.restype = I; gwy.gwy_container_gis_string.argtypes = [P, C.c_uint32, C.POINTER(C.c_char_p)]
mod.gwy_file_load.restype = P; mod.gwy_file_load.argtypes = [C.c_char_p, I, C.POINTER(P)]
mod.gwy_module_register_modules.argtypes = [C.POINTER(C.c_char_p)]
for f in ("get_xres", "get_yres"):
    getattr(proc, "gwy_data_field_" + f).restype = I; getattr(proc, "gwy_data_field_" + f).argtypes = [P]
for f in ("get_xreal", "get_yreal", "get_rms", "get_surface_area", "get_surface_slope", "get_max", "get_min", "get_avg"):
    getattr(proc, "gwy_data_field_" + f).restype = D; getattr(proc, "gwy_data_field_" + f).argtypes = [P]
proc.gwy_data_field_get_data.restype = C.POINTER(D); proc.gwy_data_field_get_data.argtypes = [P]
proc.gwy_data_field_get_stats.argtypes = [P] + [C.POINTER(D)] * 5
proc.gwy_data_field_fit_plane.argtypes = [P] + [C.POINTER(D)] * 3
proc.gwy_data_field_plane_level.argtypes = [P, D, D, D]
proc.gwy_data_field_new.restype = P; proc.gwy_data_field_new.argtypes = [I, I, D, D, I]
proc.gwy_data_field_data_changed.argtypes = [P]
proc.gwy_data_field_invalidate.argtypes = [P]
proc.gwy_data_line_new.restype = P; proc.gwy_data_line_new.argtypes = [I, D, I]
proc.gwy_data_line_get_res.restype = I; proc.gwy_data_line_get_res.argtypes = [P]
proc.gwy_data_line_get_real.restype = D; proc.gwy_data_line_get_real.argtypes = [P]
proc.gwy_data_line_get_offset.restype = D; proc.gwy_data_line_get_offset.argtypes = [P]
proc.gwy_data_line_get_data.restype = C.POINTER(D); proc.gwy_data_line_get_data.argtypes = [P]
proc.gwy_data_field_rpsdf.argtypes = [P, P, I, I, I]
gobj.g_object_unref.argtypes = [P]

_inited = False
def init():
    global _inited
    if _inited: return
    for f in ("gwy_type_init",):
        getattr(gwy, f)()
    for lib, f in ((proc, "gwy_process_type_init"), (draw, "gwy_draw_type_init")):
        if hasattr(lib, f): getattr(lib, f)()
    gobj.g_type_class_ref.restype = P; gobj.g_type_class_ref.argtypes = [C.c_size_t]
    gwy.gwy_resource_class_load.argtypes = [P]
    for t in ("gwy_gradient_get_type", "gwy_gl_material_get_type"):
        fn = getattr(draw, t); fn.restype = C.c_size_t
        gwy.gwy_resource_class_load(gobj.g_type_class_ref(fn()))
    base = os.path.join(GWY, "lib", "gwyddion", "modules")
    dirs = [os.path.join(base, s).encode("utf-8") for s in ("file", "process", "tool", "graph", "layer", "volume", "xyz", "cmap")]
    arr = (C.c_char_p * (len(dirs) + 1))(*dirs, None)
    mod.gwy_module_register_modules(arr)
    _inited = True

def load(path):
    """Return list of (title, field) for every image channel Gwyddion finds in the file."""
    init()
    tmp = tempfile.mkdtemp()
    p = os.path.join(tmp, "f" + os.path.splitext(path)[1]); shutil.copy(path, p)   # ASCII path for GLib
    err = P()
    c = mod.gwy_file_load(p.encode("utf-8"), 8, C.byref(err))
    if not c:
        raise RuntimeError(f"Gwyddion could not load {os.path.basename(path)}")
    out = []
    for i in range(64):
        q = glib.g_quark_from_string(f"/{i}/data".encode())
        if gwy.gwy_container_contains(c, q):
            t = C.c_char_p()
            title = (t.value.decode("utf-8", "replace") if gwy.gwy_container_gis_string(
                c, glib.g_quark_from_string(f"/{i}/data/title".encode()), C.byref(t)) else f"channel {i}")
            out.append((title, gwy.gwy_container_get_object(c, q)))
    return out

def to_numpy(f):
    nx, ny = proc.gwy_data_field_get_xres(f), proc.gwy_data_field_get_yres(f)
    return np.ctypeslib.as_array(proc.gwy_data_field_get_data(f), shape=(ny * nx,)).reshape(ny, nx).copy()

def size_m(f):
    return proc.gwy_data_field_get_xreal(f), proc.gwy_data_field_get_yreal(f)

def from_numpy(z_m, xreal_m, yreal_m):
    ny, nx = z_m.shape
    f = proc.gwy_data_field_new(nx, ny, xreal_m, yreal_m, 0)
    buf = np.ctypeslib.as_array(proc.gwy_data_field_get_data(f), shape=(ny * nx,))
    buf[:] = np.ascontiguousarray(z_m, dtype=float).ravel()
    proc.gwy_data_field_invalidate(f)
    return f

def plane_level(f):
    a, bx, by = D(), D(), D()
    proc.gwy_data_field_fit_plane(f, C.byref(a), C.byref(bx), C.byref(by))
    proc.gwy_data_field_plane_level(f, a.value, bx.value, by.value)
    proc.gwy_data_field_invalidate(f)

def stats(f):
    v = [D() for _ in range(5)]
    proc.gwy_data_field_get_stats(f, *[C.byref(x) for x in v])
    avg, ra, rms, skew, kurt = (x.value for x in v)
    xr, yr = size_m(f)
    return dict(Sa=ra, Sq=rms, Ssk=skew, Sku=kurt + 3.0,       # Gwyddion gives excess kurtosis
                Sp=proc.gwy_data_field_get_max(f) - avg, Sv=avg - proc.gwy_data_field_get_min(f),
                Sz=proc.gwy_data_field_get_max(f) - proc.gwy_data_field_get_min(f),
                Sdq=proc.gwy_data_field_get_surface_slope(f),
                Sdr=proc.gwy_data_field_get_surface_area(f) / (xr * yr) - 1.0)

def rpsdf(f, windowing=1):
    """Radial PSDF; windowing 1 = Hann. Returns k (rad/m) and W(k) as Gwyddion defines them."""
    ln = proc.gwy_data_line_new(1, 1.0, 0)
    proc.gwy_data_field_rpsdf(f, ln, 0, windowing, -1)
    n = proc.gwy_data_line_get_res(ln); real = proc.gwy_data_line_get_real(ln); off = proc.gwy_data_line_get_offset(ln)
    y = np.ctypeslib.as_array(proc.gwy_data_line_get_data(ln), shape=(n,)).copy()
    k = off + (np.arange(n) + 0.5) * real / n
    gobj.g_object_unref(ln)
    return k, y
