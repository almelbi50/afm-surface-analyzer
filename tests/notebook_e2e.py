"""Execute the notebook cells in one namespace (as Colab does) with Colab and widgets stubbed,
upload three test samples, press Analyze, then the PDF / PNG / CSV buttons."""
import sys, os, json, glob, types, tempfile
import matplotlib; matplotlib.use("Agg")
HERE = os.path.dirname(os.path.abspath(__file__))
S = os.path.join(HERE, "data")
uploaded = {n: open(os.path.join(S, n), "rb").read() for n in
            ("01_grating_A10nm_lambda0.5um.gwy", "04_grains_40_isolated.gwy", "02_selfaffine_H0.5_matrix_m.txt")}
downloads = []
g = types.ModuleType("google"); c = types.ModuleType("google.colab")
c.files = types.SimpleNamespace(upload=lambda: uploaded, download=lambda p: downloads.append(p))
g.colab = c; sys.modules["google"] = g; sys.modules["google.colab"] = c


class _W:
    def __init__(self, *a, **k):
        self.value = k.get("value"); self.description = k.get("description")
        if self.value is None and "options" in k:
            o = k["options"][0]; self.value = o[1] if isinstance(o, tuple) else o
        if self.description and "Button" in type(self).__name__:
            buttons[self.description] = self
    def observe(self, *a, **k): pass
    def on_click(self, f): self.cb = f
    def __enter__(self): return self
    def __exit__(self, *a): return False


buttons = {}
w = types.ModuleType("ipywidgets")
for n in ("Dropdown", "Checkbox", "FloatText", "FloatRangeSlider", "Text", "HTML", "Output", "VBox", "HBox"):
    setattr(w, n, type(n, (_W,), {}))
w.Button = type("Button", (_W,), {})
sys.modules["ipywidgets"] = w
ip = types.ModuleType("IPython"); ip.get_ipython = lambda: None; ip.version_info = (9, 0, 0); d = types.ModuleType("IPython.display")
d.display = lambda *a, **k: None; d.clear_output = lambda *a, **k: None
ip.display = d; sys.modules["IPython"] = ip; sys.modules["IPython.display"] = d

nb = json.load(open(glob.glob(os.path.join(HERE, "..", "notebook", "AFM_Surface_Analyzer_V*.ipynb"))[0], encoding="utf-8"))
work = tempfile.mkdtemp(); os.chdir(work)
ns = {"__name__": "__main__"}
for cell in nb["cells"]:
    if cell["cell_type"] == "code":
        exec(compile("".join(cell["source"]), "cell", "exec"), ns)
for b in ("Download PDF report", "Download figure (300 dpi)", "Download tables (CSV)"):
    buttons[b].cb(None)
print("downloads:", downloads)
assert any(p.endswith(".pdf") for p in downloads) and any(p.endswith(".png") for p in downloads)
assert sum(p.endswith(".csv") for p in downloads) == 3
import pymupdf
doc = pymupdf.open(os.path.join(work, [p for p in downloads if p.endswith(".pdf")][0]))
txt = "".join(p.get_text() for p in doc)
links = sorted({l.get("uri") for p in doc for l in p.get_links()})
print("pages", doc.page_count, "links", links)
assert all(u.startswith("https://phy-lab.com") for u in links)
assert not any("؀" <= ch <= "ۿ" for ch in txt), "Arabic text in the English report"
print("brand font embedded:", any("Tosh" in f[3] for p in doc for f in p.get_fonts()))
buttons["Arabic PDF report"].cb(None)
ar = [p for p in downloads if p.startswith("AFM_Report_AR_")]
assert ar, "no Arabic report"
docA = pymupdf.open(os.path.join(work, ar[0]))
txtA = "".join(p.get_text() for p in docA)
assert any("؀" <= ch <= "ۿ" for ch in txtA), "no Arabic text in the Arabic report"
assert all(l.get("uri", "https://phy-lab.com").startswith("https://phy-lab.com") for p in docA for l in p.get_links())
print("Arabic report pages", docA.page_count)
print("NOTEBOOK E2E OK")
