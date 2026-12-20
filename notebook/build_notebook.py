"""Build the Colab notebook from the package source: intro + optional brand-asset cell + tool code.

    python notebook/build_notebook.py

The tool cell is src/afm_surface_analyzer/core.py verbatim, so the notebook and the package always run
the same analysis code. The branded report typeface (Tosh A) is not distributed with this repository;
if you hold a licence for it, put ToshA-Regular.ttf and ToshA-Bold.ttf in src/afm_surface_analyzer/assets/
before building and they are embedded in the notebook. Without them the report uses DejaVu Sans.
"""
import base64, json, os

here = os.path.dirname(os.path.abspath(__file__))
pkg = os.path.join(here, "..", "src", "afm_surface_analyzer")
A = os.path.join(pkg, "assets")
code = open(os.path.join(pkg, "core.py"), encoding="utf-8").read()
version = [l for l in code.splitlines() if l.startswith("VERSION")][0].split('"')[1]

brand = (("tosh_regular", "ToshA-Regular.ttf"), ("tosh_bold", "ToshA-Bold.ttf"), ("logo", "phy-lab-logo-720.png"))
have_brand = all(os.path.exists(os.path.join(A, fn)) for _, fn in brand)

md = f"""# AFM Surface Analyzer — V{version}
**phy-lab.com** · Analysis of atomic force microscopy (AFM) height maps · أداة تحليل صور مجهر القوة الذرية

**How to use / طريقة الاستعمال**
1. Run the cells from the top. The last cell asks you to upload one or more files: Gwyddion (`.gwy`), Bruker/NanoScope (`.spm`, `.001` …), ISO 25178-71 (`.sdf`), an ASCII height matrix or an XYZ text file.
2. Choose levelling and (optionally) the ISO 16610-61 L- and S-filters, then press **Analyze**.
3. Download the PDF report (English or Arabic), the figure (300 dpi) or the tables (CSV).

**Output:** ISO 25178 height (Sa, Sq, Ssk, Sku, Sp, Sv, Sz, S10z), spatial (Sal, Str, Std) and hybrid (Sdq, Sdr) parameters; radial PSD with Hurst exponent H and fractal dimension Df; HHCF with roughness exponent α and correlation length ξ; grain count, density and equivalent diameter.

**Units:** read from the file. For a text file without dimensions, enter the scan size in µm and pick the height unit."""

cells = [{"cell_type": "markdown", "metadata": {}, "source": md.splitlines(True), "id": "intro"}]
if have_brand:
    setup = ["#@title Setup: brand assets (run once) { display-mode: \"form\" }\n", "BRAND_ASSETS = {\n"]
    for key, fn in brand:
        setup.append(f'    "{key}": "{base64.b64encode(open(os.path.join(A, fn), "rb").read()).decode()}",\n')
    setup.append("}\nprint('Setup done.')\n")
    cells.append({"cell_type": "code", "metadata": {"cellView": "form"}, "execution_count": None,
                  "outputs": [], "source": setup, "id": "setup"})
cells.append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
              "source": ["#@title AFM Surface Analyzer\n"] + code.splitlines(True), "id": "tool"})
nb = {"nbformat": 4, "nbformat_minor": 5,
      "metadata": {"colab": {"name": f"AFM Surface Analyzer V{version}.ipynb", "provenance": []},
                   "kernelspec": {"name": "python3", "display_name": "Python 3"},
                   "language_info": {"name": "python"}},
      "cells": cells}
out = os.path.join(here, f"AFM_Surface_Analyzer_V{version}.ipynb")
json.dump(nb, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(out, os.path.getsize(out) // 1024, "KB", "(with brand assets)" if have_brand else "(no brand typeface)")
