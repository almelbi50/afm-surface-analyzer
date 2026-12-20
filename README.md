# AFM Surface Analyzer

[![CI](https://github.com/almelbi50/afm-surface-analyzer/actions/workflows/ci.yml/badge.svg)](https://github.com/almelbi50/afm-surface-analyzer/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

<div dir="rtl">

**محلل أسطح AFM** أداة مفتوحة تقرأ خريطة الارتفاع من مجهر القوة الذرية، وتحسب معاملات الخشونة وفق ISO 25178،
والكثافة الطيفية للقدرة مع أس هيرست والبعد الكسري، وإحصاءات الحبيبات، ثم تكتب تقرير PDF بالعربية أو الإنجليزية.
تعمل من سطر الأوامر، أو دفتر Colab، أو تطبيق ويندوز بواجهة عربية. التفاصيل بالإنجليزية أدناه.

</div>

**AFM Surface Analyzer** turns an atomic force microscopy (AFM) height map into a complete, documented
surface-texture analysis in one step: ISO 25178-2 areal parameters, the radial power spectral density (PSD)
with the Hurst exponent and fractal dimension, the height–height correlation function (HHCF), grain
statistics, and a ready-to-attach A4 PDF report in **English or Arabic**.

It runs three ways from the same analysis code:

| Interface | For whom | Install |
|---|---|---|
| **Google Colab notebook** (`notebook/`) | students and anyone without Python | none: open in Colab, upload a file, press *Analyze* |
| **Command line / Python API** | researchers, batch processing, scripts | `pip install .` from a clone |
| **Windows desktop app** (Arabic interface) | lab computers without Python | build with `packaging/build_exe.py`, or see phy-lab.com |

The project is developed at [phy-lab.com](https://phy-lab.com), an Arabic-language physics teaching and
research site.

## Statement of need

Open tools such as Gwyddion give full, interactive control over every processing step, but a student or a
researcher who needs *the standard set of roughness numbers, the spectrum and a figure they can put in a
thesis* must assemble them by hand, and must know which steps are needed and in what order. Commercial
packages (MountainsMap, vendor software) produce such reports but are licensed per seat. AFM Surface
Analyzer gives a fixed, documented pipeline (read → level → optional ISO 16610-61 filters → parameters →
spectrum → grains → report) whose defaults are safe (no filter is applied unless requested), whose every
warning is printed in the report, and whose results are validated against analytic surfaces, against
Gwyddion, and against published measurements (see [`docs/validation.md`](docs/validation.md)).
The Arabic report and interface serve students and staff in Arabic-speaking universities, in their own
language.

## Features

- **Readers** (units taken from the file): Gwyddion `.gwy`; Bruker/NanoScope `.spm`, `.001`… (through
  [pySPM](https://github.com/scholi/pySPM)); ISO 25178-71 `.sdf` (binary and ASCII); ASCII height matrices
  (Gwyddion export headers recognised); XYZ text. Text files without dimensions are refused unless the scan
  size is given, so that wrong lateral units never pass silently.
- **Levelling:** least-squares plane, second-order polynomial, optional median row alignment.
- **Filters (off by default):** ISO 16610-61 Gaussian L-filter (waviness) and S-filter (noise).
- **ISO 25178-2 parameters:** height Sa, Sq, Ssk, Sku, Sp, Sv, Sz, S10z; spatial Sal, Str, Std (ACF
  threshold 0.2); hybrid Sdq, Sdr.
- **Spectral and scaling analysis:** radial PSD normalised so that ∫PSD·2πf df = Sq²; Hurst exponent H and
  fractal dimension Df = 3 − H from a log-spaced fit in a user-adjustable band; HHCF with roughness exponent α
  and correlation length ξ.
- **Grains:** Otsu or fixed threshold plus watershed; count, density, equivalent diameter, circularity;
  grains cut by the image edge reported separately.
- **Reports:** A4 PDF (English or Arabic, right-to-left), 300 dpi figure, CSV tables. A *sample source*
  field and a table comparing the tool's values with published values are printed when given.

## Installation

```bash
# from a clone of this repository:
pip install .
pip install ".[test]"                        # + pytest and gwyfile, to run the tests
```

Python ≥ 3.10. Bruker/NanoScope files need pySPM, which supports Python 3.10–3.12 only;
every other format also works on newer Python versions. Dependencies (installed automatically): NumPy, SciPy, Matplotlib, scikit-image, pySPM,
arabic-reshaper, python-bidi.

## Usage

### Command line

```bash
afm-surface-analyzer sample.gwy --pdf report.pdf
afm-surface-analyzer scan.001 --level poly2 --align-rows --l-cutoff 2 --pdf report_ar.pdf --lang ar
afm-surface-analyzer matrix.txt --scan-size 3 --z-unit m --csv tables.csv
afm-surface-analyzer a.sdf b.sdf --source "Knehr et al. 2021" --source "same wafer, edge" --pdf both.pdf
```

`afm-surface-analyzer --help` lists all options (levelling, filters, grain threshold, report language).
`python -m afm_surface_analyzer` is equivalent.

### Python

```python
import afm_surface_analyzer as afm

d = afm.read_file("sample.gwy")                    # AFMData: z in nm, dx, dy in µm
res = afm.analyze(d, level="plane", l_cutoff_um=0)  # dict of results
print(res["height"]["Sq"], res["hybrid"]["Sdq"], res["psd"]["fit"]["H"])
for symbol, value, unit, meaning in afm.parameter_table(res):
    print(symbol, afm.fmt(value), unit, meaning)
afm.build_pdf_report("report.pdf", [res], lang="en")
```

See [`docs/usage.md`](docs/usage.md) for the result dictionary and every option, and
[`docs/parameters.md`](docs/parameters.md) for the definitions and algorithms.
A runnable example is in [`examples/quickstart.py`](examples/quickstart.py).

### Colab notebook

Open `notebook/AFM_Surface_Analyzer_V2.1.ipynb` in Google Colab, run the cells, upload one or more files,
choose the processing and press **Analyze**. The notebook cell is `core.py` verbatim
(`python notebook/build_notebook.py` regenerates it).

### Windows desktop app

Build `AFM_Surface_Analyzer.exe` with
`pip install ".[exe]"` and `python packaging/build_exe.py`. From a Python install, `afm-surface-analyzer-gui`
starts the same app.

## Tests and validation

```bash
pytest
```

The suite (about 60 tests) covers analytic surfaces (sinusoidal grating, tilted plane, self-affine surfaces
with H = 0.3/0.5/0.8, band-limited surfaces with exact rms slope, isolated and touching grains), every reader,
the eight sample files in `tests/data` with their answer key, the reports and CLI, real published datasets in
`validation/published-data`, and the Colab notebook end to end. A cross-check against Gwyddion runs
automatically when Gwyddion 2.x is installed on Windows and is skipped otherwise.
Results are summarised in [`docs/validation.md`](docs/validation.md).

## How this software was written (AI disclosure)

All source code in this repository, in every version, was written by generative AI, not by hand. The current version
was written with Claude models (Anthropic) through Claude Code, which also wrote the tests and the documentation. The
maintainer of [phy-lab.com](https://phy-lab.com) directed the work, set the method of analysis, supplied the
scientific references and reviewed the results. The checks listed above are there so that you can verify the tool
yourself; please report anything that looks wrong.

## Contributing and support

Bug reports, questions and pull requests are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md) and the
[Code of Conduct](CODE_OF_CONDUCT.md). Please open an issue for support questions.

## Citation

If you use the software, please cite it as described in [CITATION.cff](CITATION.cff) (GitHub shows a
"Cite this repository" button).

## Licence

Code: [MIT](LICENSE). The sample datasets in `validation/published-data` are redistributed under their
original CC BY 4.0 licences (see the README there). The phy-lab.com name and logo in
`src/afm_surface_analyzer/assets` identify the project and are not licensed for use as a mark by others.
The Tosh A typeface used for the branded report on phy-lab.com is not distributed here; without it the
report uses DejaVu Sans.
