# Usage

## Reading files

```python
import afm_surface_analyzer as afm
d = afm.read_file("scan.001")                         # Bruker
d = afm.read_file("matrix.txt", scan_size_um=3.0, z_unit="m")
d = afm.read_afm("name.gwy", raw_bytes)               # from bytes (e.g. an upload)
```

`AFMData` attributes: `z` (2-D array, nm), `dx`, `dy` (µm per pixel), `nx`, `ny`, `size` (µm), `channel`,
`notes` (what the reader did, e.g. which channel and unit), `source` (free text printed in the report) and
`published` (values to compare with, see below).

| Format | Extension | Notes |
|---|---|---|
| Gwyddion native | `.gwy` | first height-like channel; units from the file |
| Bruker / NanoScope | `.spm`, `.001`, `.002`, … | via pySPM; channel *Height Sensor*, *Height*, *Z Sensor* or *Topography* |
| ISO 25178-71 SDF | `.sdf` | binary (`bBCR`) and ASCII (`aBCR`) |
| ASCII matrix | `.txt`, `.asc`, `.csv` | Gwyddion export headers (`Width`, `Height`, `Value units`) recognised |
| XYZ | `.xyz`, `.txt` | three columns; grid and units inferred, notes record the inference |

A text file without lateral dimensions raises `ValueError` unless `scan_size_um` is given. When the height
unit is not in the file and not given, it is inferred from the magnitude and the inference is recorded in
`notes` and printed in the report.

## Analysis options

`afm.analyze(d, **options)` with:

| Option | Default | Meaning |
|---|---|---|
| `level` | `"plane"` | `"plane"`, `"poly2"` or `"none"` |
| `align_rows` | `False` | median row alignment |
| `l_cutoff_um` | `0` | L-filter cut-off λc (0 = off) |
| `s_cutoff_um` | `0` | S-filter cut-off λs (0 = off) |
| `psd_fit` | `(0.02, 0.25)` | Hurst fit band, fractions of the Nyquist frequency |
| `grains` | `True` | run the grain analysis |
| `grain_threshold` | `"otsu"` | or a number: % of the height range |
| `min_grain_px` | `9` | smallest grain kept |
| `exclude_border` | `True` | leave edge grains out of the statistics |

## Result dictionary

| Key | Content |
|---|---|
| `height` | Sa, Sq, Ssk, Sku, Sp, Sv, Sz, S10z |
| `spatial` | Sal, Str, Std |
| `hybrid` | Sdq, Sdr |
| `psd` | `f`, `psd`, `fit` (`H`, `Df`, `slope`, `r2`, `f_lo`, `f_hi`, `ok`, `note`) |
| `hhcf` | `r`, `h`, `alpha`, `xi`, `plateau`, `r_fit` |
| `grains` | `count`, `n_border`, `density_um2`, `d_mean`, `d_median`, `d_std`, `coverage`, `rows`, `labels`, `threshold_nm` |
| `acf` | 2-D ACF and decay length per direction |
| `bearing` | material ratio and heights |
| `z`, `steps`, `warnings`, `opts`, `data` | processed surface, processing log, warnings, options, input |

Helpers: `parameter_table(res)` → rows (symbol, value, unit, meaning); `tables_csv(res)` → CSV text;
`make_figure(res)` → Matplotlib figure; `build_pdf_report(path, [res, ...], lang="en"|"ar")`.

## Comparing with published values

```python
d.source = "Knehr et al. (2021), J. Vac. Sci. Technol. A 39, 052401"
d.published = [dict(param="Sq", value=0.818, unit="nm", note="Rq at y = -37.5 mm")]
res = afm.analyze(d)
afm.build_pdf_report("report.pdf", [res])     # adds a comparison table with a verdict per row
```

## Command line

```
afm-surface-analyzer FILE [FILE ...] [--level {plane,poly2,none}] [--align-rows]
    [--l-cutoff UM] [--s-cutoff UM] [--scan-size UM] [--z-unit {nm,um,m,a}]
    [--grain-threshold otsu|PERCENT] [--no-grains] [--source TEXT ...]
    [--pdf PATH] [--lang {en,ar}] [--csv PATH]
```
