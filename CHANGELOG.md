# Changelog

## 2.1.0 (2026-11-18)

- Sdq now uses forward differences between neighbouring pixels and Sdr a four-triangle area per cell, the
  same discretisation as Gwyddion. Central differences (2.0) underestimated slopes with detail of 2–3 px.
- Validation against Gwyddion on 15 files (reading, height parameters, Sdq, Sdr, Hurst exponent).
- Packaged as `afm-surface-analyzer` (src layout, `pyproject.toml`), pytest suite, CI.

## 2.0.0 (2026-11)

- Rewrite of the original Colab tool: readers for Gwyddion, Bruker (pySPM), ISO 25178-71 SDF, ASCII
  matrices and XYZ with real units; ISO 25178-2 height, spatial and hybrid parameters; ISO 16610-61 Gaussian
  filters (off by default); radial PSD with Hurst exponent and fractal dimension; HHCF; grain analysis with
  watershed; branded English/Arabic PDF report with sample source and comparison with published values;
  Colab interface, command line and Windows desktop app.
- Fixed in the original tool: PSD fit that never ran, Sdq/Sdr off by a factor of 1000, a filter applied
  unconditionally that lowered Sq, and a broken Bruker reader.
- Validation on synthetic surfaces with known answers and on two published datasets.
