"""AFM Surface Analyzer: ISO 25178 areal roughness, spectral (PSD, HHCF) and grain analysis of
atomic force microscopy height maps, with a bilingual (English/Arabic) PDF report.

Quick start::

    import afm_surface_analyzer as afm
    d = afm.read_file("sample.gwy")
    res = afm.analyze(d)
    print(res["height"]["Sq"], res["psd"]["fit"]["H"])
    afm.build_pdf_report("report.pdf", [res], lang="en")
"""
import os as _os

from .core import (VERSION, AFMData, read_afm, level, gaussian_lowpass, preprocess, height_parameters,
                   hybrid_parameters, acf_2d, spatial_parameters, psd_radial, fractal_from_psd, hhcf, grains,
                   bearing_curve, analyze, parameter_table, tables_csv, make_figure, build_pdf_report,
                   comparison_rows, fmt, main)

__version__ = VERSION
__all__ = ["VERSION", "__version__", "AFMData", "read_afm", "read_file", "level", "gaussian_lowpass", "preprocess",
           "height_parameters", "hybrid_parameters", "acf_2d", "spatial_parameters", "psd_radial",
           "fractal_from_psd", "hhcf", "grains", "bearing_curve", "analyze", "parameter_table", "tables_csv",
           "make_figure", "build_pdf_report", "comparison_rows", "fmt", "main"]


def read_file(path, scan_size_um=None, z_unit=None):
    """Read an AFM file from disk (convenience wrapper around :func:`read_afm`)."""
    with open(path, "rb") as fh:
        return read_afm(_os.path.basename(path), fh.read(), scan_size_um, z_unit)
