"""Analyse one of the bundled sample files and write an English and an Arabic report.

    python examples/quickstart.py
"""
import os

import afm_surface_analyzer as afm

here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, "..", "tests", "data", "02_selfaffine_H0.5_matrix_m.txt")

d = afm.read_file(path)
print(f"{d.name}: {d.nx} x {d.ny} px, {d.size[0]:.3g} x {d.size[1]:.3g} um")
print("reader notes:", d.notes)

res = afm.analyze(d, level="plane")
for symbol, value, unit, meaning in afm.parameter_table(res):
    print(f"  {symbol:<9}{afm.fmt(value):>12} {unit:<6} {meaning}")
for w in res["warnings"]:
    print("  !", w)

afm.build_pdf_report("quickstart_report_en.pdf", [res], lang="en")
afm.build_pdf_report("quickstart_report_ar.pdf", [res], lang="ar")
with open("quickstart_tables.csv", "w", encoding="utf-8-sig") as fh:
    fh.write(afm.tables_csv(res))
print("wrote quickstart_report_en.pdf, quickstart_report_ar.pdf, quickstart_tables.csv")
