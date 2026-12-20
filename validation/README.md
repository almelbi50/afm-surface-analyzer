# Validation scripts and results

| File | What it is |
|---|---|
| `compare_gwyddion.py` | runs the tool and Gwyddion on `tests/data/0*` and `published-data/P*`; writes `comparison.csv` and `comparison.json` |
| `gwy_ctypes.py` | minimal ctypes bridge to the Gwyddion 2.x libraries on Windows (no pygwy needed); set `GWYDDION_DIR` if Gwyddion is not in `C:\Program Files\Gwyddion` |
| `sdq_truth.py` | Sdq on band-limited surfaces with an exactly known rms slope, tool vs Gwyddion |
| `comparison.csv`, `comparison.json` | results of `compare_gwyddion.py` for version 2.1 |
| `UNCD-PSD-all-scans.png` | radial PSD of the UNCD scans of all sizes |
| `published-data/` | the real datasets and their references and licences |

Summary: [`../docs/validation.md`](../docs/validation.md).
