# Validation

Version 2.1. Three independent checks: surfaces with analytic answers, the same files processed by
Gwyddion, and real measurements whose roughness was published. Everything below is reproduced by
`pytest` (the Gwyddion part only where Gwyddion is installed) and by the scripts in `validation/`.

## 1. Surfaces with known answers

| Surface | Checked | Result |
|---|---|---|
| Sinusoidal grating, A = 10 nm, λ = 0.5 µm | Sa = 2A/π, Sq = A/√2, Ssk = 0, Sku = 1.5, Sz = S10z = 2A, Sdq, Sdr, Sal, Std = 90° | all within 0.5–3 % (2° for Std) |
| Same grating + tilt | Sq after plane levelling | within 1 % |
| Self-affine, H = 0.3, 0.5, 0.8 (512², σ = 5 nm) | H from the PSD; Sq; Parseval ∫PSD·2πf df = Sq² | H within ±0.05; Sq within 2 % |
| Band-limited sums of plane waves with exact rms slope | Sdq | −0.8, −0.1, −2.6, −5.3 % for highest frequency 0.1, 0.3, 0.6, 0.9 of Nyquist (identical to Gwyddion: the residual is the finite-difference limit) |
| 40 isolated spherical caps | grain count; equivalent diameter at the threshold height | 40/40; within 3 % |
| ~150 touching caps (hexagonal packing) | grain count after watershed | within ±2 |
| ISO 16610-61 Gaussian filter | transmission at the cut-off | 50 % ± 2 % |
| 8 sample files in `tests/data` (gwy, matrix, XYZ, no-size text, bow + line steps, roughness on waviness) | answer key `tests/data/truth.json` | all pass |

## 2. Cross-check with Gwyddion

Gwyddion 2.x libraries were called directly from Python (`validation/gwy_ctypes.py`), so Gwyddion read the
files with its own loaders and computed the statistics with its own functions. 15 files: the 8 synthetic
samples and 7 published scans (P1–P7). Both programs used the same least-squares plane levelling and no
filter. Script: `validation/compare_gwyddion.py`; raw results: `validation/comparison.csv`.

| Item | Result |
|---|---|
| File reading (12 files Gwyddion opens unattended: gwy, header text, XYZ, SDF, 5 Bruker) | heights and scan sizes identical (max \|Δz\| < 10⁻⁴ Sq) |
| Sa, Sq, Ssk, Sku, Sp, Sv, Sz | identical (largest relative difference 5 × 10⁻⁹ %) |
| Sdq | identical (largest difference 0.006 %) |
| Sdr | within 0.72 % |
| Hurst exponent from the radial PSD, same band and fit | agree on real data (UNCD 1 µm: 0.969 vs 0.994; 5 µm: 0.602 vs 0.599); on the two synthetic surfaces with known H our value is closer (0.542 vs 0.560 for H = 0.5; 0.805 vs 0.890 for H = 0.8) |

Version 2.0 computed Sdq with central differences, which damp 2–3 px detail and underestimated the slope
(by up to a factor of 2 on a sub-nanometre film). This comparison led to version 2.1, which uses Gwyddion's
discretisation (forward differences; four triangles per cell for Sdr) and is now more accurate against the
analytic slope test above.

Not compared: Sal, Str, Std (Gwyddion has no ISO 0.2-threshold function; checked on analytic surfaces) and
grains (segmentation methods differ by design).

## 3. Published measurements

| Dataset | Published | This tool | Verdict |
|---|---|---|---|
| ALD NbN film, FRT MicroProf AFM, 5 × 5 µm², `.sdf` (Knehr et al., 2021) | Rq = 0.818 nm at y = −37.5 mm | Sq = 0.833 nm (plane), 0.832 nm (poly2), 0.824 nm (mean per-line Rq) | agrees (+0.7 to +1.8 %) |
| Ultrananocrystalline diamond, Bruker Dimension, 27 scans 0.1–5 µm (Gujrati et al., 2021) | H = 0.74 ± 0.05 (variable-bandwidth method, AFM + TEM) | spectra of all scan sizes overlap on one curve; H = 0.50–0.88 depending on the fit band above 40 nm; 0.60 for the 5 µm scan alone | consistent, not number-for-number: the published value uses a different method and TEM data |

All 27 Bruker files were read without error with their published scan sizes. The overlap of the spectra
from five scan sizes (figure `validation/UNCD-PSD-all-scans.png`) checks the PSD normalisation and the units
read from the Bruker headers. On the 0.1–0.5 µm scans the default band lies at short wavelengths where the
spectrum steepens (tip convolution, q⁻⁴ region noted in the original paper), and H > 1 is reported in
brackets without a fractal dimension, as intended.
