# Parameters and algorithms

Units throughout: lateral x, y in µm; heights z in nm. All parameters are computed on the surface after
levelling and after the optional filters (the *scale-limited surface* in ISO 25178 terms). The report lists
the processing steps actually applied.

## Pre-processing

| Step | Implementation |
|---|---|
| Plane / 2nd-order levelling | least-squares fit of `1, x, y` (plus `x², xy, y²` for `poly2`) subtracted from the surface |
| Row alignment (optional) | median offset of each scan line, measured on the residual after the background fit; background and offsets refitted for 4 passes so that a tilted or bowed row does not bias its own median |
| S-filter (optional) | ISO 16610-61 areal Gaussian low-pass, transmission `exp(−ln2·λs²·f²)` (50 % at λ = λs), applied in Fourier space with mirror padding |
| L-filter (optional) | the same Gaussian with cut-off λc; its output (the waviness) is subtracted |

No filter is applied by default. When the L-filter is on, the report warns that all parameters describe
only wavelengths shorter than λc.

## ISO 25178-2 parameters

| Symbol | Definition used |
|---|---|
| Sa | mean of \|z − z̄\| |
| Sq | rms of z − z̄ |
| Ssk, Sku | third and fourth standardised moments (Sku = 3 for a Gaussian surface) |
| Sp, Sv, Sz | highest peak, deepest pit, Sz = Sp + Sv |
| S10z | mean of the 5 highest local maxima + mean depth of the 5 deepest local minima; extrema at least 1/50 of the image apart and above 5 % of Sz |
| Sal | shortest lag at which the normalised areal autocorrelation (unbiased, zero-padded) first falls to 0.2, searched over 180 directions in 1° steps |
| Str | Sal divided by the longest such decay length; when the ACF does not decay to 0.2 in some direction inside the image, Str is reported as an upper bound with a warning |
| Std | dominant lay direction (0–180° from x), 90° from the direction of maximum spectral power |
| Sdq | rms gradient from forward differences between neighbouring pixels (heights converted to µm, so Sdq is dimensionless) |
| Sdr | developed interfacial area ratio (%), each cell of four pixels split into four triangles about its mean-height centre |

The Sdq and Sdr discretisations are the same as Gwyddion's, and give identical Sdq and Sdr within 0.7 %
(see [validation](validation.md)).

## Spectral and scaling analysis

- **Radial PSD.** 2-D periodogram with a Hann window, normalised so that ∫∫ PSD dfx dfy = Sq²
  (window power compensated), averaged over rings of width 1/L. Units nm²·µm².
- **Hurst exponent and fractal dimension.** For a self-affine surface PSD ∝ f^−(2H+2). The slope is fitted
  on a logarithmic grid (equal weight per decade) between 2 % and 25 % of the Nyquist frequency by default;
  the band is an option (`psd_fit`). H = (−slope − 2)/2 and Df = 3 − H. When H falls outside (0, 1) the
  surface is not self-affine in that band: H is shown in brackets and Df is not computed.
- **HHCF.** G(r) = ⟨[z(x + r) − z(x)]²⟩ along the fast-scan axis. Roughness exponent α from a fit of
  G ∝ r^2α between 2 px and 30 % of the plateau 2Sq²; correlation length ξ where G(ξ) = 2Sq²(1 − 1/e).

## Grains

The surface (lightly smoothed, σ = 1 px) is thresholded by Otsu's method or at a chosen percentage of the
height range. Touching grains are split by a watershed on the distance map. Grains smaller than 9 px are
ignored; grains cut by the image edge are counted separately and excluded from the size statistics (they
count as half in the density). Reported: count, density (µm⁻²), equivalent diameter (mean, median, sd),
area, height above the threshold, circularity 4πA/P². A warning is printed when the surface does not look
like separate grains on a flat base.

## Bearing (Abbott–Firestone) curve

Material ratio (%) versus height, from the sorted heights.
