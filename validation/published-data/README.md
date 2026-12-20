# Published AFM datasets used for validation

These real measurements are redistributed unchanged (P2 is a crop of P1's dataset as published with the
paper's Fig. 1c) under their original **CC BY 4.0** licences. Cite the original papers and datasets when you
use them.

## NbN thin film (P1, P2)

Knehr, E., Ziegler, M., Linzen, S., Ilin, K., Schanz, P., Plentz, J., Diegel, M., Schmidt, H., Il'ichev, E.,
& Siegel, M. (2021). Wafer-level uniformity of atomic-layer-deposited niobium nitride thin films for quantum
devices. *Journal of Vacuum Science & Technology A, 39*(5), 052401. https://doi.org/10.1116/6.0001126

Data: Zenodo record 6675357, CC BY 4.0. https://zenodo.org/records/6675357

| File | Content | Settings |
|---|---|---|
| `P1_NbN_Knehr2021_5um.sdf` | 5 × 5 µm², 1024 × 1024, FRT MicroProf AFM (non-contact), y = −37.5 mm | plane levelling |
| `P2_NbN_Knehr2021_crop_3um_z-in-m.txt` | 3 × 3 µm² crop, height matrix in metres, no dimensions | `--scan-size 3 --z-unit m` |

Published: Rq = 0.818 nm at this position (wafer mean 0.82 nm).

## Ultrananocrystalline diamond (P3–P7)

Gujrati, A., Sanner, A., Khanal, S. R., Moldovan, N., Zeng, H., Pastewka, L., & Jacobs, T. D. B. (2021).
Comprehensive topography characterization of polycrystalline diamond coatings. *Surface Topography:
Metrology and Properties, 9*(1), 014003. https://doi.org/10.1088/2051-672X/abe71f

Data: Gujrati, A., Khanal, S. R., Pastewka, L., & Jacobs, T. D. B. (2020). *Ultrananocrystalline diamond
(UNCD)* [Data set]. contact.engineering. https://doi.org/10.57703/ce-8sc7t (CC BY 4.0)

Bruker Dimension, tapping mode, one position, 512 × 512, scan sizes 0.1, 0.25, 0.5, 1 and 5 µm
(`P3` … `P7`). Settings: plane levelling, no row alignment (row alignment removes real roughness here).

Published: Hurst exponent H = 0.74 ± 0.05 from all scan sizes and TEM, variable-bandwidth method.
