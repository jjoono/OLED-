# Session 2026-12-03 set — TAPC, TcTa, B3PYMPM, Cs2CO3, LiF, ZnS on Si

`scripts/sj_261203/` fits nine CompleteEASE exports (one .xlsx per film, sheets
Psi / Delta), 65 / 70 / 75°, 192–1688 nm, fitted 210–1000 nm.

```bash
export SJ_DIR=/path/to/261203          # the nine .xlsx
export ELLIPS_DATA=/path/to/data       # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/sj_261203
python sj_load.py; python sj_fit.py; python sj_report.py
SJ_OFFSET=0 python sj_fit.py           # sensitivity: without the angle offset
```

## Bare Si first: an angle offset

Bare Si with only the native oxide free: 3.07 nm, MSE 16.1. With one offset
common to the three angles: **+0.43 ± 0.01°**, oxide 2.82 nm, MSE 8.2 (fitted
per angle: 0.435 / 0.427 / 0.426°). Left free on the films it comes out at
0.56–0.61° and lowers their transparent-range MSE 3–4×. The offset and the
oxide of the bare wafer are held for every film. It matters: without it the
indices of the thin films are 0.03–0.10 higher (table below).

## Results

| film | model | d (nm) | MSE | s = out-of-plane (ε−1) / in-plane | n 450 / 550 / 633 (in-plane) | k | without offset: d, n(550) |
|---|---|---|---|---|---|---|---|
| TAPC | uniaxial | 37.5 | 2.8 (iso 4.0) | 0.92 | 1.704 / 1.663 / 1.647 | 0 above 400 nm; 310 nm band | 35.6, 1.735 |
| TcTa | uniaxial | 37.0 | 3.6 (iso 12.5) | 0.83 | 1.847 / 1.782 / 1.758 | 0 above 413 nm; 240 nm band | 35.6, 1.841 |
| B3PYMPM | uniaxial | 34.7 | 4.5 (iso 35.1) | 0.63 | 1.856 / 1.800 / 1.778 | 0 above 428 nm; 253 nm band | 33.2, 1.864 |
| Cs2CO3 | isotropic | 36.7 | 7.3 | (0.92: MSE 6.2) | 1.441 / 1.432 / 1.428 | 0 above 300 nm | 33.7, 1.529 |
| LiF 1 | uniaxial | 96.8 | 7.1 (iso 15.3) | 0.95 | 1.350 / 1.348 / 1.347 | 0 | 94.4, 1.363 |
| LiF 2 | uniaxial | 94.4 | 6.5 (iso 15.6) | 0.95 | 1.351 / 1.350 / 1.349 | 0 | 92.0, 1.365 |
| ZnS 1 | graded + 2.5 nm roughness | 80.9 | 2.1 | g = +0.13 | 2.567 / 2.478 / 2.437 | 0.113 / 0.061 / 0.043 | 83.6, 2.422 |
| Zn 2 (ZnS 2) | graded + 3.0 nm roughness | 80.3 | 1.9 | g = +0.13 | 2.572 / 2.483 / 2.442 | 0.118 / 0.064 / 0.045 | 83.0, 2.427 |

- **B3PYMPM** repeats the 261201 result on another instrument geometry
  (s = 0.63, 253–257 nm band, in-plane n(550) 1.80 against 1.81).
- **ZnS absorbs through the visible** (k = 0.06 at 550 nm, 0.02 at 800 nm).
  With absorption only above 3.0 eV, as for the 261125 ZnS films (k = 0 there),
  the best MSE is 29; allowed from 1.3 eV it is 2. The film is also graded:
  (ε − 1) 13 % below the mean at the top, 13 % above at the bottom (homogeneous
  with roughness: MSE 13.7). Not the same material as the 261125 ZnS
  (n(550) 2.36, transparent) — off-stoichiometric ZnS would look like this.
- **LiF**: n = 1.35, below bulk LiF (1.39): a film ~10 % less dense. The weak
  anisotropy halves the MSE; an isotropic reading is n(550) = 1.344, 97.4 /
  95.0 nm.
- **Cs2CO3** was measured in air: n = 1.43 is whatever the film has become.
- The thicknesses of the 35 nm films are tied to the index and the anisotropy
  (three angles, no interference fringe): the ± of the fit (0.1 nm) is not the
  real uncertainty; the offset alone moves them by 1.5–3 nm.

Outputs (not committed): `sj_fits.json`, `nk_<film>.csv` (n_o, k_o, n_e, k_e;
for ZnS the depth-mean index), `sj_nk.png`, `sj_fit.png`, and from
`sj_xlsx.py` one worksheet with every film (`sj_nk_summary.xlsx`).
