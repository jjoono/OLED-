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
| TcTa | uniaxial | 37.0 | 3.6 (iso 12.5) | 0.83 | 1.847 / 1.782 / 1.758 | 0 above 380 nm; 240 nm band | 35.6, 1.841 |
| B3PYMPM | uniaxial | 34.7 | 4.5 (iso 35.1) | 0.63 | 1.856 / 1.800 / 1.778 | 0 above 380 nm; 253 nm band | 33.2, 1.864 |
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

Outputs (not committed): `sj_fits.json`, `nk_<film>.csv` (n_o, k_o, n_e, k_e, and
the isotropic equivalent n_iso, k_iso from ε_iso = (2 ε_o + ε_e) / 3;
for ZnS the depth-mean index), `sj_nk.png`, `sj_fit.png`, and from
`sj_xlsx.py` one worksheet with every film (`sj_nk_summary.xlsx`).

## Against a CompleteEASE fit of the same files (`sj_compare.py`)

A CompleteEASE result (n,k table at 1 nm, thickness, roughness, oxide 2.6 nm;
path in `SJ_CE_TSV`) was put into the same stack and scored on the data.

| film | CE: d, n(550), k(550), MSE | this fit: d, n(550), k(550), MSE | CE n,k scored here, 210–1000 nm |
|---|---|---|---|
| TAPC | 36.2, 1.725, 0.001, 12.1 | 37.5, 1.663, 0, 2.8 | 11.7 |
| TcTa | 35.1, 1.846, 0, 14.6 | 37.0, 1.782, 0, 3.6 | 13.6 |
| B3PYMPM | 36.8, 1.750 / 1.485, 0, 4.8 | 34.7, 1.800 / 1.553, 0, 4.5 | 24.5 |
| Cs2CO3 | 40.5, 1.374, 0.031, 10.8 | 36.7, 1.432, 0, 7.3 | 21.2 |
| LiF 1 / 2 | 96.4 / 94.0, 1.338, 0.021, 8.2 | 96.8 / 94.4, 1.348, 0, 7.1 / 6.5 | 52 / 55 |
| ZnS 1 / 2 | 88.8 / 88.5 (+2.8 / 3.4 rough), 2.343, 0.126, 3.9 | 80.9 / 80.3 (+2.5 / 3.0), 2.478, 0.061, 2.1 / 1.9 | 35 / 38 (4.4 with a 6 % grading) |

- TAPC, TcTa: the CE result is reproduced (MSE 11.7 / 13.6 against its 12.1 /
  14.6) and equals this fit **without** the angle offset and without
  anisotropy (1.735, 35.6 nm; 1.857, 34.5 nm). The difference is those two.
- Cs2CO3, LiF: the CE fit has k = 0.02–0.03 through the visible and NIR where
  these films are transparent, and for LiF an index that rises with wavelength
  above 450 nm. Here k is zero there and the misfit goes to the angle offset
  (and for LiF to a weak anisotropy).
- B3PYMPM: same picture in both (in-plane > out-of-plane by 0.25–0.27); the
  CE out-of-plane k is negative between 284 and 326 nm (down to −0.41).
- ZnS: both absorb in the visible; CE has twice the k and an index that turns
  upward beyond 760 nm, with 8 nm more thickness.
- For B3PYMPM, Cs2CO3, LiF and ZnS the tabulated n,k do not reproduce the CE
  MSE in the plain stack: that fit used something not in the table (grading,
  angle offset, a different range or oxide).

## The bare wafer is not a reliable reference: substrate varied

Reported from the lab: the bare Si of this set is in poor condition, so what
it gives (oxide 2.8–3.1 nm, the +0.43° offset) cannot simply be carried to the
films, and whatever is wrong with the substrate ends up in the film
parameters. All films refitted with the oxide imposed at 1.5 / 2.6 / 4.0 nm
and the offset at 0 / +0.43° (`SJ_OX`, `SJ_OFFSET`):

| film | d (nm), range | n(550), offset 0 → +0.43° | what does not move |
|---|---|---|---|
| TAPC | 34.5–38.8 | 1.737 → 1.663 | k; anisotropy only with the offset (s 1.01 → 0.93) |
| TcTa | 34.6–38.4 | 1.840 → 1.783 | uniaxial, s 0.83–0.90 |
| B3PYMPM | 32.2–36.0 | 1.864 → 1.800 | uniaxial, s 0.62–0.68 (isotropic: MSE 28–36) |
| Cs2CO3 | 32.9–37.6 | 1.521–1.541 → 1.418–1.447 | — (least determined film) |
| LiF 1 / 2 | 93.5–98.1 / 91.1–95.7 | 1.363 → 1.348 | n within ±0.01 |
| ZnS 1 / 2 | 79.7–85.2 / 79.1–84.5 | 2.422 → 2.478, k 0.084 → 0.062 | grading g = 0.12–0.14, visible absorption |

- The oxide trades almost 1:1 against the film thickness (+1 nm oxide, about
  −1 nm film) and leaves the index alone; the offset moves the index.
- So: thicknesses of the ~35 nm films ±2 nm, their n(550) ±0.03–0.05 (Cs2CO3
  ±0.06); LiF and ZnS are thick enough to be much less affected.
- Substrate-independent findings: B3PYMPM strongly uniaxial, TcTa weakly, ZnS
  graded and absorbing, band positions.

**ZnS grading.** Not assumed; it is what these two pieces ask for: homogeneous
MSE 28–32, + roughness 12–15, + grading 1.9–2.9, with g = 0.12–0.14 under all
six substrate assumptions. The 261125 ZnS films were different: grading there
was a small refinement (g = 0.03, MSE 10.8 → 7.5), n(550) = 2.36 with k = 0,
against 2.42–2.48 with k = 0.06–0.08 here. A graded profile is one description
of a film that is not uniform in depth (a denser, or more absorbing, bottom);
ellipsometry does not tell which.

## Jumps in the B3PYMPM data?

Checked on `B3PYMPM.xlsx` of this set (a `.SE` file of the same name cannot
be read: CompleteEASE's own format is obfuscated). Running 7-point median,
robust local scatter, isolated points only, above 380 nm (`SJ_DESPIKE=1` in
`sj_load.py`):

- 210–1000 nm: 11 of 1497 values jump, all small — Δ at 388, 667, 676, 728,
  730, 744, 763, 866, 880 nm (0.15–0.27°, mostly at 70°) and two Ψ points
  (0.13°). Beyond the fitted range: Δ at 989–992, 1045–1051 nm and above
  1650 nm (0.3–0.7°), and the first three points, 192–196 nm.
- Replacing them changes nothing: MSE 4.49 → 4.48, thickness 34.67 nm,
  s = 0.629 and n,k identical to the third decimal.
- Below 380 nm the data are smooth; a blind outlier test flags the curvature
  of the absorption bands there, which is real (the same at the three angles,
  several points wide). Δ passing through 0/360° near 210 and 320–330 nm is a
  wrap, not a jump.
- What does look jumpy in the result is the fitted n,k at 210–215 nm, the
  first points of the fit range (and the out-of-plane k of the CompleteEASE
  comparison): model, not data.

## k near 430–440 nm in B3PYMPM: the grid's, not the film's

The first version let absorption start at 2.9 eV (428 nm) for B3PYMPM, and the
first Gaussians of the fixed grid left k = 0.002–0.004 at 420–440 nm, isolated
from the band (k = 0 from 380 to 410 nm). With the edge at 3.26 eV (380 nm)
the fit is the same — MSE 4.49, 34.6 nm, s = 0.63, n(550) = 1.800 — and the
bump is gone. The edge is now 380 nm for TAPC, TcTa and B3PYMPM (MSE 2.75,
3.57, 4.49; unchanged), and for the undoped films of the 261201 set, where
the same bump was present (B3 uniaxial MSE 6.35 → 6.52: 3 %, not evidence of
absorption). n,k tables and `sj_nk_summary.xlsx` regenerated.
