# Session 2026-12-15 — ZrO2 films on Si (fifteen pieces)

`scripts/zro2_261215/` fits `Xiao_ZrO2_<a>_<b>.xlsx` (a = 1..3, b = 1..5):
CompleteEASE exports, 45 / 55 / 65 / 75°, 245.8–1688 nm, fitted 246–1000 nm.
Expected thickness 50–70 nm.

```bash
export ZRO2_DIR=/path/to/Xiao_ZrO2      # the fifteen .xlsx
export ELLIPS_DATA=/path/to/data        # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/zro2_261215
python zr_load.py; python zr_fit.py; python zr_mod.py; python zr_report.py
```

Structure: Si / native oxide 1.5 nm (fixed) / ZrO2 / roughness layer (50 %
ZrO2 + 50 % void).

| film | ZrO2 (nm) | roughness (nm) | MSE | n 450 / 550 / 633 | k(300) |
|---|---|---|---|---|---|
| 1_1 | 65.5 | 9.8 | 14.2 | 2.160 / 2.126 / 2.111 | 0.010 |
| 1_2 | 65.3 | 9.8 | 11.4 | 2.158 / 2.124 / 2.109 | 0.009 |
| 1_3 | 59.4 | 6.5 | 6.0 | 2.157 / 2.122 / 2.107 | 0.006 |
| 1_4 | 59.1 | 6.6 | 6.5 | 2.160 / 2.125 / 2.110 | 0.007 |
| 1_5 | 61.8 | 8.1 | 6.2 | 2.164 / 2.130 / 2.115 | 0.009 |
| 2_1 | 66.7 | 9.4 | 12.3 | 2.144 / 2.112 / 2.098 | 0.008 |
| 2_2 | 63.4 | 8.8 | 9.6 | 2.153 / 2.120 / 2.105 | 0.009 |
| 2_3 | 62.4 | 6.2 | 12.3 | 2.144 / 2.110 / 2.095 | 0.007 |
| 2_4 | 61.4 | 6.5 | 12.0 | 2.149 / 2.115 / 2.100 | 0.009 |
| 2_5 | 63.1 | 8.2 | 8.8 | 2.152 / 2.120 / 2.107 | 0.007 |
| 3_1 | 66.9 | 9.8 | 11.0 | 2.149 / 2.119 / 2.106 | 0.008 |
| 3_2 | 67.1 | 9.5 | 15.7 | 2.156 / 2.122 / 2.106 | 0.010 |
| 3_3 | 60.5 | 6.8 | 11.0 | 2.157 / 2.122 / 2.107 | 0.010 |
| 3_4 | 59.3 | 6.2 | 6.0 | 2.155 / 2.121 / 2.106 | 0.007 |
| 3_5 | 63.3 | 7.8 | 5.6 | 2.152 / 2.119 / 2.105 | 0.008 |

- **Thickness is unique**: every thickness from 20 to 200 nm imposed in the
  transparent range gives one minimum per film.
- **The roughness layer is needed**: without it MSE 17–38, with it 6–16. It
  grows with the film (6 nm at 59 nm, 10 nm at 67 nm). ZrO2 + half the
  roughness: 62–72 nm, mean 67.
- **One material**: n(550) = 2.121 ± 0.005 over the fifteen films (series 2
  about 0.006 lower); k = 0 above 450 nm, a weak tail k ≈ 0.005–0.01 at
  300–400 nm, the band edge is beyond the range (> 5 eV).
- Tried and not needed (MSE change < 2 %, four films): depth grading, free
  void fraction of the roughness layer, anisotropy, angle offset, a porous
  transition layer. A free interface oxide comes out at 1.3–5.7 nm with small
  gain: not determined, left at 1.5 nm.
- What is left in the thicker films (MSE 11–16) sits at 75° and below 300 nm,
  where the depolarization is 2–3 %: scattering from the rough surface, which
  this model has no term for.

## .mod files

`zr_mod.py` refits each film as a Gen-Osc material — Einf + UV pole + 5
Gaussians, absorption above 450 nm penalised to zero — and writes
`ZrO2_<film>_<d>nm_rough<r>nm_on_NTVE15A_Si_GenOsc.mod`: SI_JAW / NTVE_JAW
15 Å / ZrO2 Gen-Osc / Roughness. Thickness and roughness are free in the
file; oscillator parameters that the data do not determine (most of the
Gaussians: the absorption is weak and mostly outside the range) are written
with their fit flag off. Each file was parsed back and re-scored: the same
MSE as the fit, within 0.01, for all fifteen. The Gen-Osc index differs from
the dense-basis fit by ≤ 0.004 in n and k.

Outputs (not committed): `zro2_fits.json`, `mod_zro2/*.mod`,
`mod_zro2/mod_check.json`, `nk_ZrO2_<film>.csv`, `zro2_summary.csv`,
`zro2_nk.png`, `zro2_fit.png`.

## Is the roughness layer thickness non-uniformity inside the beam? (`zr_nonuni.py`)

The pieces are 5 × 5 mm and their edge and centre differ in thickness; at 75°
the beam footprint is of the size of the piece. A thickness spread inside the
beam adds intensities, so it depolarizes (N² + C² + S² < 1) where the response
depends steeply on thickness; a roughness layer adds fields and does not. The
films were refitted against N, C, S × √(1 − measured depolarization):

| model | MSE, range over the 15 films |
|---|---|
| roughness layer only | 7.5–20.1 |
| thickness spread only | 17.0–36.0 |
| both | 6.0–14.2 |

- The spread cannot stand in for the roughness layer (MSE 2–2.5× worse), and
  with both in the model the roughness layer does not move (9.8 → 9.6 nm,
  6.6 → 6.6 nm): the two are told apart.
- The spread is real as well: 1.8–3.6 % of the thickness (1 σ; 1.1–2.3 nm),
  it reproduces the measured depolarization (correlation 0.81–0.97 over all
  wavelengths and angles; below 350 nm 3.2 % measured against 2.6 % for 1_1,
  0.0 against 0.3 % for 1_3) and it is what was left over at 75° and in the UV.
- Thickness and index barely change (d within 0.4 nm, n(550) lower by
  0.002–0.008).
- The .mod files hold the roughness-only model; in CompleteEASE the spread is
  "Thickness Non-uniformity" with "Include Depolarization Data" on.
