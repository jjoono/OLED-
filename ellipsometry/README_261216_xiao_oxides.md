# Session 2026-12-16 — IZO, SiO2, Ta2O5 and ZrO2 films on Si (second Xiao set)

`scripts/xiao_oxides_261216/` fits fourteen CompleteEASE exports
(`Xiao_IZO_3_1..3`, `Xiao_SiO2_2_1..3`, `Xiao_Ta2O5_1_1..3`,
`Xiao_largeZrO2_1_1..5`), 45 / 55 / 65 / 75°, 245.8–1688 nm, fitted
246–1000 nm, each film on its own. No thicknesses were given.

```bash
export XO_DIR=/path/to/Xiao_largeZrO2   # the fourteen .xlsx
export ELLIPS_DATA=/path/to/data        # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/xiao_oxides_261216
python xo_fit.py; python xo_mod.py; python xo_report.py
```

Structure: Si / native oxide 1.5 nm (fixed) / film [/ roughness layer, 50 %
void]. Values below are those of the .mod files (Gen-Osc refit).

| film | thickness (nm) | roughness (nm) | MSE | n 450 / 550 / 633 | absorption |
|---|---|---|---|---|---|
| IZO_3_1 | 107.3 | 1.6 | 4.6 | 2.158 / 2.060 / 2.010 | k(300) 0.41, k(400) 0.03 |
| IZO_3_2 | 106.4 | 2.0 | 4.5 | 2.160 / 2.061 / 2.011 | |
| IZO_3_3 | 107.5 | 1.2 | 4.7 | 2.155 / 2.058 / 2.006 | |
| SiO2_2_1 | 74.7 | — | 4.9 | 1.479 / 1.474 / 1.472 | none |
| SiO2_2_2 | 74.5 | — | 3.8 | 1.478 / 1.473 / 1.470 | |
| SiO2_2_3 | 73.8 | — | 5.0 | 1.480 / 1.476 / 1.474 | |
| Ta2O5_1_1 | 53.5 | — | 5.7 | 2.138 / 2.087 / 2.063 | edge below 270 nm, k(300) 0.004 |
| Ta2O5_1_2 | 51.9 | — | 5.5 | 2.143 / 2.091 / 2.068 | |
| Ta2O5_1_3 | 52.7 | — | 5.3 | 2.125 / 2.075 / 2.052 | |
| largeZrO2_1_1 | 64.4 | 8.8 | 3.1 | 2.154 / 2.122 / 2.108 | k ≈ 0.005 at 280–420 nm |
| largeZrO2_1_2 | 63.8 | 8.5 | 3.3 | 2.157 / 2.123 / 2.108 | |
| largeZrO2_1_3 | 59.4 | 6.7 | 2.5 | 2.159 / 2.126 / 2.111 | |
| largeZrO2_1_4 | 59.8 | 6.8 | 3.1 | 2.159 / 2.126 / 2.111 | |
| largeZrO2_1_5 | 63.2 | 8.0 | 2.8 | 2.157 / 2.124 / 2.109 | |

- **Thickness is unique** for every film (imposed thickness scanned from 5 to
  400 nm in the transparent range: one minimum each).
- **ZrO2 on the larger pieces fits much better** than the 5 × 5 mm pieces of
  the 261215 set: MSE 2.5–3.3 against 6–16, with the same model, the same
  index (n(550) 2.122–2.126 against 2.121 ± 0.005), the same thicknesses per
  position (64 / 64 / 59 / 60 / 63 nm against 65 / 65 / 59 / 59 / 62 nm for
  process 1) and the same roughness layer (6.7–8.8 nm). The depolarization
  below 400 nm is 0.6–0.9 % here against 2–3 % there: the thickness spread
  inside the beam is gone, the roughness layer is not — it is the film's.
- **IZO**: roughness layer 1–2 nm needed (MSE 6–9 → 4.5). The free-carrier
  term is weakly determined below 1000 nm (resistivity 0.08–0.11 mΩ·cm with
  the scattering time running to its bound, 29–40 fs); it shows as the index
  falling to 1.81 at 1000 nm.
- **SiO2**: n(550) = 1.474, about 0.014 above thermal oxide; a roughness or
  graded layer gains ≤ 12 % and is left out.
- **Ta2O5**: homogeneous; a slight grading (top 5 % denser) gains 15–18 % and
  is left out.
- **Weak sub-gap absorption of ZrO2** (k ≈ 0.005): forbidding it raises the
  MSE by 25–50 %, so there is something, but the two bumps the five Gaussians
  draw at 290 and 380 nm are not a band shape to rely on.

## .mod files (`xo_mod.py`)

`<name>_<d>nm[_rough<r>nm]_on_NTVE15A_Si_GenOsc.mod`: SI_JAW / NTVE_JAW 15 Å /
Gen-Osc (Einf + UV pole + Gaussians: IZO 5, ZrO2 5, Ta2O5 4, SiO2 1) [/
Roughness]. For IZO the Drude term is written as the IR pole (same real part
between 246 and 1000 nm; the Drude absorption, k = 0.004 at 1000 nm, is not in
the file). Thickness and roughness free; undetermined oscillator parameters
with the fit flag off. All fourteen parsed back and re-scored: the MSE of the
table, equal to that of the fit within 0.01.

Outputs (not committed): `xo_fits.json`, `mod_xiao/*.mod`,
`mod_xiao/mod_check.json`, `nk_<name>.csv`, `xo_nk.png`, `xo_fit.png`.
