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

## Processes 2 and 3 of the large ZrO2 pieces, and process against position (2026-12-23)

Ten more files, `Xiao_largeZrO2_2_1..5` and `_3_1..5`, fitted with the same
model (`XO_FILMS` selects the names; `zr_large_compare.py` does the
comparison). Process 1 was refitted alongside as a check and reproduces the
table above to the last digit.

| ZrO2 (nm) / roughness layer (nm) / n(550) | pos. 1 | pos. 2 | pos. 3 | pos. 4 | pos. 5 |
|---|---|---|---|---|---|
| process 1 | 64.4 / 8.8 / 2.122 | 63.8 / 8.5 / 2.123 | 59.4 / 6.7 / 2.126 | 59.8 / 6.8 / 2.126 | 63.2 / 8.0 / 2.124 |
| process 2 | 61.7 / 7.6 / 2.121 | 61.3 / 7.4 / 2.122 | 59.6 / 5.6 / 2.118 | 58.1 / 5.3 / 2.122 | 59.6 / 6.6 / 2.123 |
| process 3 | 59.5 / 5.9 / 2.125 | 58.7 / 5.8 / 2.126 | 53.5 / 4.2 / 2.131 | 52.6 / 4.0 / 2.134 | 56.1 / 4.9 / 2.129 |

MSE 2.5–4.4 for all fifteen; thickness unique for each.

Two-way analysis of variance (process × position, one film per cell):

| | process | position | residual sd |
|---|---|---|---|
| ZrO2 + half the roughness layer | p < 0.0001, 59 % of the variance: 66.0 / 63.3 / 58.6 nm | p = 0.0003, 37 %: 65.6 / 64.9 / 60.3 / 59.5 / 62.9 nm | 1.0 nm |
| roughness layer | p < 0.0001, 63 %: 7.7 / 6.5 / 5.0 nm | p < 0.0001, 36 %: 7.4 / 7.2 / 5.5 / 5.3 / 6.5 nm | 0.13 nm |
| n(550) | p = 0.003, 66 %: 2.124 / 2.121 / 2.129 | p = 0.29 | 0.002 |

- **Position**: the same profile in every process — positions 1 and 2 thickest
  (+3 to +7 % of the process mean), 3 and 4 thinnest (−1 to −7 %), 5 in
  between; the spread within a process is 6–8 nm (10–13 %).
- **Process**: here the processes differ in thickness, 66 → 63 → 59 nm, which
  the 5 × 5 mm set did not show (62.2 / 63.4 / 63.4 nm ZrO2 there). Process 1
  agrees between the two sets within 1 nm at every position; processes 2 and 3
  do not, so the large and the small pieces of those are not the same runs, or
  not the same places.
- **Roughness follows thickness** across all fifteen films (correlation 0.97,
  about 0.4 nm of roughness layer per nm of film, 4.0 nm at 52.6 nm to 8.8 nm
  at 64.4 nm), with a residual of 0.13 nm: one growth law, whatever the
  process or the position.
- **Index**: higher for the thinner films (process 3: 2.129; correlation with
  thickness −0.76), a difference of 0.008 at most.

The session container was replaced before this run, and the lab's template
with it; the SI_JAW / NTVE_JAW tables and the file frame were rebuilt from one
of the .mod files written earlier (same tables), which the refit of process 1
confirms.
