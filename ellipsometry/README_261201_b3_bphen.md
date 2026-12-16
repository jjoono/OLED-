# Session 2026-12-01 — B3 / Bphen and their Cs2CO3-doped films on Si

`scripts/b3_bphen_261201/` fits `B3_Bphen_Cs2CO3.xlsx`: eight films on Si,
45–75° in 5° steps, 245.8–1688.1 nm, fitted 246–1000 nm, native oxide 1.5 nm.
The four undoped sheets (~50 nm) were saved as one "B3" and three "Bphen",
although there are two films of each. The question: which are which.

```bash
export B3_XLSX=/path/to/B3_Bphen_Cs2CO3.xlsx
export ELLIPS_DATA=/path/to/data      # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/b3_bphen_261201
python b3_load.py; python b3_fit.py; python b3_report.py
```

## Which undoped sheets are B3

**`B3_1` and `Bphen_2` are B3; `Bphen_1` and `Bphen_3` are Bphen.** `Bphen_2`
is the mislabelled one. Three independent checks agree:

| check | B3_1 | Bphen_2 | Bphen_1 | Bphen_3 |
|---|---|---|---|---|
| raw data: rms (N,C,S) distance ×1000 to B3_1 / Bphen_1 | 0 / 124 | 24 / 131 | 124 / 0 | 136 / 28 |
| MSE isotropic → uniaxial | 53.2 → 6.5 | 53.8 → 6.6 | 3.4 → 3.4 | 2.9 → 2.9 |
| out-of-plane (ε−1) / in-plane, s | 0.63 | 0.63 | 1.00 | 1.00 |
| strongest absorption peak (> 255 nm) | 257 nm | 257 nm | 276 nm | 276 nm |
| MSE with the n,k of B3_1 / of Bphen_1 (thickness only) | 6.5 / 118 | 6.7 / 117 | 121 / 3.4 | 124 / 4.5 |
| thickness | 49.5 nm | 50.3 nm | 51.8 nm | 50.6 nm |
| n at 550 / 633 nm (in-plane; out-of-plane) | 1.810 / 1.789 (1.55 / 1.54) | 1.810 / 1.789 | 1.724 / 1.705 | 1.725 / 1.706 |

The 276 nm band and n(550) = 1.72 are those of Bphen from the earlier tooling
session. The B3 pair is strongly negative-uniaxial (in-plane index higher,
Δn ≈ −0.25 at 633 nm: molecules lying flat); an isotropic model cannot
describe it and compensates with a wrong thickness — the transparent-range
Cauchy fit gives 39.6 / 40.3 nm with n(800) = 1.84, the uniaxial fit 49.5 /
50.3 nm, the nominal 50 nm. A roughness layer changes nothing for any sheet.

## Doped films

| sheet | thickness | model | s | MSE | absorption peak | n(550), n(633) in-plane |
|---|---|---|---|---|---|---|
| B3_cs_1 | 160.5 nm | uniaxial | 0.78 | 10.8 (isotropic 44.4) | 257 nm | 1.711, 1.695 |
| B3_cs_2 | 157.5 nm | uniaxial | 0.77 | 10.1 (isotropic 46.8) | 257 nm | 1.713, 1.698 |
| Bphen_cs_1 | 221.8 nm | isotropic | (0.99) | 6.4 | 276 nm | 1.696, 1.680 |
| Bphen_cs_2 | 228.3 nm | isotropic | (0.99) | 7.0 | 276–279 nm | 1.692, 1.677 |

The doped sheets are labelled correctly (same peaks, and B3:Cs2CO3 keeps part
of the anisotropy, s 0.63 → 0.78). Doping lowers the index and the orientation
order; k in the visible stays ≤ 0.004 once the anisotropy is in the model (the
isotropic fit of B3:Cs2CO3 invents k ≈ 0.03 at 600 nm instead).

The uniaxial model here is the one-parameter form ε_e − 1 = s (ε_o − 1): same
band shapes in both directions. It is enough to identify the films; the
remaining MSE of 6–10 on the B3 films is mostly its limit in the UV.

Outputs (not committed): `b3_fits.json`, `nk_<sheet>.csv` (n_o, k_o, n_e,
k_e), `b3_nk.png`, `b3_fit_undoped.png`, `b3_fit_doped.png` (measured vs
fit at 45 / 65 / 75°), `b3_doped_nk.png` (doped next to undoped, per host).

## Against an R/T inversion of the doped films (`b3_rt_check.py`)

An R/T inversion (8°, encapsulated stack, thickness fitted) of nominally the
same films gave k = 0.02–0.05 over 420–880 nm, with d = 135 / 140 nm and
n(600) = 1.79 for B3:Cs2CO3 and d = 202 / 207 nm, n(600) = 1.71 for
Bphen:Cs2CO3. Here k ≤ 0.004 in that range. The R/T k (read off the figure)
was added to the film as f × k_RT and everything else refitted:

| sheet | MSE f = 0 | f = 0.5 | f = 1 | f fitted (90 %) |
|---|---|---|---|---|
| B3_cs_1 | 10.8 | 16.6 | 33.9 | 0.11 ± 0.02 |
| B3_cs_2 | 10.1 | 16.6 | 33.2 | 0.05 ± 0.02 |
| Bphen_cs_1 | 6.4 | 27.0 | 60.7 | 0.00 ± 0.01 |
| Bphen_cs_2 | 7.0 | 28.1 | 62.0 | 0.00 ± 0.01 |

The films **as measured by ellipsometry** do not have that absorption: at most
a tenth of it in B3:Cs2CO3 (k ≈ 0.002–0.005), none in Bphen:Cs2CO3. The two
measurements also disagree on thickness (+15 % / +10 % here) and index (lower
here), while the Lorentz–Lorenz product (n²−1)/(n²+2)·d is within 2 % (B3) and
7 % (Bphen). Same amount of material, thicker, less dense, absorption gone:
what air exposure of an n-doped, hygroscopic film would do (the R/T samples
were encapsulated, the ellipsometry pieces were not) — a hypothesis, not shown
by these data. The alternative is that A' = 1 − R − T contains loss that is not
film absorption (scattering, encapsulation, R/T calibration).

Observation from the lab (reported after this comparison): both doped films
lose their colour and turn transparent as soon as they touch air. That is the
first reading. The n,k of the `*_cs_*` sheets are therefore those of the
**air-bleached** films, not of the doped state inside an encapsulated device;
for the doped state use the R/T result (k, thickness, index), and take from
the ellipsometry only what survives bleaching (UV band positions, the residual
anisotropy of B3). The undoped sheets are not affected by this.

## R / T of the encapsulated doped films, "trial2" (`scripts/rt_trial2_261201/rt_abs.py`)

```bash
RT_DIR=/path/to/trial2 ELLIPS_OUT=/path/to/output python scripts/rt_trial2_261201/rt_abs.py
```

29 spectra, 320–880 nm: glass, encap glass, glass + encap bonded with adhesive,
the same pressed together without adhesive (`temp`), and four samples. A =
100 − T − R per item and polarization (repeats averaged, their spread kept);
A′ = A(sample) − A(glass-encap bonded, same polarization).

| A (%) | 450 | 550 | 650 | 800 nm |
|---|---|---|---|---|
| glass (s) | 0.2 | 0.1 | 0.1 | 0.1 |
| encap (s) | 1.0 | 0.7 | 1.3 | 2.9 |
| glass-encap, no adhesive (p) | 1.3 | 0.9 | 1.4 | 3.1 |
| glass-encap, bonded (s / p) | 4.5 / 3.9 | 3.5 / 3.0 | 3.6 / 3.1 | 4.6 / 4.2 |
| B3-Cs2CO3 (s / p) | 12.7 / 11.9 | 12.8 / 12.3 | 11.4 / 11.3 | 10.2 / 10.1 |
| B3-Cs2CO3-2 (s) | 13.8 | 14.0 | 12.8 | 11.7 |
| Bphen-Cs2CO3 (s) | 20.5 | 12.4 | 12.7 | 17.2 |
| Bphen-Cs2CO3-2 (s) | 21.8 | 13.2 | 13.6 | 18.6 |

| A′ (%) | 450 | 550 | 650 | 800 nm |
|---|---|---|---|---|
| B3-Cs2CO3 (s / p) | 8.2 / 8.0 | 9.2 / 9.3 | 7.9 / 8.1 | 5.6 / 5.9 |
| B3-Cs2CO3-2 (s) | 9.3 | 10.4 | 9.2 | 7.1 |
| Bphen-Cs2CO3 (s) | 16.0 | 8.9 | 9.1 | 12.5 |
| Bphen-Cs2CO3-2 (s) | 17.3 | 9.7 | 10.0 | 13.9 |

Uncertainty: the three s-pol T repeats of the bonded reference differ by ±0.5
points (79.8 / 80.9 / 80.8 % at 880 nm), so A′ is good to about ±0.6 points.
The adhesive costs ~2.5 points (bonded 3.5 % against 0.9 % unbonded at
550 nm): if the adhesive is not in the beam path on the samples (edge seal
only), A′ is larger by that much. p-pol exists only for the first B3 sample
and the references; s and p agree within 0.3 points there. Outputs:
`rt_abs.csv` (T, R, A, A′ at 1 nm), `rt_abs.json`, `rt_abs.png`.

### Layer-model inversion of R and T (`scripts/rt_trial2_261201/rt_invert.py`)

The bonded glass-encap reference reflects 14–15 %, like two separate plates
and unlike an index-matched bond (8 %): in the beam there is a gap between the
plates. Model: air | glass | film (coherent) | gap n = 1 | encap glass | air,
thick parts added as intensities, s-pol, T at 0°, R at 8°. Glass and encap
(index, internal transmittance) come from their own R and T; the two in series
then give T = 83.8 % at 550 nm against 83.7 % measured for the pressed pair.
Film: Kramers–Kronig-consistent dispersion + thickness, fitted to T and R over
370–880 nm, every thickness from 80 to 300 nm imposed first.

| sample | d (nm) | rms misfit of T, R | n 450 / 550 / 650 / 800 | k 450 / 550 / 650 / 800 (ideal package) | k (bonded-reference package) |
|---|---|---|---|---|---|
| B3-Cs2CO3 | 133.9 | 0.07 % | 1.855 / 1.803 / 1.787 / 1.769 | 0.028 / 0.040 / 0.043 / 0.039 | 0.020 / 0.031 / 0.034 / 0.031 |
| B3-Cs2CO3-2 | 138.2 | 0.11 % | 1.853 / 1.796 / 1.777 / 1.759 | 0.030 / 0.042 / 0.047 / 0.046 | 0.022 / 0.034 / 0.039 / 0.038 |
| Bphen-Cs2CO3 | 200.5 | 0.06 % | 1.784 / 1.742 / 1.719 / 1.703 | 0.039 / 0.024 / 0.027 / 0.049 | 0.033 / 0.018 / 0.022 / 0.044 |
| Bphen-Cs2CO3-2 | 205.1 | 0.07 % | 1.783 / 1.744 / 1.720 / 1.697 | 0.041 / 0.025 / 0.029 / 0.053 | 0.035 / 0.020 / 0.024 / 0.048 |

- The thickness is unique: one sharp minimum in the scan (misfit 10–30× larger
  20 nm away), statistical error ±0.1–0.2 nm.
- Light enters through the glass (film on the far side of the substrate):
  misfit 0.06–0.11 %, against 0.7–1.2 % with the stack turned round.
- The systematic error of k is the package: the bonded reference transmits
  2 points less than the two plates should (81.7 against 83.8 % at 550 nm).
  If that loss is also on the samples ("bonded-reference package": model T, R
  scaled by measured / modelled reference), k drops by 0.005–0.009. The truth
  lies between the two columns unless the cause of that loss is found.
- These are in-plane values (near-normal incidence); B3 is uniaxial.

Outputs: `rt_invert.json`, `nk_rt_<sample>.csv` (n, k for both package
treatments, 2 nm), `rt_invert.png`.

Revision (2026-12-16): the undoped films now have no absorption above 380 nm
(was 428 nm); the earlier edge left a bump k = 0.002–0.007 near 430 nm that
was the fit grid's. Numbers above are from the revised fit; nothing else
moved (thicknesses, s, band positions, n to the third decimal).
