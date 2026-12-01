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
| MSE isotropic → uniaxial | 53.3 → 6.3 | 53.8 → 6.4 | 3.4 → 3.4 | 2.9 → 2.9 |
| out-of-plane (ε−1) / in-plane, s | 0.63 | 0.63 | 1.00 | 1.00 |
| strongest absorption peak (> 255 nm) | 257 nm | 257 nm | 276 nm | 276 nm |
| MSE with the n,k of B3_1 / of Bphen_1 (thickness only) | 6.3 / 118 | 6.6 / 117 | 121 / 3.4 | 124 / 4.5 |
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
