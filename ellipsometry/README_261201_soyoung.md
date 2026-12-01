# Session 2026-12-01 — doping series ASCL_0 / 20 / 50 / 100 on Si

`scripts/soyoung_261201/` fits `Soyoung_summary.xlsx`: four films of nominally
40 nm on Si that differ only in doping concentration, 45–75° in 5° steps,
245.8–1688.1 nm. Fitted 246–1000 nm; native oxide fixed at 1.5 nm.

```bash
export SOYOUNG_XLSX=/path/to/Soyoung_summary.xlsx
export ELLIPS_DATA=/path/to/data      # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/soyoung_261201
python sy_load.py; python sy_fit.py; python sy_report.py     # -> $ELLIPS_OUT/soyoung/
```

| film | thickness, isotropic | MSE | thickness, uniaxial | out-of-plane (ε−1) / in-plane | MSE | n(550), n(633), isotropic | k = 0 above |
|---|---|---|---|---|---|---|---|
| ASCL_0 | 37.1 nm | 3.9 | 37.8 nm | 0.96 | 3.8 | 1.751, 1.702 | 620 nm |
| ASCL_20 | 41.6 nm | 5.2 | 43.3 nm | 0.91 | 4.4 | 1.774, 1.739 | 620 nm |
| ASCL_50 | 33.0 nm | 5.9 | 36.0 nm | 0.83 | 4.4 | 1.787, 1.755 | 620 nm |
| ASCL_100 | 34.5 nm | 7.0 | 37.4 nm | 0.82 | 5.2 | 1.827, 1.789 | 477 nm |

**Absorption is held at zero in the transparent range.** Left free, the fit
puts k = 0.005–0.02 at 633–800 nm into the doped films, rising in the uniaxial
model. The data do not ask for it: forcing k = 0 above 620 nm changes the MSE
by −0.05 to +0.06 (isotropic) and the thickness by ≤ 0.3 nm, and for ASCL_100
the same holds from 477 nm. A 40 nm film has almost no fringes there, so
k ~ 0.01 is not separable from thickness, index and anisotropy. Pushing the
limit further does cost for ASCL_0 (540 nm: 3.85 → 4.28; 477 nm: 5.78), so its
weak band at 500–550 nm (k ≈ 0.03) is kept; for ASCL_20 and 50 that region is
undecided (+0.1). The numbers above and the delivered tables use these limits.

- **The films are not all 40 nm.** A thickness scan in the transparent range
  (650–1000 nm, Cauchy index refitted at every thickness from 15 to 80 nm) has
  one sharp minimum per film, at 37.2 / 41.5 / 32.9 / 34.4 nm; holding 40 nm
  raises the full-range MSE to 152 / 8.3 / 22 / 25.
- **Anisotropy grows with the doping.** A uniaxial film (out-of-plane
  susceptibility scaled by one factor) brings all four to the same MSE, ~4;
  the factor falls from 0.96 to 0.76, i.e. the 100 % material lies flat. For
  ASCL_0 isotropic is enough.
- **Thickness and anisotropy trade.** The uniaxial thicknesses are 0.7 to
  3.0 nm larger. The honest range for ASCL_50 is 33–36 nm and for ASCL_100
  34.5–37.5 nm; a profilometer or a second substrate would decide.
- The index rises with doping (n(633) 1.70 → 1.78) and new absorption bands
  appear at ~435 nm and below 300 nm. The 20 % and 50 % films are roughly but
  not exactly mixtures of the two end films: a Bruggeman mix gives 30 % and
  48 % of the 100 % film, at MSE 17 and 10 against 5–6 for their own fits.
- An effective-medium roughness layer fits to zero for all four.
- A dispersion grid of 0.06 eV is needed; 0.12 eV doubles the UV residual.

## CompleteEASE `.mod` files

`scripts/mod_261201/mk_mod.py` refits each film as a Gen-Osc material (Einf +
UV pole + 12 Gaussians) against its data and writes
`ASCL_<x>_<d>nm_on_NTVE15A_Si_GenOsc.mod`. Isotropic only — the uniaxial
result is not in the files. MSE of the Gen-Osc fit (= MSE re-scored from the
file) against the basis fit: 3.90 / 3.85, 6.18 / 5.18, 6.50 / 5.93, 7.07 /
6.96; thicknesses 37.1 / 41.6 / 33.0 / 34.5 nm. ε₂ in the transparent range is
penalised so that Gaussian tails leave k < 0.0005 there. Not opened in
CompleteEASE.
