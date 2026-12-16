# Session 2026-12-16 — n,k of HATCN from bare films on Si

`scripts/hatcn_261216/` fits the bare-HATCN sheets of `summary.xlsx`
(`HATCN2`, `HATCN4`, `HATCN6`, `HATCN30`: nominal thickness in nm; the
`*_Ag3 / Ag5 / Ag25` sheets with Ag on top are not used here). 45–65° in 5°
steps, 245.8–1688 nm, fitted 246–1000 nm, native oxide 1.5 nm.

```bash
export HATCN_XLSX=/path/to/summary.xlsx
export ELLIPS_DATA=/path/to/data       # the lab .mod with SI_JAW / NTVE_JAW
export ELLIPS_OUT=/path/to/output
cd scripts/hatcn_261216
python hc_load.py; python hc_fit.py; python hc_report.py
```

The optical constants come from `HATCN30`, the only film thick enough to give
a dispersion.

| model (HATCN30) | thickness | MSE | n 450 / 550 / 633 / 800 | absorption |
|---|---|---|---|---|
| isotropic | 20.0 nm | 8.0 | 1.96 / 1.869 / 1.836 / 1.803 | peaks 273 and 320 nm, k = 0 above 380 nm |
| **uniaxial**, in-plane | 25.2 nm | 2.6 | 1.811 / 1.746 / 1.721 / 1.699 | peaks 285 and 320 nm (k 1.04, 0.60) |
| uniaxial, out-of-plane | | | 1.584 / 1.535 / 1.516 / 1.499 | (ε − 1) = 0.66 × in-plane |

- **Uniaxial is the result to use**: MSE 8.0 → 2.6 with one parameter, the
  in-plane index above the out-of-plane one by 0.2 (molecules lying flat).
  A roughness layer does nothing (MSE 7.8, 0 nm).
- **Thickness of the "30 nm" film: 25 nm, 23–28 nm within 1.5× the best MSE.**
  Imposed thickness scanned from 17 to 32 nm at four oxide thicknesses
  (1.5–4 nm): the minimum stays at 24–25 nm, s = 0.60–0.67, in-plane
  n(633) = 1.68–1.73. At the nominal 30 nm the MSE is 4.8 with n(633) = 1.64.
  Index, thickness and anisotropy trade against one another in a film this
  thin: in-plane n(633) = 1.72 ± 0.04.
- The uniaxial fit has a second, worse minimum (17–20 nm, s > 1, MSE 8) that
  an isotropic start falls into; `hc_fit.py` starts from both.
- A weak in-plane tail k = 0.02–0.04 between 400 and 480 nm is in the uniaxial
  fit and not in the isotropic one: not established.
- The thin films with these constants, thickness only: 4.3 / 5.6 / 7.2 nm for
  nominal 2 / 4 / 6 nm (isotropic constants: 3.6 / 4.6 / 6.0 nm), MSE 4–7.
  Either way about +0.6–0.7 nm per nominal nm on top of an offset of 2.4–2.8
  nm, which continues to the 20–25 nm of the thick film: the nominal values
  are about 20–40 % high, and the offset is more likely surface layer or
  oxide than HATCN.

Outputs (not committed): `hatcn_fits.json`, `hatcn_scan.json` (written by the
thickness × oxide scan, an ad hoc run), `nk_HATCN.csv` (n_o, k_o, n_e, k_e and
the isotropic n, k), `hatcn_nk.png`.
