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

| HATCN (uniaxial Gen-Osc fit of HATCN30: 24.4 nm, s = 0.68, MSE 3.4) | n 450 / 550 / 633 / 800 | absorption |
|---|---|---|
| in-plane n_o | 1.832 / 1.769 / 1.747 / 1.727 | bands at 321, 295, 286 nm; k(300) = 0.60, k(350) = 0.29, k(380) = 0.05, 0 above 400 nm |
| out-of-plane n_e | 1.612 / 1.563 / 1.546 / 1.530 | (ε − 1) = 0.68 × in-plane |
| isotropic equivalent, ε_iso = (2 ε_o + ε_e) / 3 | 1.762 / 1.703 / 1.682 / 1.664 | between the two |

The isotropic equivalent is derived from n_o and n_e (the same molecules
oriented at random) and lies between them. A separate isotropic **fit** of
the same data gives 20.0 nm, n(633) = 1.836, MSE 8.0: higher than both n_o
and n_e, which no orientation average can be — the wrong model makes up for
the missing anisotropy with a thinner, denser film. It is not an optical
constant of HATCN and is not in the n,k table.

### Artifacts: what was the instrument's and what was the model's

- **The step near 480 nm in n and k was the model's.** The dense-basis fit
  (`hc_fit.py`) lets absorption start at a hard edge, 2.6 eV = 477 nm, and its
  narrow Gaussians (0.06 eV apart) follow fine structure. The raw Ψ and Δ are
  smooth there. `hc_genosc.py` refits the film with Einf + UV pole + 8 broad
  Gaussians, which have no edge; that is the table above and `nk_HATCN.csv`.
- **A ripple in Δ is the instrument's** (`hc_clean.py`): after a high-pass
  (data minus a 50 nm smooth) the four sheets show the same pattern at the
  same wavelengths, 0.05° rms in Δ and 0.02° in Ψ over 400–1000 nm
  (correlation 0.9 between the thin films at 400–500 nm, 0.7 up to 1000 nm).
  It does not depend on the film, so it is removed: the median pattern of the
  thin films (nearly bare Si, featureless above 380 nm) is subtracted from Ψ
  and Δ above 380 nm, and 21–35 isolated outliers per sheet (> 0.16°) are
  replaced by a running median. Fine structure of Δ of HATCN30: 0.083 →
  0.053°. Below 380 nm nothing is removed (the fine structure there is the
  critical points of Si and the HATCN bands). Set `HATCN_CLEAN` to the
  `hatcn_clean.npz` it writes. The effect on the result is small: MSE 2.59 →
  2.55, n,k unchanged to the third decimal.
- **Absorption beyond 400 nm is not established, and is left out.** The data
  need absorption up to about 390 nm: with ε2 penalised to zero above 370 /
  380 / 390 nm the MSE is 5.2 / 4.2 / 3.5 and the misfit sits at 340–420 nm.
  Beyond that the gain is small: zero above 400 / 415 / 430 nm gives 3.35 /
  3.21 / 3.12, no penalty 2.59 (then k = 0.04 runs through the whole visible).
  A separate shoulder k = 0.03 at 400 nm, which the 430 nm version had, is a
  7 % change of MSE in a 25 nm film whose thickness and anisotropy can trade
  against it (d 24.4–25.8 nm, in-plane n(633) 1.71–1.75 over these variants).
  The lowest optical transition reported for HATCN is 3.81 eV (325 nm), with
  further bands at 4.33 and 5.16 eV — the bands found here (321, 286–295,
  235 nm) — so anything at 400 nm would be a sub-gap tail, not a transition
  of the molecule. The table uses 400 nm (`HATCN_ZERO`).

```bash
python hc_clean.py                                   # -> hatcn_clean.npz, hatcn_clean.png
HATCN_CLEAN=$ELLIPS_OUT/hatcn_clean.npz python hc_fit.py
HATCN_CLEAN=$ELLIPS_OUT/hatcn_clean.npz python hc_genosc.py   # -> nk_HATCN.csv, hatcn_nk.png
```

Dense-basis stage (`hc_fit.py`), kept as the start of the Gen-Osc fit and for
the model comparison:

- **Uniaxial is the model to use**: MSE 8.0 → 2.6 with one parameter, the
  in-plane index above the out-of-plane one by 0.2 (molecules lying flat).
  A roughness layer does nothing (MSE 7.8, 0 nm).
- **Thickness of the "30 nm" film: 25 nm, 23–28 nm within 1.5× the best MSE.**
  Imposed thickness scanned from 17 to 32 nm at four oxide thicknesses
  (1.5–4 nm): the minimum stays at 24–25 nm, s = 0.60–0.67, in-plane
  n(633) = 1.68–1.73. At the nominal 30 nm the MSE is 4.8 with n(633) = 1.64.
  Index, thickness and anisotropy trade against one another in a film this
  thin: in-plane n(633) = 1.72 ± 0.04.
- The uniaxial fit has a second, worse minimum (17–20 nm, s > 1, MSE 8) that
  an isotropic start falls into; `hc_fit.py` starts from six points.
- The thin films with these constants, thickness only: 4.3 / 5.6 / 7.2 nm for
  nominal 2 / 4 / 6 nm (isotropic constants: 3.6 / 4.6 / 6.0 nm), MSE 4–7.
  Either way about +0.6–0.7 nm per nominal nm on top of an offset of 2.4–2.8
  nm, which continues to the 20–25 nm of the thick film: the nominal values
  are about 20–40 % high, and the offset is more likely surface layer or
  oxide than HATCN.

Outputs (not committed): `hatcn_fits.json`, `hatcn_scan.json` (written by the
thickness × oxide scan, an ad hoc run), `nk_HATCN.csv` (n_o, k_o, n_e, k_e and
the derived isotropic equivalent n_iso, k_iso), `hatcn_nk.png`.
