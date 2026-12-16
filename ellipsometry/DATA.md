# Data the ellipsometry scripts need

Two categories, handled differently.

## 1. Tracked in this repository

The 2026-08-20 absolute T/R campaign and the optical-constant library are
committed under `dft_seedlayer_screen/data/`. The scripts locate them
automatically, relative to their own file; no environment variable is required.

```
dft_seedlayer_screen/data/
  TR_20260820/
    raw/{id}T.csv, {id}R.csv     28 untouched Cary 6000i / UMA exports
    raw/glass.csv, raw/glassR.csv  bare-substrate reference, same campaign
    ALL_SAMPLES_TRA.csv          consolidated T, Rmeas, Rcorr, A  (see below)
    HATCN5_Ag5_TR.txt, MoOx5_Ag5_TR.txt
  nk/
    Ag_McPeak.csv, Ag_Palik.csv  literature silver
    Ag{5,7,8}nm_on_HATCN5_measured.csv   n,k inverted from this campaign's T/R
    l_HATCN.csv, MoO3.csv, ITO.csv, IZO.csv, NPB.csv, Alq3.csv, TPBi.csv, ...
```

Overrides, if the data lives elsewhere:

```bash
export TR20260820_DIR=/path/to/TR_20260820
export NK_DIR=/path/to/nk
```

### Rebuilding `ALL_SAMPLES_TRA.csv`

`scripts/tr_crosscheck/build_tra.py` regenerates it from `raw/`. It applies the
back-surface reflection correction described in the handoff (the UMA collects
only ~84 % of the substrate's back-surface beam at 6°, so measured R is low by
the uncollected part, weighted by the sample's own transmittance squared).

```bash
python scripts/tr_crosscheck/build_tra.py --verify   # rebuild to a scratch file and compare
python scripts/tr_crosscheck/build_tra.py            # overwrite the consolidated CSV
```

The original consolidation script was never committed, so the correction
constant was recovered by least squares against the delivered file. The rebuild
matches it to **max 0.012 %p across every column** — far inside the campaign's
σ(A) = 0.15 %p noise — and the implied collection factor, 0.837, sits inside the
handoff's 0.843 ± 0.024. `--verify` re-checks this and never touches the
delivered file.

The bare-substrate exports `raw/glass.csv` / `raw/glassR.csv` check that
constant directly, without reference to the delivered file: a transparent slab
must show zero absorptance, and over 450–700 nm the bare glass gives
**+0.581 %p with the raw R and −0.007 %p with the corrected R**
(`scripts/joint_nk_260910/jnk_glass.py` prints it). So f is right and the
substrate is lossless over the working window.

Two exports are missing at source and stay blank: **1-9 has no T**,
**2-12 has no R**.

### Which `HATCN` entry to use

`nk/HATCN.csv` and `HATCN_NIR` both have k rising toward the red, which a
wide-gap organic cannot do. Use **`l_HATCN.csv`** (k ≡ 0 over 430–830 nm,
n = 1.849 at 550 nm — which the ellipsometry independently reproduces as 1.867).

## 2. Not in this repository

Kept out deliberately: raw ellipsometer exports, fitted results, figures.
`.gitignore` blocks `ellipsometry/**/*.{xlsx,csv,mod,png,json,npz,SE}`.

```bash
export ELLIPS_DATA=/path/to/measurements   # .SE xlsx exports, CompleteEASE .mod templates
export ELLIPS_OUT=/path/to/output          # fits (.json/.npz), n,k CSV, figures, generated .mod
```

| What | Used by | Notes |
|---|---|---|
| `summary.xlsx` (260819 ThinAg) | `thin_ag_260819/*`, `joint_nk_260910/*` | 16 sheets, 5 angles, 245.8–1688.1 nm |
| `tooling.xlsx` (NPB/TAPC/Bphen tooling) | `tooling_261117/*` | 16 sheets, AnE Psi/Delta, 5 angles, 245.8–1688.1 nm, no depolarization |
| `ADNC_ITO_GenOSC_v2_claude.mod`, `Nativeoxide_180sO2plasma_Si_wafer.mod` | `tooling_261117/tl_ce_*`, `tl_make_mod*`, `grahil_perov_261124/gp_*` (Si / oxide tables, `.mod` frame) | Gen-Osc structural template; lab native-oxide value (33.68 Å) |
| `GraHIL_perov.xlsx` (GraHIL, perovskite NC on GraHIL; Si) | `grahil_perov_261124/*` | 2 sheets, 65/70/75°, 192.4–1688.3 nm, Psi/Delta + N,C,S + intensity + depolarization; path via `GRAHIL_XLSX` |
| `ed7g_digitized.json`, `ed7c_digitized.json` (in `ELLIPS_OUT`) | `grahil_perov_261124/gp_device_check.py`, `gp_report.py` | angular EL `{theta, I}` and normal EL spectrum `{wl, el}` digitised from Nature 611, 688, Extended Data Fig. 7g / 7c; not redistributed |
| `NeatPb_FaCsPbBrI_stitched_nointerp.csv` (path via `DASGUPTA_CSV`, optional) | `grahil_perov_261124/gp_stitch.py`, `gp_report2.py` | published n,k of Cs0.17FA0.83Pb(I,Br)3, from github.com/akashdasgupta/Perovskite-Dielectric-Constants-Repository (arXiv:2601.11793); used for comparison only, not redistributed |
| `ZnS_fitting_Sanghee.xlsx` (ZnS on Si, two pieces) | `zns_261125/*` | 2 sheets, 65/70/75°, 192.4–1688.3 nm, Psi/Delta + N,C,S + intensity + depolarization; path via `ZNS_XLSX` |
| `Soyoung_summary.xlsx` (doping series ASCL_0/20/50/100 on Si) | `soyoung_261201/*` | 4 sheets, 45–75° in 5° steps, 245.8–1688.1 nm; path via `SOYOUNG_XLSX` |
| `B3_Bphen_Cs2CO3.xlsx` (B3, Bphen, Cs2CO3-doped, on Si) | `b3_bphen_261201/*` | 8 sheets, 45–75° in 5° steps, 245.8–1688.1 nm; path via `B3_XLSX`; sheet `Bphen_2` is actually B3 |
| `trial2/*.csv` (R, T of glass, encap, glass-encap and the encapsulated Cs2CO3-doped films) | `rt_trial2_261201/rt_abs.py` | 29 files, 320–880 nm, 1 nm, %; directory via `RT_DIR` |
| `261203/*.xlsx` (bare Si, TAPC, TcTa, B3PYMPM, CS2CO3, LiF 1/2, ZnS 1, Zn 2) | `sj_261203/*` | CompleteEASE export per film, 65/70/75°, 192–1688 nm; directory via `SJ_DIR` |
| `Xiao_ZrO2_<a>_<b>.xlsx` (fifteen ZrO2 films on Si) | `zro2_261215/*` | CompleteEASE export per film, 45/55/65/75°, 245.8–1688 nm; directory via `ZRO2_DIR` |
| `summary.xlsx` (HATCN 2 / 4 / 6 / 30 nm on Si, bare and under Ag 3 / 5 / 25 nm) | `hatcn_261216/*` | 16 sheets, 45–65° in 5° steps, 245.8–1688 nm; path via `HATCN_XLSX`; only the bare sheets are fitted |
| `Xiao_IZO_3_*`, `Xiao_SiO2_2_*`, `Xiao_Ta2O5_1_*`, `Xiao_largeZrO2_1_*` (.xlsx, fourteen films on Si) | `xiao_oxides_261216/*` | CompleteEASE export per film, 45/55/65/75°, 245.8–1688 nm; directory via `XO_DIR` |
| `se추출.xlsx` (260813 ITO/IZO) | `ito_izo_v2/*` | 5 sheets, 3 angles, 192.4–1688.3 nm |
| `*_GenOSC_*.mod` | `completeease_mod/*` | CompleteEASE model file used as a structural template |
| `ag_seed_result.json`, `ag_v3_result.json`, `ce_v13_result.json` | most fit scripts | written by the pipeline; regenerate by running it |
| `k_SI_digitized.csv` | `k_anchored.py`, `final_window.py`, `err_budget.py` | perovskite absorption digitised from the source paper's SI; not redistributed |

### Order to regenerate the fits

```bash
# thin Ag, 260819
python scripts/thin_ag_260819/ag_load.py      # builds the npz cache, prints depolarization
python scripts/thin_ag_260819/ag_seed.py      # bare-seed dispersion + thickness  -> ag_seed_result.json
python scripts/thin_ag_260819/ag_fit.py       # first pass, 3 oscillators          -> ag_fit_result.json
python scripts/thin_ag_260819/ag_polish.py    # cross-seeded local-minimum check    -> ag_polish_result.json
python scripts/thin_ag_260819/ag_final.py     # 4 oscillators, 260-1080 nm          -> ag_final_result.json
python scripts/thin_ag_260819/ag_v3.py        # seed scan + final refit             -> ag_v3_result.json
python scripts/completeease_mod/make_mod_ag.py
python scripts/thin_ag_260819/ag_roundtrip.py # verify the .mod reproduces the fit

# sputtered ITO / IZO, 260813
python scripts/lib/ce_mat.py                  # decode SI_JAW / NTVE_JAW from a .mod -> ce_mat.npz
python scripts/ito_izo_v2/ce_v12.py           # geometry scan + fit
python scripts/ito_izo_v2/ce_v13.py           # lock unidentifiable parameters
python scripts/completeease_mod/make_mod_v13.py
```

## 3. A note on seed thickness

Both seeds were deposited to a **quartz-monitor reading of 5 nm**. The bare-seed
samples fit to 6.4 nm (HATCN) and 6.9–7.0 nm (MoOx); the Ag-covered samples need
about 1 nm more still (7.5 / 8.0 nm). Forcing 5 nm makes the fit 5.5× (HATCN)
and 12× (MoOx) worse and demands n = 2.16–2.18, impossible for HATCN. The
`SPEC` table in `thin_ag_260819/ag_load.py` records the **QCM** value, 5 nm;
the fitted values are what the pipeline uses. This gap is the reason to check
the evaporator's tooling factor.
