# OE manuscript: decisions to keep

## Terminology (decided by the author, 2026-12-08)

- "randomize" and "mixing": the introduction introduces "randomize" once and links it to "mixing"
  (e.g., "randomize, hereafter mixing"); from there on the text uses "mixing" only.
  The symbols N_mix and p_mix keep their names.
- The case in which the light reflected by the structure has an angular distribution independent
  of the incident angle, M(θi, θr) = q(θr), is called "complete mixing" and nothing else.
  Do not use "rank-one reciprocal mixing", "complete reciprocal mixing", or
  "complete reflective mixing". Reciprocity is stated as the consequence (q ∝ g(1 − B_T)),
  not as part of the name.
- The place of mixing is given by a phrase, not a coined adjective:
  "mixing at the escape interface", "mixing in the scattering layer".
  Do not use "mixing in a volume", "transmissive mixing", or "mixing in transmission"
  (decided 2026-12-08). The scattering layer is introduced once as a layer between the
  device and the escape interface in which the light is scattered while passing through.
- The idealized reference for mixing in a layer is called the "ideal mixing layer"
  (decided 2026-12-08). It is defined once: lossless, returns no light, and turns the
  transmitted light into uniform radiance; it is a reference for what a scattering layer
  can reach, not a realizable structure. Do not use "ideal transmissive mixing",
  "lossless volume", or "separate volume mixing".
- Do not use "rank-one" in the main text. Say what it means: the reflected distribution
  does not depend on the incident angle (complete mixing).
- Do not use λ_eff in the main text (decided 2026-12-12). It is defined and used only in
  Supplement S3; the main text refers to it as "(Sec. S3)".
- Do not abbreviate "fully randomized" as "FR". Write "fully randomized model",
  "fully randomized light" in full (decided 2026-12-08). Figure labels that still say
  "FR model" (Fig. 1(f), Fig. 2(c)) need the same change when the figures are redrawn.

## Scope (decided by the author, 2026-12-08)

- Mixing at the device (the device reflection matrix D, p_D, the third row of the table of
  mixing positions) stays in the main text, not in the Supplement. Because a real OLED
  electrode is close to specular, it is presented as a reference case, and it must not read
  as internal light extraction: the analysis covers only light already in the substrate.

## Data provenance (decided by the author, 2026-12-10)

- The author recomputes all results with their own tools and replaces the data behind the
  figures: cavity quantities (P_sub, R_LED, A') with custom MATLAB codes (CPS model and
  transfer-matrix method), BSDFs with LightTools. The ray count per incident angle is 50,000 (decided 2026-12-22; the earlier
  "at least 5,000,000" was a placeholder). State the count that the final runs actually used.
  The Methods section describes these tools.
- Until the replacement is done, the figures and numbers in the repository still come from the
  Python codes in selectivity/ and labdev/ (written with AI assistance). Do not describe them
  as MATLAB/LightTools results, and re-check every number in the text against the new data
  once it arrives.

## Working mode

- The author writes the text; edits are limited to grammar and to factual agreement with the
  results. Keep the author's wording and sentence structure when proofreading.
- Exception on 2026-12-20: for `draft_1220/Manuscript_v2.docx` the author asked for provisional
  sentences so that the draft is complete; these are highlighted in yellow and the author rewrites
  them. This does not change the working mode for later proofreading.

## Figures (state of 2026-12-20)

- The author redrew Figs. 1–6 in Origin (`draft_1220/Manuscript_v1.docx`). Text and captions follow
  these figures, not the older images in `figures_oe/`.
- Fig. 1: (c) is the wavy surface (rms slope 1.0), not the hemispherical MLA; (e) compares the
  ray-traced light reflected on the first pass with g(1 − B_T) for three structures (it no longer
  shows the pass-resolved distribution, which overlaps Ref. [22]); (f) has dotted lines for p_mix/p.
- The pass-resolved angular distribution (light incident on the hemispherical MLA at pass k) is a
  figure of the author's preprint, Ref. [22]. Do not use it in the main text or in the Supplement;
  cite Ref. [22] for the trend instead (confirmed by the author, 2026-12-20).
- Fig. 2 (decided 2026-12-17): the former panel (b) (device vs escape interface) is removed.
  (b) is the gain for complete mixing at the escape interface against N_mix, (c) the gain of the
  fully randomized model against p − p_mix; the planar interface is off scale in both.
- Fig. 6 has no layout schematic: (a), (b) angular intensity, (c) total EQE, (d) angular factor.
- The conclusions concern the angle-integrated efficiency. "Étendue limit" is used only for
  p ≤ 1/n²; do not use it for a limit on the forward intensity.

## Supplement (state of 2026-12-20)

- `draft_1220/Supplement_v1_KO.docx` is a Korean draft that follows the redrawn figures; the author
  writes the English text from it. It has no figures. Sections: S1 model details, S2 devices and
  structures, S3 reduced model
  (λ_eff is defined only here), S4 further results on the mixing position, S5 étendue limit and
  upper bounds, S6 fabricated devices.
- Decided by the author: few numbers, no tables of results. Only two tables remain (device stacks,
  structure library); values that a main-text figure already shows are not repeated.
- The nine hexagonal MLAs of the library are nine different lenslet designs: optima of the benchmark
  in S5 for the total EQE and for the EQE in polar bands (five hemispherical, four freeform). The
  labels "0-20", "20-40", ... are these target bands, not azimuthal sectors of one structure.

## Fabricated devices: measurement set-up and ray tracing (stated by the author, 2026-12-20)

- The devices were measured with an auxiliary Al reflector of the substrate size behind an air gap
  of about 70 µm on the device side. The layout ray tracing behind the earlier Fig. 6 did not
  contain it (light leaving through regions without the Al cathode was lost). Use
  `labdev/gonio_az_aux.py` (reflector included, approximate) and
  `figures_oe/fig6_devices_aux_reflector.xlsx`; the Methods must mention the reflector.
- Green devices: the tooling factor was unreliable at the time, so the organic thicknesses may
  differ from the targets. The measured bare profile requires B3PyMPM of about 60–70 nm (target
  42 nm) but does not constrain TAPC; keep TAPC at its target (105 nm). The earlier pair 65/80 nm
  is superseded. Adopted (author, 2026-12-20): one factor for the B3PyMPM deposition, fitted to the
  bare profile with the reflector included, gives B3PyMPM 60 nm and a co-host EML of 30.4 nm
  (target 25 nm), TAPC 105 nm (`labdev/green_eml_aux.py`). Fig. 6 and Supplement S6 use this.
- `selectivity/data/inputs.npz` (optical constants, git-ignored) is rebuilt with
  `selectivity/extract_inputs.py <path to nk_JH_total.mat>`; the author supplies the library file.
