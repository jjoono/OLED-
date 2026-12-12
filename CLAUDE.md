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
  transfer-matrix method), BSDFs with LightTools (at least 5,000,000 rays per incident angle).
  The Methods section describes these tools.
- Until the replacement is done, the figures and numbers in the repository still come from the
  Python codes in selectivity/ and labdev/ (written with AI assistance). Do not describe them
  as MATLAB/LightTools results, and re-check every number in the text against the new data
  once it arrives.

## Working mode

- The author writes the text; edits are limited to grammar and to factual agreement with the
  results. Keep the author's wording and sentence structure when proofreading.
