# Supplement 1

Reciprocity-based analysis of reflective and transmissive angular mixing for substrate light extraction in organic light-emitting diodes

References of the main text are cited as "main ref. n".

---

## Note S1. Model details

**Angular cutoff.** Angles near 90° carry almost no étendue but can dominate $\lambda_2$. Therefore, $\lambda_2$, $N_{\mathrm{mix}}$, and $p_\infty$ are evaluated for $\theta < 85°$, which excludes 0.76% of the étendue, and all other quantities use the full range. The value of $\xi$ depends on this cutoff (0.65, 0.47, and 0.31 for the hemispherical MLA at 80°, 85°, and 90°), but the error of the reduced model does not.

**Complete mixing at the escape interface.** With main-text Eq. (5), Eq. (3) requires $q \propto g\,(1-B_T)$, which gives $p_{\mathrm{mix}} = (p - \langle B_T^2\rangle)/(1-p) = p - \sigma_p^2/(1-p)$, where $\langle\cdot\rangle$ is the mean over $g(\theta)$. For $m = 1$, the light returned at each pass is incident again with the distribution $u = q\,R_{\mathrm{LED}}$, and the resulting geometric series is Eq. (7). Equation (7) is not an upper bound, because other reciprocal reflection matrices with the same $B_T(\theta)$ exist, and two wavy surfaces exceed $\eta_{\mathrm{mix}}$ by up to 0.4 pp.

**Second pass.** For uniform-radiance input and an angle-independent reflectance, the second-pass escape probability of all 38 structures agrees with $p_{\mathrm{mix}}$ to within 0.001. For the distribution launched by an actual cavity the two are not exactly equal; for the hemispherical MLA they are $0.93p$ and $p_{\mathrm{mix}} = 0.90p$.

**Numerical checks.** The ray noise, the geometric realization, the supercell size, the bin width, and a symmetrization of the traced matrices change $\eta_{\mathrm{sta}}$ by at most 0.34 pp. A separate treatment of the two polarizations changes the gain from complete mixing by at most 0.4 pp.

---

## Note S2. Devices and structures

**Table S1.** Device stacks on glass ($n$ = 1.51), from the cathode to the anode.

| Device | Cathode | ETL | EML | HTL-side layers | Anode | $A'$ at 550 nm |
| --- | --- | --- | --- | --- | --- | --- |
| Al | Al 100 nm | B3PyMPM 61.3 nm | TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd 25 nm | TCTA 10 nm / TAPC 97.5 nm | ITO 150 nm | 0.167 |
| Ag | Ag 100 nm | B3PyMPM 61.3 nm | as Al | TCTA 10 nm / TAPC 97.5 nm | ITO 150 nm | 0.044 |
| Low loss | Ag 100 nm | B3PyMPM 200 nm | as Al | TAPC 180 nm | ITO 50 nm | 0.026 |

**Structures.** The MLAs and wavy surfaces are height fields between the index-matched medium and air, traced with unpolarized Fresnel coefficients. The hexagonal MLAs use the optimized lenslet shapes of Note S5. In the random MLAs, the lenslet profile, height, or position varies within a 6 × 6 supercell. The wavy surfaces are Gaussian-correlated height fields with rms slopes of 0.2 to 1.5, and the scattering layers are non-absorbing Henyey–Greenstein slabs ($g_{\mathrm{HG}}$ = 0 to 0.9, optical thickness 0.25 to 4) under a planar exit face.

---

## Note S3. Accuracy and limits of the reduced model

Over all 342 cases (38 structures, three devices, and 500, 550, and 600 nm), the reduced model has a mean absolute error of 0.30 pp and a maximum error of 3.0 pp, compared with 0.81 pp and 10.5 pp for isotropic spreading. Multi-pass ray tracing without the azimuthal average agreed with the full series to within 0.6 pp.

The 21 additional structures (spherical caps, bumps, ring waves, cones, pyramids, and prism gratings) were chosen after the model had been fixed. Cones, pyramids, and prisms with a side angle of 45° retroreflect near-normal light into the same angles, so that $\lambda_2 = 1$ and the errors reach 20 to 23 pp. The 60° cones have $\lambda_2$ = 0.985, but this slow mode carries little of the returned light. If $m$ is taken from the relaxation rate weighted by the first returned light, $\lambda_{\mathrm{eff}}$, their error decreases from 14 to 0.8 pp, but the maximum error of the library increases to 3.7 pp, and the difference $\lambda_2 - \lambda_{\mathrm{eff}}$ did not predict the error in a prospective test. Faceted structures also redirect the reflected light into a few directions rather than spread it in proportion to $g\,(1-B_T)$; the 30° cones, for which $\lambda_2 \approx \lambda_{\mathrm{eff}}$, still have an error of 4.9 pp.

---

## Note S4. Reflective and transmissive mixing

**Mixing at the device.** Energy conservation fixes the row sums of the device reflection matrix to $R_{\mathrm{LED}}(\theta_i)$, and reciprocity requires $g(\theta_i) D(\theta_i,\theta_r) = g(\theta_r) D(\theta_r,\theta_i)$; the rank-one matrix that meets both conditions is main-text Eq. (8). For the three stacks of this work, $|p_D - p| < 0.008$ for all structures. As a counterexample, a top-emitting microcavity with a 20 nm Ag cathode absorbs most strongly inside the escape cone, which gives $p_D$ = 0.316 against $p$ = 0.355.

**Scattering layers.** A layer with $g_{\mathrm{HG}}$ = 0.9 and $\tau^*$ = 0.5 under the planar face reaches $\eta_{\mathrm{sta}}$ = 0.764, 0.923, and 0.959 in the Al, Ag, and low-loss devices at 550 nm. This is 92%, 97%, and 99% of the way from the planar interface to an ideal lossless randomizer. Under the hemispherical MLA, a layer with $g_{\mathrm{HG}}$ = 0.8 gives 0.792 at $\tau^*$ = 0.25, the same as without the layer, and 0.734 at $\tau^*$ = 1.

**Wavelength and randomization.** The gain from complete mixing by the structure is large only when the cavity launches the light into angles that the structure transmits poorly. At 500 nm, the first-pass escape probability of the hemispherical MLA is 0.36 in the Al device and 0.33 in the Ag device, compared with $p$ = 0.42, and the gain is 5.7 to 6.4 pp and 8.4 to 9.4 pp, of which the best random MLA realizes 3.6 and 5.7 pp. With spectral weighting, the gain is at most 1.1, 1.4, and 2.2 pp in the Al, Ag, and low-loss devices. The effect of randomizing the lenslet shape was separated with the reduced model. For the largest shape spread in the Al device at 550 nm, the faster mixing alone changes $\eta_{\mathrm{sta}}$ by +0.9 pp and the changed $B_T(\theta)$ alone by −2.2 pp, since $p_{\mathrm{mix}}$ decreases from 0.383 to 0.359; the full series gives −0.9 pp. At 500 nm, the two contributions are +4.0 and −0.3 pp.

**Other exit media and light trapping.** The slab of main-text Fig. 2(e) was also evaluated with traced textured exit faces. At $n$ = 1.51, the hemispherical MLA and wavy surfaces with rms slopes of 1.0 and 0.4 lie 2.9, 1.3, and 5.6 pp below the value for mixing at the back reflector. For light trapping, the same faces were used as the front of a weakly absorbing slab with a lossless back reflector under near-normal illumination. At $n$ = 1.51, complete reflective mixing at the front gives path enhancements of 5.3, 3.4, and 8.8 for the planar, shallow wavy, and hemispherical-MLA faces, whereas a Lambertian back reflector gives 9.4, 9.0, and 8.9, and the latter was not exceeded for any face up to $n$ = 3.5.

---

## Note S5. Étendue bound and freeform benchmark

In one pass, a passive structure can transmit at most the power obtained when the étendue of the escape cone is filled with the brightest internal radiance first (main ref. 32), which gives 0.439 for uniform radiance and 0.540 for the first-pass radiance of the Al device at 550 nm.

**Upper bounds.** The bounds of main-text Fig. 6(c) were obtained by numerical optimization of $B_T(\theta)$ under the conditions $0 \le B_T(\theta) \le 1$ and $\sum_\theta g\,B_T \le 1/n^2$. For a face that mixes its returned light itself, main-text Eq. (7) was maximized; for separate transmissive mixing, the same series with the returned light distributed in proportion to $g$. The round-trip loss was varied by multiplying $1-R_{\mathrm{LED}}(\theta)$ of the Al stack by a common factor. For the Al stack, the first-pass escape probabilities of the optimal faces are 0.48 and 0.54.

In the benchmark, an axisymmetric freeform lenslet with 13 variables (a spline profile, the height, and the thicknesses of the two transport layers) was compared with a hemispherical lenslet with 3 variables, using LightTools ray tracing validated against fabricated devices (main refs. 8 and 9). The best freeform design exceeded the best hemisphere by a factor of 1.013 in total EQE (1.005 to 1.013 in four independent searches).

---

## Note S6. Fabricated devices

The green devices use ITO (150 nm) / TAPC (105 nm) / TCTA (10 nm) / TCTA:B3PyMPM:Ir(ppy)$_2$acac (25 nm) / B3PyMPM (42 nm) / LiF (1 nm) / Al (100 nm). The freeform lenslets differ between the two emitters: a tall lenslet with a height of about 2.5 radii was used for the orange devices, and a cup-shaped lenslet with a radius of 10.2 µm and a height of 14 µm for the green devices. At 1000 cd/m², the total EQE was 28.5%, 23.6%, and 23.3% for the bare, hemispherical, and freeform orange devices and 21.0%, 18.0%, and 17.8% for the green devices.

The ray tracing uses the back reflectance of the pixel, the Al-covered regions, and the uncovered regions together with the azimuth-resolved BSDFs of the lenses, and the calculated values are averaged over the orientation of the lens lattice and the goniometer geometry. The thicknesses of the two transport layers of the green stack were fitted to the angular profile of the bare devices (65 and 80 nm).

**Table S2.** Angular factors of the fabricated devices (ray tracing: average over the measurement geometry; measured: mean over the devices).

| Emitter | Device | Ray tracing | Measured |
| --- | --- | --- | --- |
| Orange | Bare (calibration) | 1.01 | 1.01 |
| Orange | Hemispherical MLA | 0.64 | 0.66 |
| Orange | Freeform MLA | 0.97 | 1.07 |
| Green | Bare (calibration) | 1.01 | 1.02 |
| Green | Hemispherical MLA | 0.68 | 0.71 |
| Green | Freeform MLA | 0.87 | 0.87 |
