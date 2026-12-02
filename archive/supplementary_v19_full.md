# Supplement 1

Reciprocity-based analysis of reflective and transmissive angular mixing for substrate light extraction in organic light-emitting diodes

References of the main text are cited as "main ref. n".

---

## Note S1. Model details and numerical checks

**Angular cutoff.** Angles near 90° carry almost no étendue but can return light at their own angle, and a few such states can dominate $\lambda_2$ without affecting the extraction. The spectral quantities ($\lambda_2$, $N_{\mathrm{mix}}$, $p_\infty$) are therefore evaluated on $\theta < 85°$, which excludes 0.76% of the étendue. $M$ is formed by dividing each row of this sub-block of $B_R$ by its sum, and $p_\infty$ is taken from the sub-block without this renormalization. All other quantities use the full range. Moving the cutoff between 80° and 90° changes the mean error of the reduced model by less than 0.3 pp. The absolute value of $\xi$ depends on the cutoff; for the hemispherical MLA it is 0.65, 0.47, and 0.31 at 80°, 85°, and 90°.

**Complete reciprocal mixing.** For $B_R(\theta_i,\theta_r) = [1-B_T(\theta_i)][(1-m)\delta_{ir} + m\,q(\theta_r)]$, detailed balance requires $g(\theta_i)[1-B_T(\theta_i)]q(\theta_r) = g(\theta_r)[1-B_T(\theta_r)]q(\theta_i)$, i.e., $q \propto g\,(1-B_T)$. With this $q$, $p_{\mathrm{mix}} = \sum_\theta q\,B_T = (p - \langle B_T^2\rangle)/(1-p) = p - \sigma_p^2/(1-p)$, where $\langle\cdot\rangle$ is the mean over $g(\theta)$. For $m = 1$, the light returned at the first pass, $P_{\mathrm{sub}}(1-B_T)^{\mathsf T}$, is incident again with the distribution $u = q\,R_{\mathrm{LED}}$, and each further pass multiplies it by $u\,(1-B_T)^{\mathsf T}$; the sum of this geometric series is main-text Eq. (7).

**Reference, not a bound.** Other reciprocal reflection matrices with the same $B_T(\theta)$ exist. Two states with $g$ = (0.5, 0.5), $B_T$ = (0.4, 0), $R_{\mathrm{LED}}$ = 0.8, and all light launched into the second state give $\eta$ = 0.375 for the rank-one matrix [[0.225, 0.375], [0.375, 0.625]]. The matrix [[0, 0.6], [0.6, 0.4]] has the same row sums and is also reciprocal, but gives $\eta$ = 0.427. Among the structures studied, only two wavy surfaces exceed $\eta_{\mathrm{mix}}$, by at most 0.4 pp.

**Late-pass escape ratio.** $\tilde p$ is the probability that uniform-radiance light leaves the truncated angular range in one pass, by escape or by return beyond the cutoff ($\tilde p - p < 0.008$). Because $B_R$ is self-adjoint in the inner product weighted by $g$, $\min_\theta B_T(\theta) \le p_\infty \le \tilde p$.

**Numerical checks.** Ray noise, the spread over geometric realizations, a larger supercell, and the bin width change $\eta_{\mathrm{sta}}$ by at most 0.34 pp. The traced matrices are used without symmetrization; symmetrizing them changes $\eta_{\mathrm{sta}}$ by at most 0.04 pp. Treating the s and p polarizations as separate channels shifts $\eta_{\mathrm{sta}}$ of the hemispherical MLA by 0.6–1.5 pp, but the gain from complete mixing by at most 0.4 pp.

---

## Note S2. Devices and structures

**Table S1.** Device stacks (from the cathode to the substrate).

| Device | Cathode | ETL | EML | HTL-side layers | Anode | Substrate | $A'$ at 550 nm |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Al | Al 100 nm | B3PyMPM 61.3 nm | TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd 25 nm | TCTA 10 nm / TAPC 97.5 nm | ITO 150 nm | glass, $n$ = 1.51 | 0.167 |
| Ag | Ag 100 nm | B3PyMPM 61.3 nm | as Al | TCTA 10 nm / TAPC 97.5 nm | ITO 150 nm | glass, $n$ = 1.51 | 0.044 |
| Low loss | Ag 100 nm | B3PyMPM 200 nm | as Al | TAPC 180 nm | ITO 50 nm | glass, $n$ = 1.51 | 0.026 |

**Fig. S1.** Device inputs at 550 nm. (a) Radiance launched into the substrate on the first pass, relative to its mean over 0–20°. (b) Angle-resolved reflectance $R_{\mathrm{LED}}(\theta)$ seen from the substrate. The dotted line marks the critical angle of the glass/air interface. *(`figS11_device_inputs.png`)*

**Structures.** In the height-field tracer, the surface $z = h(x, y)$ separates the index-matched medium ($n$ = 1.51) from air, and rays are reflected or refracted with the unpolarized Fresnel coefficients (20,000 rays per 1° bin, 10,000 for wavy surfaces). Random MLAs tile a 6 × 6 supercell: the shape spread $s$ perturbs the control points of the quarter-circle profile, the height spread scales each lenslet by $1\pm s$, and the position jitter displaces each center by a fraction of the pitch. Wavy surfaces are periodic Gaussian-correlated height fields scaled to a prescribed rms slope. Scattering layers are non-absorbing Henyey–Greenstein slabs combined with the flat exit face by the adding method.

**Table S2.** The 38 structures at 550 nm. $\eta$: full series for the Al, Ag, and low-loss (LL) devices. Last column: reciprocal reduced model minus full series (Al device). A, lenslet shape spread $s$; B, height spread; C, position jitter; C2, as C with ±20% radius spread; W, wavy surface of the given rms slope. Scattering layers are labeled by $g$ and $\tau^*$, and MLAs by the benchmark objective of the optimum they reproduce (Note S5).

| Structure | p | N_mix | ξ | η Al | η Ag | η LL | err. recip. Al (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| planar | 0.398 | ∞ | 0.00 | 0.384 | 0.356 | 0.664 | -0.00 |
| scatter g0.0_t0.25 | 0.381 | 2.2 | 0.54 | 0.675 | 0.874 | 0.945 | -2.07 |
| scatter g0.0_t1.0 | 0.324 | 1.1 | 0.93 | 0.725 | 0.907 | 0.949 | -0.10 |
| scatter g0.8_t0.25 | 0.386 | 1.2 | 0.81 | 0.749 | 0.914 | 0.959 | -0.19 |
| scatter g0.8_t1.0 | 0.326 | 1.2 | 0.98 | 0.737 | 0.913 | 0.951 | -0.08 |
| scatter g0.9_t1.0 | 0.326 | 1.2 | 0.98 | 0.738 | 0.913 | 0.951 | -0.10 |
| scatter g0.8_t4.0 | 0.188 | 1.2 | 0.99 | 0.579 | 0.838 | 0.901 | -0.06 |
| MLA free_20-40 | 0.429 | 3.8 | 0.58 | 0.788 | 0.925 | 0.967 | -0.69 |
| MLA free_40-60 | 0.425 | 7.5 | 0.39 | 0.789 | 0.929 | 0.961 | -1.11 |
| MLA free_60-80 | 0.417 | 3.0 | 0.79 | 0.785 | 0.929 | 0.966 | -1.46 |
| MLA free_total | 0.424 | 4.6 | 0.46 | 0.771 | 0.914 | 0.961 | -0.89 |
| MLA hemi_0-20 | 0.423 | 7.3 | 0.44 | 0.790 | 0.924 | 0.964 | -0.38 |
| MLA hemi_20-40 | 0.422 | 7.0 | 0.47 | 0.793 | 0.926 | 0.964 | -0.21 |
| MLA hemi_40-60 | 0.425 | 8.0 | 0.42 | 0.783 | 0.920 | 0.965 | -0.64 |
| MLA hemi_60-80 | 0.420 | 6.2 | 0.50 | 0.792 | 0.926 | 0.965 | -0.24 |
| MLA hemi_total | 0.422 | 7.1 | 0.47 | 0.792 | 0.925 | 0.964 | -0.27 |
| A_shape0.0 | 0.422 | 7.0 | 0.50 | 0.794 | 0.927 | 0.965 | -0.15 |
| A_shape0.1 | 0.421 | 3.8 | 0.65 | 0.797 | 0.931 | 0.966 | -0.30 |
| A_shape0.2 | 0.421 | 2.7 | 0.78 | 0.799 | 0.934 | 0.966 | -0.28 |
| A_shape0.4 | 0.422 | 2.5 | 0.80 | 0.794 | 0.932 | 0.966 | -0.40 |
| A_shape0.7 | 0.426 | 1.9 | 0.79 | 0.788 | 0.929 | 0.966 | -0.27 |
| A_shape1.0 | 0.428 | 1.9 | 0.77 | 0.785 | 0.927 | 0.966 | -0.23 |
| B_aspect0.2 | 0.422 | 7.1 | 0.43 | 0.795 | 0.928 | 0.965 | -0.20 |
| B_aspect0.4 | 0.422 | 6.0 | 0.50 | 0.797 | 0.930 | 0.966 | -0.18 |
| B_aspect0.6 | 0.423 | 4.1 | 0.69 | 0.799 | 0.933 | 0.968 | -0.19 |
| C2_jitter0.05_r20 | 0.421 | 4.2 | 0.66 | 0.798 | 0.931 | 0.966 | -0.12 |
| C2_jitter0.1_r20 | 0.421 | 3.5 | 0.70 | 0.796 | 0.930 | 0.966 | -0.15 |
| C2_jitter0.2_r20 | 0.420 | 3.7 | 0.69 | 0.799 | 0.932 | 0.966 | -0.13 |
| C2_jitter0.3_r20 | 0.420 | 3.2 | 0.74 | 0.796 | 0.932 | 0.966 | -0.21 |
| C_jitter0.05 | 0.421 | 6.2 | 0.50 | 0.796 | 0.928 | 0.965 | -0.15 |
| C_jitter0.1 | 0.421 | 5.0 | 0.57 | 0.797 | 0.930 | 0.966 | -0.15 |
| C_jitter0.2 | 0.421 | 3.9 | 0.66 | 0.798 | 0.932 | 0.966 | -0.18 |
| C_jitter0.3 | 0.420 | 3.5 | 0.70 | 0.798 | 0.932 | 0.966 | -0.20 |
| W_slope0.2 | 0.402 | 2.2 | 0.35 | 0.608 | 0.815 | 0.933 | -2.71 |
| W_slope0.4 | 0.410 | 1.2 | 0.63 | 0.719 | 0.896 | 0.957 | -1.27 |
| W_slope0.7 | 0.417 | 1.2 | 0.81 | 0.773 | 0.923 | 0.965 | -0.37 |
| W_slope1.0 | 0.422 | 1.1 | 0.87 | 0.792 | 0.932 | 0.968 | -0.07 |
| W_slope1.5 | 0.427 | 1.2 | 0.88 | 0.801 | 0.935 | 0.968 | -0.09 |

---

## Note S3. Accuracy and limits of the reduced model

**Table S3.** Error of the reduced and fully randomized models by structure class (pp; 342 cases, three devices, 500, 550, and 600 nm).

| Class | cases | reciprocal mean | reciprocal max | q ∝ w mean | q ∝ w max | fully randomized mean | fully randomized max |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Planar | 9 | 0.00 | 0.00 | 0.00 | 0.00 | 44.05 | 59.89 |
| Scattering layers | 54 | 0.29 | 2.49 | 0.96 | 4.67 | 1.83 | 11.14 |
| Hemispherical and freeform MLAs | 81 | 0.41 | 2.09 | 0.38 | 2.22 | 3.45 | 12.33 |
| Random lens arrays (A, B, C) | 153 | 0.16 | 0.51 | 0.44 | 1.93 | 2.41 | 10.89 |
| Wavy, rms slope ≥ 0.7 | 27 | 0.19 | 1.06 | 1.11 | 3.07 | 1.61 | 5.57 |
| Wavy, rms slope ≤ 0.4 | 18 | 1.40 | 2.99 | 5.40 | 10.51 | 8.66 | 21.73 |
| All | 342 | 0.30 | 2.99 | 0.81 | 10.51 | 3.93 | 59.89 |

**Ray tracing without the azimuthal average.** Rays were launched with the first-pass distribution (Al device, 550 nm), traced through the height field and, when returned, absorbed with probability $1-R_{\mathrm{LED}}(\theta)$ or reflected specularly at a new lateral position ($10^6$ rays per case). Nine structures were chosen after the reduced model had been fixed (Table S4). Without the two cone arrays, the reduced model has a mean error of 0.48 pp and a maximum of 3.3 pp over three devices and three wavelengths. For the 45° and 60° cones, the maximum errors over these nine cases are 20 and 14 pp.

**Table S4.** Multi-pass ray tracing and out-of-sample structures (Al device, 550 nm; reduced and fully randomized models minus full series).

| Structure | $p$ | $N_{\mathrm{mix}}$ | $\xi$ | $\eta_{\mathrm{sta}}$ full series | direct, $(\theta,\phi)$ | direct, $\phi$ re-randomized | reduced − full (pp) | fully randomized − full (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hemispherical MLA (main set) | 0.422 | 7.1 | 0.47 | 0.7918 | 0.7878 ± 0.0004 | 0.7913 | -0.27 | +2.24 |
| freeform MLA, 40–60° (main set) | 0.425 | 7.5 | 0.39 | 0.7887 | 0.7882 ± 0.0004 | 0.7886 | -1.11 | +2.69 |
| wavy, rms slope 0.2 (main set) | 0.402 | 2.2 | 0.35 | 0.6084 | 0.6087 ± 0.0005 | 0.6093 | -2.71 | +19.29 |
| wavy, rms slope 1.0 (main set) | 0.422 | 1.1 | 0.87 | 0.7924 | 0.7916 ± 0.0004 | 0.7917 | -0.07 | +2.15 |
| spherical caps, 60° contact | 0.418 | 2.0 | 0.74 | 0.7761 | — | — | -0.24 | +3.51 |
| spherical caps, 35° contact | 0.410 | 1.4 | 0.66 | 0.7273 | 0.7258 ± 0.0004 | 0.7260 | -1.82 | +7.90 |
| paraboloids | 0.425 | 2.7 | 0.71 | 0.8010 | — | — | -0.27 | +1.50 |
| cones, 45° side | 0.423 | ∞ | 0.23 | 0.7838 | — | — | -3.53 | +3.06 |
| cones, 60° side | 0.431 | 68.2 | 0.68 | 0.7866 | 0.7808 ± 0.0004 | 0.7865 | -2.55 | +3.26 |
| Gaussian bumps | 0.424 | 1.6 | 0.70 | 0.7573 | — | — | -0.34 | +5.76 |
| random mix of cones and hemispheres | 0.427 | 2.7 | 0.76 | 0.7951 | 0.7937 ± 0.0004 | 0.7947 | -0.11 | +2.17 |
| ring-spectrum wavy, slope 0.6 | 0.413 | 1.3 | 0.76 | 0.7565 | 0.7551 ± 0.0004 | 0.7567 | -0.72 | +5.18 |
| ring-spectrum wavy, slope 1.2 | 0.424 | 1.2 | 0.86 | 0.7934 | — | — | -0.11 | +2.18 |

**Limits.** The 45° cones retroreflect light within 0–4° into the same range, which gives a closed set and $\lambda_2 = 1$. The 60° cones have $\lambda_2$ = 0.985, but this slow mode carries little of the returned light. This is measured by the weighted relaxation rate $\lambda_{\mathrm{eff}} = \sum_{\ell \ge 2} a_\ell^2 \lambda_\ell/\sum_{\ell \ge 2} a_\ell^2$, where $a_\ell$ are the amplitudes of the first returned light in the eigenmodes of $M$. Twelve further structures (cones, pyramids, and prism gratings) were classified from $M$ before the multi-pass series was evaluated. The 45° pyramids and prisms are reducible, were predicted to fail, and fail with maximum errors of 21 and 23 pp. The condition $\lambda_2 - \lambda_{\mathrm{eff}} \le 0.35$ did not discriminate, and the eight structures that passed both conditions have a mean error of 1.4 pp and a maximum of 7.5 pp. Setting $m = 1-\lambda_{\mathrm{eff}}$ instead of $m = 1-\lambda_2$ lowers the maximum error of the 60° cones from 14 to 0.8 pp, but it raises that of the library from 3.0 to 3.7 pp and does not help for reducible structures. For faceted structures, a further source of error is that the reflected light is redirected into a few directions rather than spread in proportion to $g\,(1-B_T)$; the 30° cones, for which $\lambda_2$ and $\lambda_{\mathrm{eff}}$ nearly coincide, still have a maximum error of 4.9 pp.

---

## Note S4. Reflective and transmissive mixing

**Device reflection matrix.** Energy conservation fixes the row sums of the device reflection matrix, $\sum_{\theta_r} D(\theta_i,\theta_r) = R_{\mathrm{LED}}(\theta_i)$, and reciprocity requires $g(\theta_i) D(\theta_i,\theta_r) = g(\theta_r) D(\theta_r,\theta_i)$. A rank-one matrix $a(\theta_i)\,b(\theta_r)$ satisfies the second condition only if $b \propto g\,a$, and the first then gives $a \propto R_{\mathrm{LED}}$, which is main-text Eq. (8). For the three stacks of this work, $|p_D - p| < 0.008$ for all structures. As a counterexample, a top-emitting microcavity with a 20 nm Ag cathode absorbs most strongly inside the escape cone (reflectance 0.63 inside and 0.92 outside), which gives $p_D$ = 0.316 against $p$ = 0.355.

**Scattering volumes.** Non-absorbing Henyey–Greenstein volumes with $g$ = 0.9 and $\tau^*$ = 0.5 under the planar face reach $\eta_{\mathrm{sta}}$ = 0.764, 0.923, and 0.959 in the Al, Ag, and low-loss devices at 550 nm. The planar interface gives 0.384, 0.356, and 0.664, and an ideal lossless randomizer gives 0.798, 0.937, and 0.962, so the volumes recover 92%, 97%, and 99% of the difference. Under the hemispherical MLA, a volume with $g$ = 0.8 gives 0.792 at $\tau^*$ = 0.25 (0.792 without the volume) and 0.734 at $\tau^*$ = 1.

**Gain by device and wavelength.** Table S5 gives the gain from complete mixing by the structure. It is large only when the cavity launches light into angles that the hemispherical MLA transmits poorly (Al and Ag at 500 nm, low loss at 600 nm).

**Table S5.** Gain from complete mixing by the structure and realized gain from randomization (pp). First pass: first-pass escape probability of the hemispherical MLA ($p$ = 0.422). Last two columns: best random MLA and wavy surface of slope 1.5 minus the hemispherical MLA.

| Device, wavelength | first pass | gain, hemispherical MLAs | gain, all non-planar | best random − hemisphere | wavy (1.5) − hemisphere |
| --- | --- | --- | --- | --- | --- |
| Al, 500 nm | 0.363 | 5.7 to 6.4 | -0.6 to 6.4 | +3.6 | +5.8 |
| Al, 550 nm | 0.433 | 1.3 to 1.7 | -0.4 to 1.8 | +0.5 | +0.9 |
| Al, 600 nm | 0.462 | 0.1 to 0.3 | -0.2 to 1.2 | +0.0 | -0.3 |
| Al, spectrally weighted | — | 0.4 to 0.6 | -0.2 to 1.1 | +0.2 (best random or wavy) | — |
| Ag, 500 nm | 0.326 | 8.4 to 9.4 | -0.4 to 9.4 | +5.7 | +8.4 |
| Ag, 550 nm | 0.413 | 1.1 to 1.5 | -0.3 to 2.0 | +0.7 | +1.0 |
| Ag, 600 nm | 0.462 | 0.3 to 0.4 | -0.1 to 1.2 | +0.0 | +0.1 |
| Ag, spectrally weighted | — | 0.6 to 0.9 | -0.2 to 1.4 | +0.5 (best random or wavy) | — |
| low loss, 500 nm | 0.467 | 0.2 to 0.3 | -0.1 to 0.8 | +0.1 | +0.1 |
| low loss, 550 nm | 0.458 | 0.1 to 0.1 | -0.0 to 0.4 | +0.3 | +0.4 |
| low loss, 600 nm | 0.382 | 3.2 to 4.0 | -0.1 to 4.3 | +3.0 | +4.0 |
| low loss, spectrally weighted | — | 1.8 to 2.2 | -0.1 to 2.2 | +2.0 (best random or wavy) | — |

**Slab with a back reflector.** The slab of main-text Fig. 2(e) has an internal isotropic source and an angle-independent back reflectance $R$. Table S6 gives the results for textured exit faces.

**Table S6.** Slab with a textured exit face and a back reflector (isotropic internal source, specular back reflectance $R$).

| Exit face | $n$ | $R$ | $p$ | $p_{\mathrm{mix}}$ | No mixing | Mixing at exit face | Mixing at back reflector |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hemispherical MLA | 1.51 | 0.90 | 0.421 | 0.384 | 0.850 | 0.870 | 0.879 |
| Hemispherical MLA | 1.51 | 0.98 | 0.421 | 0.384 | 0.962 | 0.971 | 0.973 |
| Hemispherical MLA | 2.4 | 0.90 | 0.152 | 0.150 | 0.632 | 0.640 | 0.643 |
| Hemispherical MLA | 2.4 | 0.98 | 0.152 | 0.150 | 0.894 | 0.899 | 0.900 |
| Hemispherical MLA | 3.5 | 0.90 | 0.064 | 0.064 | 0.405 | 0.406 | 0.407 |
| Hemispherical MLA | 3.5 | 0.98 | 0.064 | 0.064 | 0.772 | 0.774 | 0.774 |
| Wavy, rms slope 0.4 | 1.51 | 0.90 | 0.410 | 0.244 | 0.818 | 0.815 | 0.874 |
| Wavy, rms slope 0.4 | 1.51 | 0.98 | 0.410 | 0.244 | 0.955 | 0.954 | 0.972 |
| Wavy, rms slope 0.4 | 2.4 | 0.90 | 0.141 | 0.108 | 0.564 | 0.563 | 0.622 |
| Wavy, rms slope 0.4 | 2.4 | 0.98 | 0.141 | 0.108 | 0.863 | 0.863 | 0.891 |
| Wavy, rms slope 0.4 | 3.5 | 0.90 | 0.057 | 0.050 | 0.349 | 0.350 | 0.377 |
| Wavy, rms slope 0.4 | 3.5 | 0.98 | 0.057 | 0.050 | 0.726 | 0.727 | 0.751 |
| Wavy, rms slope 1.0 | 1.51 | 0.90 | 0.422 | 0.369 | 0.866 | 0.866 | 0.879 |
| Wavy, rms slope 1.0 | 1.51 | 0.98 | 0.422 | 0.369 | 0.970 | 0.970 | 0.973 |
| Wavy, rms slope 1.0 | 2.4 | 0.90 | 0.150 | 0.145 | 0.631 | 0.631 | 0.639 |
| Wavy, rms slope 1.0 | 2.4 | 0.98 | 0.150 | 0.145 | 0.895 | 0.895 | 0.898 |
| Wavy, rms slope 1.0 | 3.5 | 0.90 | 0.062 | 0.061 | 0.396 | 0.395 | 0.399 |
| Wavy, rms slope 1.0 | 3.5 | 0.98 | 0.062 | 0.061 | 0.766 | 0.765 | 0.768 |

**Light trapping.** The face matrices of Table S6 were used as the front face of a weakly absorbing slab with a lossless back reflector, illuminated from air within 10° of the normal. Four cases share the same front-face transmission: (A) the traced face and a specular back reflector, (B) complete mixing of the light reflected by the front face, (C) a Lambertian back reflector, and (D) both B and C (Table S7).

**Table S7.** Weakly absorbing slab with a textured front face and a lossless back reflector. Coupled: fraction of the incident power that enters the slab. A–D: path enhancement, absorptance/($\alpha d$), at $\alpha d = 10^{-3}$. Last column: absorptance at $\alpha d$ = 0.05 for B / C.

| $n$ | Front face | $p$ | $p_{\mathrm{mix}}$ | Coupled | A | B: mixing in reflection at the front | C: Lambertian back | D: B and C | $4n^2$ | Absorptance, $\alpha d$ = 0.05 (B / C) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.51 | Planar | 0.398 | 0.055 | 0.96 | 2.0 | 5.3 | 9.4 | 9.4 | 9.1 | 0.120 / 0.303 |
| 1.51 | Hemispherical MLA | 0.421 | 0.384 | 0.99 | 5.9 | 8.8 | 8.9 | 9.0 | 9.1 | 0.281 / 0.301 |
| 1.51 | Wavy, rms slope 0.4 | 0.410 | 0.244 | 0.95 | 3.1 | 3.4 | 9.0 | 9.0 | 9.1 | 0.124 / 0.299 |
| 1.51 | Wavy, rms slope 1.0 | 0.422 | 0.369 | 0.97 | 7.3 | 7.4 | 8.8 | 8.8 | 9.1 | 0.239 / 0.300 |
| 2.4 | Planar | 0.137 | 0.033 | 0.83 | 2.0 | 17.8 | 23.4 | 23.5 | 23.0 | 0.188 / 0.477 |
| 2.4 | Hemispherical MLA | 0.152 | 0.150 | 0.91 | 20.5 | 22.7 | 23.0 | 23.0 | 23.0 | 0.494 / 0.508 |
| 2.4 | Wavy, rms slope 0.4 | 0.141 | 0.108 | 0.83 | 17.1 | 17.1 | 22.6 | 22.6 | 23.0 | 0.317 / 0.474 |
| 2.4 | Wavy, rms slope 1.0 | 0.150 | 0.145 | 0.91 | 23.1 | 23.0 | 23.5 | 23.5 | 23.0 | 0.483 / 0.515 |
| 3.5 | Planar | 0.055 | 0.020 | 0.69 | 2.0 | 38.4 | 46.6 | 46.7 | 49.0 | 0.241 / 0.533 |
| 3.5 | Hemispherical MLA | 0.064 | 0.064 | 0.82 | 45.0 | 47.6 | 48.1 | 48.1 | 49.0 | 0.613 / 0.621 |
| 3.5 | Wavy, rms slope 0.4 | 0.057 | 0.050 | 0.72 | 43.4 | 43.5 | 47.3 | 47.3 | 49.0 | 0.469 / 0.556 |
| 3.5 | Wavy, rms slope 1.0 | 0.062 | 0.061 | 0.88 | 53.1 | 52.9 | 53.4 | 53.3 | 49.0 | 0.652 / 0.672 |

**Table S8.** Robustness of the central result. Gains are changes of $\eta_{\mathrm{sta}}$ in pp for complete mixing, for the 37 non-planar structures unless stated otherwise.

| Condition | Result | Source |
| --- | --- | --- |
| Al, Ag, and low-loss devices, 550 nm | Reflective mixing by the structure: −0.4 to +1.8 (Al), at most 2.0 (Ag) and 0.4 (low loss). Mixing at the device: +1.5 to +4.1 for lens arrays (Al) | Table S5 |
| Spectral weighting, 400–700 nm | Reflective mixing: at most 1.1, 1.4, and 2.2 (Al, Ag, low loss). Mixing at the device: 1.1–3.3 for lens arrays (Al) | Table S5 |
| First pass not matched to $B_T(\theta)$, 500 nm | Reflective mixing: 5.7–6.4 (Al) and 8.4–9.4 (Ag) for the hemispherical MLA | Table S5 |
| Exit medium with $n$ = 1.5–3.5 (slab, $R$ = 0.90) | Textured faces within 1.1 of the fully randomized model at $n \ge 2.4$; mixing at the exit face at most 2.0 | Table S6 |
| Numerical parameters, bin width, and reciprocity residual | $\eta_{\mathrm{sta}}$ changes by at most 0.34, $N_{\mathrm{mix}}$ by at most 0.24 | Note S1 |
| Separate s and p channels | Complete-mixing gain changes by at most 0.4 | Note S1 |
| Ray tracing without the azimuthal average | Within 0.6 of the full series | Table S4 |
| Angular cutoff of the spectral quantities, 80–90° | Mean error of the reduced model changes by less than 0.3 | Note S1 |

---

## Note S5. Étendue bound and freeform benchmark

**Radiance-ordered bound.** In one pass, the power that a passive structure can transmit into air is bounded by the power obtained when the étendue of the escape cone, $1/n^2$ in units of the substrate étendue, is filled with the brightest internal radiance first (main ref. 32). For uniform radiance the bound is 0.439, and with the first-pass radiance of the Al device at 550 nm it is 0.540.

**Freeform benchmark.** An axisymmetric freeform MLA with 13 variables (a seven-point spline profile, the height scale, and the thicknesses of the two transport layers) was compared with a hemispherical MLA with 3 variables on the Al platform, using LightTools ray tracing validated against fabricated devices (main refs. 8 and 9). The total EQE and the EQE in four polar bands were optimized separately, and each optimum was re-evaluated three times at 50,000 rays and 151 wavelengths (Table S9). Ratios below unity are search failures, because the hemisphere lies in the freeform design space, and the gains are therefore the best of two to four searches.

**Table S9.** Freeform versus hemisphere (Al platform, LightTools). $G_j$: ratio of the best freeform EQE to the best hemispherical EQE. Last column: range of this ratio over independent searches, with the number of searches in parentheses.

| Objective | Hemisphere | Best freeform | $G_j$ | Independent searches |
| --- | --- | --- | --- | --- |
| 0–20° | 0.06682 | 0.06699 | 1.003 | 0.946–1.003 (2) |
| 20–40° | 0.16591 | 0.16628 | 1.002 | 0.966–1.002 (2) |
| 40–60° | 0.18503 | 0.19802 | 1.070 | 1.046–1.070 (2) |
| 60–80° | 0.13589 | 0.14075 | 1.036 | 1.020–1.036 (2) |
| Total EQE | 0.54679 | 0.5539 | 1.013 | 1.005–1.013 (4) |

---

## Note S6. Fabricated devices

**Devices and measurement.** The green devices use ITO (150 nm) / TAPC (105 nm) / TCTA (10 nm) / TCTA:B3PyMPM:Ir(ppy)$_2$acac (4 wt%, 25 nm) / B3PyMPM (42 nm) / LiF (1 nm) / Al (100 nm). The angular factor uses a natural cubic spline through the measured points and $I(90°) = 0$. For the green devices, scans taken with a tilted sample were corrected with the tilt obtained from the asymmetry between positive and negative angles. Three data sets were excluded: device S4D3 (intensity maximum at −40°), device G-S5D3 (intensity at 40–60° above that of the other freeform devices by up to 0.15), and one scan of the green hemispherical device with outliers. For the green freeform devices, 70–80° is excluded because of a second maximum at −70° that we attribute to stray light from the edges of the lens glass.

**Model.** The back reflectance is computed for the pixel, for the Al-covered regions, and for the uncovered regions. The BSDFs of the lenses are traced with the azimuth resolved relative to the hexagonal lattice, and the goniometer is modeled with its scan plane, rotation axis, and photodiode size; the model ranges cover these geometries. One internal efficiency per emitter (0.89 for orange and 0.95 for green) is fixed on the bare devices. For the green stack, the B3PyMPM and TAPC thicknesses were fitted to the bare angular profile (65 and 80 nm). The measured EQE of the lens devices is 84–91% of the model value, whereas the angular factors agree; the origin of this difference was not identified. An angle-independent loss in the attached lens glass would be consistent with both observations, since it changes the angular factors by at most 0.02.

**Table S10.** Orange devices. EQE$_{\max}$: maximum above turn-on (voltage, luminance). EQE$_{\geq 3.4\,\mathrm{V}}$: maximum at 3.4 V and above. Angular factor at EQE$_{\max}$.

| Device | Structure | EQE$_{\max}$ (%) | at V (cd/m²) | EQE$_{\geq 3.4\,\mathrm{V}}$ (%) | Angular factor |
| --- | --- | --- | --- | --- | --- |
| S1D1 | bare | 31.3 | 3.0 (24) | 29.7 | 1.01 |
| S1D2 | bare | 30.6 | 2.2 (1.6) | 27.7 | 1.08 |
| S2D2 | bare | 33.3 | 2.2 (2.2) | 30.7 | 0.95 |
| S4D1 | bare | 34.1 | 2.4 (5.6) | 31.4 | 1.02 |
| S5D2 | bare | 31.8 | 2.6 (70) | 30.8 | 0.97 |
| S1D3 | freeform | 25.9 | 2.3 (1.1) | 22.9 | 1.13 |
| S2D3 | freeform | 31.4 | 2.2 (2.3) | 26.7 | 0.99 |
| S3D3 | freeform | 30.4 | 2.2 (2.6) | 23.7 | 1.11 |
| S5D3 | freeform | 33.7 | 2.2 (3.3) | 28.7 | 1.03 |
| S1D4 | hemispherical | 23.8 | 2.6 (38) | 22.9 | 0.63 |
| S2D4 | hemispherical | 27.7 | 2.6 (84) | 27.1 | 0.69 |
| S3D2 | hemispherical | 24.4 | 2.2 (2.0) | 22.5 | 0.63 |
| S4D2 | hemispherical | 25.9 | 2.4 (9.0) | 25.3 | 0.71 |
| S5D4 | hemispherical | 24.7 | 2.6 (92) | 24.1 | 0.66 |

**Table S11.** Green devices. Tilt: shift fitted to the asymmetry between positive and negative angles. Angular factor per scan (freeform without 70–80°). EQE$_{0°}$: Lambertian-equivalent on-axis EQE. EQE: EQE$_{0°}$ times the mean angular factor.

| Device | Structure | Scans used | Tilt (°) | Angular factor | EQE$_{0°}$ (%) | EQE (%) |
| --- | --- | --- | --- | --- | --- | --- |
| G-S1D4 | bare | 4 | −13.3 to 1.3 | 0.99–1.03 | 22.4 | 22.7 |
| G-S2D2 | bare | 3 | −1.6 to 0.6 | 1.01–1.03 | 21.9 | 22.3 |
| G-S3D2 | hemispherical | 6 (of 7) | −13.4 to −8.2 | 0.69–0.73 | 26.9 | 19.1 |
| G-S1D3 | freeform | 4 | −0.9 to −0.1 | 0.82–0.83 | 21.1 | 17.4 |
| G-S2D3 | freeform | 5 | −1.0 to 1.0 | 0.85–0.90 | 22.4 | 19.7 |
| G-S3D3 | freeform | 3 | −2.0 to −1.2 | 0.89–0.90 | 22.7 | 20.3 |

**Table S12.** Angular factors of the fabricated devices. Model: range over the orientation of the lens lattice and the goniometer geometry. Measured: mean ± standard deviation. The bare rows show the calibrated model.

| Emitter | Device | Model | Measured | Sample |
| --- | --- | --- | --- | --- |
| Orange | Bare (calibration) | 0.99–1.02 | 1.01 ± 0.05 | 5 devices |
| Orange | Hemispherical MLA | 0.62–0.68 | 0.66 ± 0.04 | 5 devices |
| Orange | Freeform MLA | 0.92–1.04 | 1.07 ± 0.07 | 4 devices |
| Green | Bare (calibration) | 1.00–1.02 | 1.02 | 2 devices |
| Green | Hemispherical MLA | 0.65–0.71 | 0.71 ± 0.02 | 1 device, 6 scans |
| Green | Freeform MLA | 0.83–0.91 | 0.87 ± 0.04 | 3 devices |
