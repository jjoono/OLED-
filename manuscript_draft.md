# Reciprocity-based analysis of reflective and transmissive angular mixing for substrate light extraction in organic light-emitting diodes

**Authors** — [TBD]

---

## Abstract

Light-extraction structures attached to the substrate of organic light-emitting diodes (OLEDs) all release, step by step, the light that travels back and forth between the structure and the device, but the way in which they release it differs from structure to structure. In this work, we describe the angle-dependent escape probability and the return characteristics of a structure with a single matrix and use optical reciprocity to explain this difference. Microlens arrays and shallow textured surfaces have a high escape probability only within a limited range of angles, so that the light at these angles leaves first and the escape probability decreases from pass to pass. Even if such a face mixes the light in reflection, reciprocity returns it mainly to angles from which it can hardly escape, and the escape probability of the mixed light is reduced by an amount set by the angular variance of the escape probability. In contrast, a scattering layer mixes the light while it crosses the volume and has no such penalty, but its escape probability is lower because of backscattering. For a planar interface, complete mixing at the interface raises the substrate-to-air efficiency only from 0.38 to 0.49, whereas mixing in transmission gives 0.80, and for microlens arrays no kind of mixing changes the efficiency by more than a few percentage points. These results show that the fully randomized model of statistical ray optics applies to transmissive mixing only, and they provide a criterion for judging the benefit of mixing from the angular distribution of the escape probability. Angle-resolved measurements on microlens devices with two emitters support the inputs of the model.

---

## 1. Introduction

Organic light-emitting diodes (OLEDs) offer area emission, high color purity, and compatibility with a wide range of processes, and they are now established in displays and are extending to lighting [REF]. This success owes much to the development of materials such as efficient emitters with high color purity. Internal quantum efficiencies close to 100% have been reported, and emission layers with a horizontal dipole ratio close to 100% have recently been realized [REF]. Together with careful optical design based on the microcavity, these advances have led to planar OLEDs with an external quantum efficiency (EQE) above 40% [REF]. However, although the internal quantum efficiency and the horizontal dipole ratio are both close to 100%, the light extraction efficiency (LEE) remains far below this level, because much of the generated light is lost to waveguided and surface-plasmon modes, to electrode absorption, and to total internal reflection (TIR) at the interface between the substrate and air [1,2].

Various light-extraction techniques have been proposed to solve this problem. Microlens arrays (MLAs), scattering layers, corrugated structures, and textured films are representative examples [3–7], and they have raised the efficiency above that of planar devices. A macroscopic half-ball lens removes most of the substrate loss and gives an even higher efficiency [REF], but it conflicts with the area emission of OLEDs, and its size makes it difficult to use in displays and lighting. With planar structures attached to the substrate, the reported EQEs mostly remain between 50% and 60% [8,9]. According to statistical ray optics, the efficiency with which the light in the substrate is extracted into air is determined by the escape probability and the round-trip loss of the device [10–12]. For fully randomized (FR) light, the substrate-to-air efficiency is $\eta = p/[p+(1-p)A']$, where $p$ is the escape probability of light with uniform radiance and $A'$ is the round-trip loss, and a recent study also pointed out that the round-trip loss sets the upper limit of the efficiency [13]. However, this expression assumes that the light is completely mixed at every pass. Real structures behave differently, since an MLA returns most of the unextracted light close to its angle of arrival, and even a structure that mixes the light does not spread it evenly over all angles. The round-trip loss of the device can be predicted with the transfer-matrix method or obtained from transmittance and reflectance measurements. For the structure, in contrast, the redistribution of the light has been calculated by ray tracing for individual structures [14–17], but there has been no relation that compares the escape characteristics of different structures within one framework or that gives the change of the escape probability by angular mixing. It has therefore been difficult to tell whether the efficiency of a given structure is limited by its escape probability, by insufficient mixing, or by the device loss, and whether a design that mixes the light faster [18] actually pays off.

In this work, we describe the escape characteristics of OLED light-extraction structures such as MLAs, scattering layers, and wavy surfaces with a single matrix representation and a small number of parameters. An MLA, which returns part of the incident light at the same angle, and a scattering layer, which mixes the light, are distinguished within the same representation by the escape probability $p$, its angular variance $\sigma_p^2$, and a mixing number. Optical reciprocity shows that the escape probability of the light mixed in reflection by the escape interface is reduced to $p - \sigma_p^2/(1-p)$, whereas the light mixed in a volume has no such penalty, and the light mixed at the device is penalized only if the device reflectance is correlated with the escape probability. As a result, no kind of mixing changes the efficiency of MLAs by more than a few percentage points (pp), whereas the position of the mixing is decisive for faces that rely on TIR. These relations make it possible to identify the factor that limits the efficiency of a given structure and to judge the benefit of a design with faster mixing in advance from the angular distribution of its escape probability. We evaluate 38 structures in three device stacks and validate the cavity and ray-tracing inputs of the model with angle-resolved measurements on fabricated MLA devices of two emitters.

---

## 2. Theory and methods

### 2.1 Angle-resolved model and reciprocity

Figure 1(a) illustrates the model. The polar angle inside the substrate is divided into bins $k$ with a width of 1° and an étendue of $w_k = \sin^2\theta_{k+1}-\sin^2\theta_k$, so that uniform radiance corresponds to a power proportional to $w_k$. Each time the light meets the structure, a fraction $p_k$ of the light in bin $k$ leaves into air and a fraction $B_R(i\to r)$ of the light in bin $i$ returns into bin $r$. Because the structures do not absorb, $p_i + \sum_r B_R(i\to r) = 1$. We write the return matrix as

$$
B_R = M\,\mathrm{diag}(1-\mathbf{p}), \tag{1}
$$

where each column of $M$ sums to one, so that $M$ is the transition matrix of a Markov chain on angle and $p = \sum_k w_k p_k/\sum_k w_k$ is the escape probability of light with uniform radiance. The vector $\mathbf{p}$ and the matrix $B_R$ are the azimuthally averaged transmission and reflection parts of the bidirectional scattering distribution function (BSDF) of the structure, which is obtained by ray tracing.

The launch vector $\mathbf{v}^{(0)}$ contains the power that the emitter couples into each bin, summed over azimuth and polarization and normalized to unity. The device reflects the returned light with its angle-resolved reflectance $R(\theta)$ and, unless stated otherwise, keeps its angle. If $\mathbf{v}^{(j)}$ denotes the light that meets the structure for the $(j+1)$th time, then

$$
\mathbf{v}^{(j+1)} = \mathrm{diag}\,\mathbf{R}\; B_R\,\mathbf{v}^{(j)} , \qquad \eta_{\mathrm{sta}} = \sum_{j\ge 0}\mathbf{p}^{\mathsf T}\mathbf{v}^{(j)} = \mathbf{p}^{\mathsf T}\left(I - \mathrm{diag}\,\mathbf{R}\; B_R\right)^{-1}\mathbf{v}^{(0)} , \tag{2}
$$

where $\eta_{\mathrm{sta}}$ is the substrate-to-air LEE and $p_j = \mathbf{p}^{\mathsf T}\mathbf{v}^{(j)}/\sum_k v^{(j)}_k$ is the escape probability at encounter $j$. The scalar loss $A' = 1-\sum_k w_k R_k/\sum_k w_k$ is used only for comparison with the FR model.

A passive, reciprocal structure obeys detailed balance in étendue [19,20],

$$
w_i B_R(i\to j) = w_j B_R(j\to i), \tag{3}
$$

so that $M$ is similar to a symmetric matrix and has real eigenvalues. The eigenvalue with the second-largest magnitude, $\lambda_2$, determines how fast an angular distribution relaxes to the stationary one, and we express this rate as a number of encounters,

$$
N_{\mathrm{mix}} = \frac{1}{1-|\lambda_2|} , \tag{4}
$$

which we call the angular mixing number. It is the per-pass analog of the transport factor in radiative transfer and of the relaxation time of a reversible Markov chain [21,22]. Figures 1(b)–1(d) show $M$ for three structures, where a planar interface keeps every angle and has $N_{\mathrm{mix}} = \infty$, whereas a Lambertian scatterer has $N_{\mathrm{mix}} = 1$. The largest eigenvalue of $B_R$ describes the light after many passes. This light escapes with a probability of $p_\infty = 1-\rho(B_R)$ per encounter, where $\rho$ is the spectral radius [23,24]. We define the late-pass escape ratio as $\xi = p_\infty/\tilde p$, where $\tilde p$ is the corresponding probability for light with uniform radiance. This ratio equals unity when long-lived light escapes as easily as Lambertian light and tends to zero when some angles neither escape nor mix. The spectral quantities are computed on the bins below 85°, as described in Note S1 of Supplement 1.

**Fig. 1.** Multi-pass extraction as a Markov chain on angle. (a) Schematic of the model. (b)–(d) Return matrices $M$ of (b) a planar interface, (c) the hemispherical MLA, and (d) a scattering layer. (e) Angular distribution of the light that meets the hemispherical MLA at encounter $j$. (f) Escape probability at encounter $j$ relative to $p$, where the open symbols show $p_{\mathrm{mix}}/p$ and the dotted line shows the FR model. *(`fig1_mixing_concept.png`)*

### 2.2 Reduced model and complete mixing at the escape interface

The reduced model keeps the $p(\theta)$ of a structure and replaces $M$ with a one-parameter family. A fraction $1-m$ of the returned light keeps its angle, and a fraction $m$ is spread over a fixed distribution $q$ as

$$
B_R(\theta_i\to\theta_r) = \left[1-p(\theta_i)\right]\left[(1-m)\,\delta_{ir} + m\,q(\theta_r)\right]. \tag{5}
$$

Equation (3) holds only for $q \propto w(1-p)$; the light spread into an angle is then proportional to the light returned by this angle. The same form appears in reciprocal reflectance models [25], whereas earlier multi-pass extraction models spread the returned light isotropically [11,15], which violates Eq. (3) whenever $p$ depends on angle. Because the kernel of Eq. (5) has the eigenvalues 1 and $1-m$, we set $m = 1-\lambda_2$.

For $m = 1$, the structure mixes the returned light completely, and this light escapes at the next encounter with a probability of

$$
p_{\mathrm{mix}} = \sum_r q_r p_r = p - \frac{\sigma_p^2}{1-p}, \qquad \sigma_p^2 = \frac{\sum_k w_k (p_k - p)^2}{\sum_k w_k}, \tag{6}
$$

while the multi-pass series takes the closed form

$$
\eta_{\mathrm{mix}} = \mathbf{p}\cdot\mathbf{v}^{(0)} + \frac{(\mathbf{p}\cdot\mathbf{u})\,[(\mathbf{1}-\mathbf{p})\cdot\mathbf{v}^{(0)}]}{1-(\mathbf{1}-\mathbf{p})\cdot\mathbf{u}}, \qquad u_k = R_k\,q_k . \tag{7}
$$

Equation (7) equals the FR model only if $p(\theta)$ is constant. The variance term is large for refractive surfaces because they transmit inside the critical cone and reflect everything outside it. For example, a planar interface has $p$ = 0.40 but $p_{\mathrm{mix}}$ = 0.06. Since the FR model assigns the probability $p$ to the mixed light, it overestimates the gain from mixing. Note that Eq. (7) is a reference value for rank-one reciprocal mixing rather than an upper bound.

### 2.3 Mixing in transmission and at the device

The penalty in Eq. (6) arises because the escape interface itself does the mixing. Reciprocity weights the redistribution in reflection by the return probability of the reflecting element, which is $1-p$ in this case. Mixing elsewhere is weighted differently, as summarized in Table 1. A lossless, non-reflecting layer that mixes the light in transmission spreads it in proportion to $w$ at every pass. The mixed light then escapes with the probability $p$, and the FR model is recovered exactly, regardless of the position of the layer in an index-matched substrate.

The device can also mix the light in reflection, for example at a diffusely reflecting electrode. In this case, the device reflection becomes a kernel $D$ with column sums of $R_i$ and with $w_i D(i\to j) = w_j D(j\to i)$. The rank-one kernel that meets both conditions is

$$
D(i\to j) = \frac{R_i\,R_j\,w_j}{\sum_k w_k R_k} . \tag{8}
$$

This kernel spreads the light in proportion to $wR$, and the mixed light escapes at the next encounter with a probability of

$$
p_D = \frac{\sum_k w_k R_k\,p_k}{\sum_k w_k R_k} = p + \frac{\mathrm{Cov}_w(R,p)}{\langle R\rangle_w}, \tag{9}
$$

where the covariance and the mean are étendue weighted. No variance term appears, and $p_D = p$ if $R$ does not depend on angle. However, if the device absorbs most strongly inside the escape cone, as strong microcavities do, the covariance is negative and mixing at the device is penalized as well (Note S4).

**Table 1.** Escape probability of completely mixed light for three placements of the mixing, and the resulting $\eta_{\mathrm{sta}}$ of a planar interface in the Al device at 550 nm

| Where the light is mixed | Light is spread in proportion to | Escape probability of the mixed light | $\eta_{\mathrm{sta}}$, planar interface |
|---|---|---|---|
| Escape interface, in reflection | $w(1-p)$ | $p - \sigma_p^2/(1-p)$ | 0.488 |
| Lossless volume, in transmission | $w$ | $p$ | 0.798 |
| Device, in reflection | $wR$ | $p + \mathrm{Cov}_w(R,p)/\langle R\rangle_w$ | 0.770 |

### 2.4 Optical simulation

The dipole emission and the stack reflectance were calculated with the Chance–Prock–Silbey model extended to birefringent layers and with the transfer-matrix method, using measured optical constants and an incoherent substrate [26–28]. The reference stack was Al (100 nm) / B3PyMPM (61.3 nm) / TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd (25 nm) / TCTA (10 nm) / TAPC (97.5 nm) / ITO (150 nm) / glass with a refractive index of $n$ = 1.51. A second stack replaced Al with Ag, and a low-loss stack followed Ref. [13]. The $A'$ values of the three stacks at 550 nm were 0.167, 0.044, and 0.026, respectively. The results are given at 550 nm or are spectrally weighted over the visible range with the emitter spectrum.

The library consisted of 38 structures that were index matched to the substrate, namely a planar interface, six non-absorbing Henyey–Greenstein (HG) scattering layers [29], nine hexagonal MLAs with hemispherical or freeform lenslets, 17 random MLAs with independent lenslet profiles, heights, or positions, and five Gaussian wavy surfaces (Note S2). The MLAs and textures were traced with a height-field Monte Carlo (MC) ray tracer, and the escape probability of the hemispherical MLA agreed with the LightTools result. Ray optics is adequate for lenslets with a radius of 10 µm [30]. The HG layers were traced by MC and combined with the planar exit face by the adding method [31]. The bin width, the number of rays, and the residual asymmetry of the traced matrices changed $\eta_{\mathrm{sta}}$ by at most 0.4 pp, and a separate treatment of the two polarizations changed the gain from complete mixing by at most 0.4 pp.

### 2.5 Device fabrication and characterization

Orange and green bottom-emitting OLEDs with a circular pixel of 1 mm radius were fabricated on glass substrates with a size of 25.4 mm and a thickness of 0.7 mm. The orange stack was ITO (150 nm) / TAPC (50 nm) / TCTA (10 nm) / TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd (25 nm) / B3PyMPM (45 nm) / LiF (1 nm) / Al (100 nm), and the green devices used Ir(ppy)$_2$acac in the same host. For the MLA devices, a second glass of the same thickness was attached with index-matching oil. This glass carried a hexagonal array of hemispherical or freeform lenslets on a 3 × 3 mm patch centered on the pixel, and the substrate edges were blackened.

The angular intensity $I(\theta)$ was measured with a photodiode goniometer from 0° to 80° in steps of 10°. The total EQE was obtained by multiplying the on-axis EQE of a Lambertian emitter by the angular factor $F = 2\int_0^{\pi/2}[I(\theta)/I(0)]\sin\theta\,d\theta$, integrated with a spline through the measured points.

The chain of Section 2.1 assumes a laterally infinite structure, whereas the MLA patch and the substrate of the fabricated devices are finite. Only for these devices, we therefore used Monte Carlo ray tracing over the actual device layout, in which each ray carries its lateral position and azimuth and each encounter with the MLA is sampled from the azimuth-resolved BSDF (Note S6). In this simulation, the light moves sideways by $2t\tan\theta$ between two encounters with the front face of a substrate of thickness $t$, the back reflectance follows the device layout, and the light that reaches the edges is lost. The cavity and one internal efficiency per emitter were calibrated on the bare devices. For the green devices, the thicknesses of the two transport layers were fitted to the bare angular profile, which gave 65 nm and 80 nm instead of the nominal 42 nm and 105 nm. Two devices and one scan were excluded according to the criteria given in Note S6. The MLA devices were then predicted without further parameters, and their angular factors were integrated in the same way as the measured ones. The model values are given as ranges over the orientation of the lens lattice and the goniometer geometry.

---

## 3. Results and discussion

### 3.1 Reflective and transmissive mixing

Figure 1(e) shows the angular distribution of the light that meets the hemispherical MLA at successive encounters in the Al device at 550 nm. While 28% of the light lies beyond 60° at the first encounter, this share increases to 83% after ten returns, and the escape probability per encounter falls to a third of $p$, as shown in Fig. 1(f). This value agrees with the late-pass escape ratio of this structure on the full angular range, $\xi$ = 0.31 (Note S1). Repeated passes thus concentrate the light where it cannot escape. Structures that mix within one or two encounters do not return to $p$ either, and an HG layer and a steep wavy surface settled at their $p_{\mathrm{mix}}$, as predicted by Eq. (6).

Figure 2(a) compares $p_{\mathrm{mix}}$ with $p$ for all structures. The ratio $p_{\mathrm{mix}}/p$ ranges from 0.81 to 0.93 for the MLAs and falls to 0.14 for the planar interface, which indicates that the penalty is largest for a surface relying on TIR. Mixing at the device avoids this penalty in the three stacks studied, because their reflectance is nearly uncorrelated with $p(\theta)$. As shown in Fig. 2(b), the advantage of mixing at the device over mixing at the escape interface therefore increases with $p - p_{\mathrm{mix}}$. For the planar interface, complete mixing raised $\eta_{\mathrm{sta}}$ from 0.384 to only 0.488 at the escape interface, compared with 0.770 at the device and 0.798 in transmission, whereas the advantage amounts to a few pp for the MLAs.

Figure 2(e) shows the gain of each structure for complete mixing of the light with its own $p(\theta)$ unchanged. For the 37 non-planar structures, Eq. (7) changed $\eta_{\mathrm{sta}}$ by −0.4 to +1.8 pp in the Al device at 550 nm and by at most 2.2 pp with spectral weighting in any of the three devices. In contrast, the FR model predicts gains of up to 19 pp for the same structures. Table 2 separates these numbers by structure class. The FR model overestimates the gain from mixing by 31 pp for the planar interface and by 9 to 18 pp for shallow wavy surfaces, but only by 1 to 3 pp for MLAs, which is comparable to the numerical uncertainty of $\eta_{\mathrm{sta}}$. Reflective mixing is more helpful when the cavity emits mainly into angles with poor transmission through the structure. At 500 nm, where the first-pass escape probability of the hemispherical MLA is well below $p$, complete mixing would add 6 to 9 pp, and the random MLAs and wavy surfaces realize most of this gain (Table S5).

Figure 2(d) shows that transmissive mixing does not require an ideal randomizer. A forward-scattering HG volume with an asymmetry parameter of $g$ ≥ 0.8 and a reduced optical thickness of $\tau^*$ ≈ 0.5 under the planar exit face reached $\eta_{\mathrm{sta}}$ = 0.764 in the Al device. This value is 92% of the way from the planar interface to the ideal transmissive value, and the same volume recovered 97% and 99% in the Ag and low-loss devices, respectively. However, thicker HG volumes lose this advantage because they reflect more light back to the OLED. A scattering volume under a planar face belongs to the transmissive case, because the light is redistributed while it crosses the volume and before it meets the escape face, and the six HG layers of the library are structures of this kind. Under the hemispherical MLA, in contrast, a thin forward-scattering volume gave no gain ($\eta_{\mathrm{sta}}$ = 0.792 with and without the volume), and a thicker volume lowered $\eta_{\mathrm{sta}}$ to 0.73.

This distinction is not specific to OLEDs. Figure 2(c) shows the LEE of a slab with an internal isotropic source and a back reflectance of 0.90. At $n$ = 1.5, complete mixing at a planar exit face raised the LEE from 0.44 to 0.60, whereas mixing at the back reflector, equivalent to transmissive mixing in this case, gave 0.87. This ordering persists up to $n$ = 3.5. Textured exit faces have a small $\sigma_p^2$ and therefore come close to the FR result without any mixing. The same ordering also appears in light trapping, the reciprocal problem. In a weakly absorbing slab, mixing only the light that the front face reflects never gave a longer path than a Lambertian back reflector (Tables S6 and S7).

**Table 2.** Gain from complete reflective mixing by the structure and excess of the FR model over the actual $\eta_{\mathrm{sta}}$ for each structure class (Al device, 550 nm)

| Structure class (number) | $\eta_{\mathrm{sta}}$ | Complete reflective mixing (pp) | FR model (pp) |
|---|---|---|---|
| Planar interface (1) | 0.384 | +10.4 | +41.4 |
| Wavy surfaces, rms slope ≤ 0.4 (2) | 0.608–0.719 | −0.4 to +1.8 | +8.8 to +19.3 |
| Wavy surfaces, rms slope ≥ 0.7 (3) | 0.773–0.801 | 0.0 to +0.1 | +1.6 to +3.8 |
| HG scattering layers (6) | 0.579–0.749 | 0.0 to +1.2 | +0.3 to +11.1 |
| Hemispherical MLAs (5) | 0.783–0.793 | +1.3 to +1.7 | +2.1 to +3.2 |
| Freeform MLAs (4) | 0.771–0.789 | +0.1 to +1.5 | +2.5 to +4.4 |
| Random MLAs (17) | 0.785–0.799 | +0.4 to +1.3 | +1.4 to +3.2 |

**Fig. 2.** Dependence of the LEE on where the light is mixed. (a) $p_{\mathrm{mix}}$ against $p$ for all structures. (b) Difference in $\eta_{\mathrm{sta}}$ between complete mixing at the device and at the escape interface. (c) LEE of a slab with a back reflector against its refractive index. (d) $\eta_{\mathrm{sta}}$ of HG volumes under a planar exit face. (e) Gain in $\eta_{\mathrm{sta}}$ for complete mixing by the structure (filled symbols) and in the FR model (open symbols). Panels (a), (b), (d), and (e) are for the Al device at 550 nm. *(`fig2_complete_mixing.png`)*

### 3.2 Reduced model and structure map

Figure 3(a) compares the reduced model with the full series of Eq. (2) for 342 cases, comprising 38 structures, three devices, and three wavelengths. With $m = 1-\lambda_2$ and reciprocal spreading, the mean absolute error was 0.30 pp and the largest error was 3.0 pp, without any concentration in a particular device or wavelength, as shown in Fig. 3(b). For comparison, the FR model erred by up to 60 pp for the planar interface, and a reduced model with isotropic spreading erred by up to 10.5 pp for shallow wavy surfaces. Because the full series uses the same matrix, the reduced model does not save computation; its purpose is to describe a structure by $p(\theta)$ and a single mixing number. In addition, multi-pass ray tracing without the azimuthal average of the BSDF agreed with the full series to within 0.6 pp (Note S3).

Figure 3(c) shows the limits of the reduced model, which we tested on 21 additional structures chosen after the model had been fixed. The model fails when the chain is reducible, i.e., when a set of angles is closed under reflection and $\lambda_2$ exceeds 0.999. This is the case for cones, pyramids, and prisms with a side angle of 45°, where near-normal light is retroreflected and the errors were about 20 pp. For the pyramids and prisms, this failure was predicted from $M$ before the series was evaluated. A second diagnostic, comparing $\lambda_2$ with the relaxation rate weighted by the first returned light, $\lambda_{\mathrm{eff}}$, identified the cones with a side angle of 60° but was not reliable in the prospective test. For the remaining faceted structures, the error reached 7.5 pp, whereas the full matrix has none of these restrictions.

Figure 4(a) shows the structures in the $(p, N_{\mathrm{mix}})$ plane, where the structure classes occupy separate regions. The MLAs have the highest escape probabilities of 0.42 to 0.43 with $N_{\mathrm{mix}}$ values of 3 to 8, whereas the HG layers relax within about two encounters but have lower escape probabilities. Randomizing the lenslet profiles of an MLA lowered $N_{\mathrm{mix}}$ from 7.0 to 1.9 without lowering $p$, as shown in Fig. 4(b), and $\xi$ accordingly increased from 0.50 to 0.79, as shown in Fig. 4(c). However, $\eta_{\mathrm{sta}}$ changed by less than 1 pp, because the gain from faster mixing was offset by the accompanying change of $p(\theta)$. The efficiency is therefore determined mainly by $p$, as indicated by the nearly vertical contours in Fig. 4(a).

Figure 4(a) also explains why optimizing the lens shape of an MLA gives only small gains. A hemispherical MLA already has an escape probability close to the étendue limit for uniform radiance, $1/n^2$ = 0.439. Although the non-uniform emission of the cavity would allow a first-pass value of up to 0.540 [32], refractive lenslets fill each outgoing direction from a wide range of internal angles and thus transmit about 0.43 in either case. Consistently, in a LightTools benchmark on the device platform of Ref. [8], optimized freeform lenslets exceeded the optimized hemisphere by only 1.3% in total EQE in the best of four searches (Note S5). Approaching the bound would require a surface with angle-selective transmission.

**Fig. 3.** Accuracy of the reciprocal reduced model. (a) $\eta_{\mathrm{sta}}$ from the reduced model against the full series for 342 cases. (b) Error in (a) for each device (LL, low loss) and wavelength, where the bars give the mean absolute error. (c) Largest error against $\lambda_2 - \lambda_{\mathrm{eff}}$ for the library structures and the additional structures, where the crosses mark reducible chains. *(`fig3_reduced_model.png`)*

**Fig. 4.** Escape probability and mixing number of the structures. (a) $p$ and $N_{\mathrm{mix}}$ of all non-planar structures, with the contours of $\eta_{\mathrm{sta}}$ from the reduced model for the $p(\theta)$ shape of the hemispherical MLA (Al device, 550 nm). (b) $N_{\mathrm{mix}}$ against the normalized randomization parameters. (c) Late-pass escape ratio $\xi$ against $N_{\mathrm{mix}}$. *(`fig4_structure_map.png`)*

### 3.3 Fabricated devices

Figure 5(a) shows the layout of the fabricated devices. The MLA patch is only 3 mm wide, whereas the substrate with the attached lens glass is 1.4 mm thick. As a result, most of the light returned by the MLA lands outside the patch, and the MLA acts mainly on the first-pass light. The experiment therefore tests how the model redistributes this light in angle.

Figures 5(b)–5(d) and Table 3 compare the measured angular behavior with the model. After the calibration on the bare devices, the model predicted the normalized angular distributions of the hemispherical and freeform devices of both emitters without further adjustment. The hemispherical MLA concentrated the emission toward the normal and lowered the angular factor to about 0.7, whereas the freeform MLAs spread the first-pass light and kept the factor close to unity. All measured means lie inside the predicted ranges, except for the orange freeform devices, whose mean is 0.03 above the range. The mean angular profiles deviate from the centers of the predicted bands by at most 0.04 in rms, although the orange hemispherical devices lie above the model range beyond 60° (0.19 against 0.11 to 0.14 at 70°).

**Table 3.** Angular factors of the fabricated devices, where the model values are ranges over the measurement geometry, the measured values are means ± standard deviations, and the bare rows show the calibrated model

| Emitter | Device | Model | Measured | Sample |
|---|---|---|---|---|
| Orange | Bare (calibration) | 0.99–1.02 | 1.01 ± 0.05 | 5 devices |
| Orange | Hemispherical MLA | 0.62–0.68 | 0.66 ± 0.04 | 5 devices |
| Orange | Freeform MLA | 0.92–1.04 | 1.07 ± 0.07 | 4 devices |
| Green | Bare (calibration) | 1.00–1.02 | 1.02 | 2 devices |
| Green | Hemispherical MLA | 0.65–0.71 | 0.71 ± 0.02 | 1 device, 6 scans |
| Green | Freeform MLA | 0.83–0.91 | 0.87 ± 0.04 | 3 devices |

Because the total EQE is the on-axis EQE multiplied by the angular factor, an angular factor of about 0.7 means that the on-axis EQE overstates the effect of the hemispherical MLA on the total EQE by a factor of about 1.5. The angle-integrated EQE should therefore be reported together with the on-axis value.

These comparisons support the analysis in two ways. First, they validate the inputs of the chain, namely the angular distribution launched by the cavity and the angular kernels of the MLAs obtained by ray tracing, for two cavities and two lens shapes without adjustable parameters. Second, they show that the light returned by the MLA is not recovered when the patch is small compared with the substrate thickness, since the hemispherical MLA raised the on-axis EQE by a factor of 1.2, whereas the total EQE was 15% to 19% lower than that of the bare devices (Note S6), in agreement with earlier observations on laboratory samples and pixelated displays [8,17]. The absolute EQEs of the MLA devices were 84% to 91% of the model values, and the origin of this offset was not identified, so the validation is limited to the normalized angular distributions. The multi-pass results of Section 3.1 apply to laterally extended structures, in which this returned light meets the structure again.

**Fig. 5.** Fabricated devices and finite-geometry model. (a) Substrate layout with the pixel and the MLA patch. (b), (c) Normalized angular intensity of the (b) orange and (c) green devices, where the bands show the model and the symbols show the measurements; angles outside the measured range after the tilt correction are omitted. (d) Angular factor, where the boxes show the model range. *(`fig5_experiment.png`)*

### 3.4 Design implications

These results suggest the following guidelines for the design of outcoupling structures. Before a structure is optimized for mixing, Eq. (6) can be used to estimate the possible gain from mixing, about 2 pp at most for the MLAs studied here. Larger gains require mixing at a position without the reciprocity penalty, i.e., in a forward-scattering volume or at a device whose reflectance is uncorrelated with $p(\theta)$. The latter adds 1.5 to 4.1 pp for the MLAs in the Al device. Furthermore, structures should be ranked by $p$ first, because $N_{\mathrm{mix}}$ and $\xi$ matter mainly when the first-pass distribution does not match $p(\theta)$. Although random MLAs and steep wavy surfaces combine a high $p$ with fast mixing, their spectrally weighted advantage over periodic MLAs is at most 2 pp. They remain attractive mainly because they reduce the angular color shift [33]. These conclusions also hold with spectral weighting, and for exit media with refractive indices of up to 3.5 (Table S8).

---

## 4. Conclusion

In this work, we showed that outcoupling structures on the OLED substrate release the multi-pass light in different ways and that optical reciprocity explains the difference. MLAs and shallow textured surfaces transmit well only within a limited range of angles, so that the escape probability decreases from pass to pass, whereas scattering layers mix the light in their volume at the cost of a lower escape probability. The light mixed in reflection by the escape interface escapes with a probability of $p - \sigma_p^2/(1-p)$, whereas the light mixed in transmission through a lossless volume escapes with $p$, as assumed in the FR model of statistical ray optics. For a planar interface, complete mixing at the interface raised $\eta_{\mathrm{sta}}$ from 0.38 to 0.49, whereas a forward-scattering volume reached 0.76 and the FR value is 0.80. For MLAs, complete reflective mixing added less than 2 pp, and the FR value lies 1 to 4 pp above the actual $\eta_{\mathrm{sta}}$. The benefit of mixing can thus be judged in advance from $p(\theta)$ of a structure. A one-parameter reciprocal model reproduced the full calculation with a mean absolute error of 0.30 pp for curved and random structures, and angle-resolved measurements on fabricated devices with two emitters supported the inputs of the model. It should be noted that the analysis applies to passive external structures index matched to the substrate and large enough for ray optics. For faces that rely on TIR, a substantially higher LEE requires mixing in transmission or at the device, whereas for MLAs the gain available from any kind of mixing is a few pp, and further improvement requires a lower device loss or angle-selective structures.

---

## Funding

[TBD]

## Acknowledgment

[TBD]

## Disclosures

The authors declare no conflicts of interest.

## Data availability

Data underlying the results presented in this paper are not publicly available at this time but may be obtained from the authors upon reasonable request.

## Supplemental document

See Supplement 1 for supporting content.

---

## References

1. W. Brütting, J. Frischeisen, T. D. Schmidt, et al., "Device efficiency of organic light-emitting diodes: progress by improved light outcoupling," Phys. Status Solidi A **210**, 44–65 (2013).

2. H. Greiner, "Light extraction from organic light emitting diode substrates: simulation and experiment," Jpn. J. Appl. Phys. **46**, 4125–4137 (2007).

3. S. Möller and S. R. Forrest, "Improved light out-coupling in organic light emitting diodes employing ordered microlens arrays," J. Appl. Phys. **91**, 3324–3327 (2002).

4. Y. Qu, J. Kim, C. Coburn, et al., "Efficient, nonintrusive outcoupling in organic light emitting devices using embedded microlens arrays," ACS Photonics **5**, 2453–2458 (2018).

5. J. Song, K.-H. Kim, E. Kim, et al., "Lensfree OLEDs with over 50% external quantum efficiency via external scattering and horizontally oriented emitters," Nat. Commun. **9**, 3207 (2018).

6. W. H. Koo, S. M. Jeong, F. Araoka, et al., "Light extraction from organic light-emitting diodes enhanced by spontaneously formed buckles," Nat. Photonics **4**, 222–226 (2010).

7. M. Kovačič, "Design of external microtextures for efficient light outcoupling in OLEDs with different preferential orientation of emission dipoles," Opto-Electron. Rev. **30**, e141542 (2022).

8. M. Kim, J. Kim, and S. Yoo, "Near-planar light outcoupling structures with finite lateral dimensions for ultra-efficient and optical crosstalk-free OLED displays," Nat. Commun. **16**, 11606 (2025).

9. J. Kim, E. Kim, J. Park, et al., "Toward near-foldable surface light sources with ultimate efficiency: ultrathin substrates embedded with micron-scale inverted lens arrays," ACS Photonics **10**, 1775–1782 (2023).

10. E. Yablonovitch, "Statistical ray optics," J. Opt. Soc. Am. **72**, 899–907 (1982).

11. I. Schnitzer, E. Yablonovitch, C. Caneau, et al., "30% external quantum efficiency from surface textured, thin-film light-emitting diodes," Appl. Phys. Lett. **63**, 2174–2176 (1993).

12. M. A. Green, "Lambertian light trapping in textured solar cells and light-emitting diodes: analytical solutions," Prog. Photovoltaics **10**, 235–241 (2002).

13. J. Kim, S. Lee, S. Yoo, et al., "Minimizing round-trip loss for near-unity quantum efficiency in organic light-emitting diodes," arXiv, arXiv:2610.12065 (2026).

14. J. J. Shiang and A. R. Duggal, "Application of radiative transport theory to light extraction from organic light emitting diodes," J. Appl. Phys. **95**, 2880–2888 (2004).

15. K. Neyts and A. Ullan Nieto, "Importance of scattering and absorption for the outcoupling efficiency in organic light-emitting devices," J. Opt. Soc. Am. A **23**, 1201 (2006).

16. J. Eisenlohr, N. Tucher, O. Höhn, et al., "Matrix formalism for light propagation and absorption in thick textured optical sheets," Opt. Express **23**, A502–A518 (2015).

17. M. Kovačič, D. Samigullina, F. Bouchard, et al., "Analysis and optimization of light outcoupling in OLEDs with external hierarchical textures," Opt. Express **29**, 23701 (2021).

18. H. W. Deckman, C. B. Roxlo, and E. Yablonovitch, "Maximum statistical increase of optical absorption in textured semiconductor films," Opt. Lett. **8**, 491–493 (1983).

19. F. J. J. Clarke and D. J. Parry, "Helmholtz reciprocity: its validity and application to reflectometry," Light. Res. Technol. **17**, 1–11 (1985).

20. E. Veach, "Robust Monte Carlo methods for light transport simulation," Ph.D. thesis, Stanford University (1997).

21. M. C. W. van Rossum and T. M. Nieuwenhuizen, "Multiple scattering of classical waves: microscopy, mesoscopy, and diffusion," Rev. Mod. Phys. **71**, 313–371 (1999).

22. D. A. Levin and Y. Peres, *Markov Chains and Mixing Times*, 2nd ed. (American Mathematical Society, 2017).

23. J. N. Darroch and E. Seneta, "On quasi-stationary distributions in absorbing discrete-time finite Markov chains," J. Appl. Probab. **2**, 88–100 (1965).

24. E. G. Altmann, J. S. E. Portela, and T. Tél, "Leaking chaotic systems," Rev. Mod. Phys. **85**, 869–918 (2013).

25. M. Ashikhmin and P. Shirley, "An anisotropic Phong BRDF model," J. Graph. Tools **5**, 25–32 (2000).

26. R. R. Chance, A. Prock, and R. Silbey, "Molecular fluorescence and energy transfer near interfaces," Adv. Chem. Phys. **37**, 1–65 (1978).

27. C.-K. Moon, S.-Y. Kim, J.-H. Lee, et al., "Luminescence from oriented emitting dipoles in a birefringent medium," Opt. Express **23**, A279 (2015).

28. S. Mladenovski, S. Hofmann, S. Reineke, et al., "Integrated optical model for organic light-emitting devices," J. Appl. Phys. **109**, 083114 (2011).

29. L. G. Henyey and J. L. Greenstein, "Diffuse radiation in the galaxy," Astrophys. J. **93**, 70–83 (1941).

30. K. Tang, R. A. Dimenna, and R. O. Buckius, "Regions of validity of the geometric optics approximation for angular scattering from very rough surfaces," Int. J. Heat Mass Transfer **40**, 49–59 (1997).

31. H. C. van de Hulst, *Multiple Light Scattering: Tables, Formulas, and Applications* (Academic Press, 1980).

32. J. Muschaweck and C. Wiesmann, "Extracting light out of LEDs," Adv. Opt. Technol. **2**, 291–300 (2013).

33. J. Lim, S. S. Oh, D. Y. Kim, et al., "Enhanced out-coupling factor of microcavity organic light-emitting devices with irregular microlens array," Opt. Express **14**, 6564 (2006).
