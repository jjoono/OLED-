# Reciprocity-based analysis of reflective and transmissive angular mixing for substrate light extraction in organic light-emitting diodes

**Authors** — [TBD]

---

## Abstract

Light-extraction structures attached to the substrate of organic light-emitting diodes (OLEDs) release the light that travels back and forth between the structure and the device step by step, and the fully randomized model of statistical ray optics assumes that this light escapes with the same probability $p$ at every pass. In this work, we describe the escape and return characteristics of a structure with its bidirectional scattering distribution function and use optical reciprocity to show that this assumption does not hold for light that the escape interface redistributes in reflection. For light with uniform radiance, the escape probability at the second pass is $p - \sigma_p^2/(1-p)$ for any reciprocal structure, where $\sigma_p^2$ is the angular variance of the single-pass escape probability, and structures that mix the light remain at this value. In contrast, light mixed in transmission through a scattering volume escapes with $p$. As a result, the efficiency of faces that rely on total internal reflection is limited by where the light is mixed, that of scattering layers by their low escape probability, and that of microlens arrays by the round-trip loss of the device, with only a few percentage points left for the structure. Under the étendue limit, an angle-selective face raises the first-pass extraction but cannot release the light that it returns, so that extraction and mixing must be assigned to separate elements; the resulting upper bound lies 6 percentage points above a hemispherical microlens array for an Al cathode. In devices with hemispherical and freeform microlens arrays, the measured total efficiency was nearly the same and only the angular distribution of the emission differed.

---

## 1. Introduction

Organic light-emitting diodes (OLEDs) offer area emission, high color purity, and compatibility with a wide range of processes, and they are now established in displays and are extending to lighting [REF]. This success owes much to the development of materials such as efficient emitters with high color purity. Internal quantum efficiencies close to 100% have been reported, and emission layers with a horizontal dipole ratio close to 100% have recently been realized [REF]. Together with careful optical design based on the microcavity, these advances have led to planar OLEDs with an external quantum efficiency (EQE) above 40% [REF]. However, although the internal quantum efficiency and the horizontal dipole ratio are both close to 100%, the light extraction efficiency (LEE) remains far below this level, because much of the generated light is lost to waveguided and surface-plasmon modes, to electrode absorption, and to total internal reflection (TIR) at the interface between the substrate and air [1,2].

Various light-extraction techniques have been proposed to solve this problem. Microlens arrays (MLAs), scattering layers, corrugated structures, and textured films are representative examples [3–7], and they have raised the efficiency above that of planar devices. A macroscopic half-ball lens removes most of the substrate loss and gives an even higher efficiency [REF], but it conflicts with the area emission of OLEDs, and its size makes it difficult to use in displays and lighting. With planar structures attached to the substrate, the reported EQEs mostly remain between 50% and 60% [8,9]. According to statistical ray optics, the efficiency with which the light in the substrate is extracted into air is determined by the escape probability and the round-trip loss of the device [10–12]. For fully randomized (FR) light, the substrate-to-air extraction efficiency is $\eta_{\mathrm{sta}} = p/[p+(1-p)A']$, where $p$ is the escape probability of light with uniform radiance and $A'$ is the round-trip loss, and a recent study also pointed out that the round-trip loss sets the upper limit of the efficiency [13]. However, this expression assumes that the light is completely mixed at every pass. Real structures behave differently. Some return most of the unextracted light close to its angle of arrival, and even a structure that mixes the light does not spread it evenly over all angles. The round-trip loss of the device can be predicted with the transfer-matrix method or obtained from transmittance and reflectance measurements. For the structure, in contrast, the redistribution of the light has been calculated by ray tracing for individual structures [14–17], but it has remained unclear how angular mixing changes the escape probability and how the escape probability and the mixing are tied together within one structure. For example, a scattering layer mixes the light well but has a low escape probability because of backscattering, whereas an MLA has a high escape probability but hardly mixes the light. It has therefore been difficult to tell whether the efficiency of a given structure is limited by its escape probability, by insufficient mixing, or by the device loss, and whether a design that mixes the light faster [18] actually pays off.

In this work, we describe the escape characteristics of OLED light-extraction structures with a single matrix representation and a small number of parameters. All structures, including planar interfaces, MLAs, scattering layers, and wavy surfaces, are described within the same representation by the escape probability $p$, its angular variance $\sigma_p^2$, and a mixing number, and these values differ markedly between the structure classes. Optical reciprocity shows that the escape probability of the light mixed in reflection by the escape interface is reduced to $p - \sigma_p^2/(1-p)$, whereas the light mixed in a volume has no such penalty, and the light mixed at the device is penalized only if the device reflectance is correlated with the escape probability. As a result, no kind of mixing changes the efficiency of MLAs by more than a few percentage points (pp), whereas the position of the mixing is decisive for faces that rely on TIR. These relations make it possible to identify the factor that limits the efficiency of a given structure, to judge the benefit of a design with faster mixing in advance from the angular distribution of its escape probability, and to give upper bounds for passive structures as a function of the round-trip loss. We evaluate 38 structures in three device stacks, and measurements on devices with hemispherical and freeform MLAs of two emitters confirm that the lens shape changes the angular distribution of the emission rather than the total efficiency.

---

## 2. Theory and methods

### 2.1 Angle-resolved model and reciprocity

Figure 1(a) illustrates the model, for which we adopt the notation of Ref. [13]; the symbols are listed in Table 1. The light in the substrate is described by the row vector $P_{\mathrm{sub}}(\theta)$, which contains the power that the emitter couples into each 1° interval of the polar angle $\theta$, summed over azimuth and polarization and normalized to unity. The structure is described by its bidirectional scattering distribution function (BSDF), which is obtained by ray tracing and averaged over azimuth. The transmission part, $B_T(\theta_i)$, is the probability that light incident at $\theta_i$ escapes into air in a single pass, and the reflection part, $B_R(\theta_i,\theta_r)$, is the probability that this light returns at $\theta_r$. Because the structures do not absorb, $B_T(\theta_i) + \sum_{\theta_r} B_R(\theta_i,\theta_r) = 1$. The device reflects the returned light with its angle-resolved reflectance $R_{\mathrm{LED}}(\theta)$ and, unless stated otherwise, keeps its angle. If $P_{\mathrm{sub}}^{(k)}$ denotes the light incident on the structure at the $k$th pass, with $k = 0$ for the first pass, then

$$
P_{\mathrm{sub}}^{(k+1)}(\theta_r) = R_{\mathrm{LED}}(\theta_r)\sum_{\theta_i} P_{\mathrm{sub}}^{(k)}(\theta_i)\,B_R(\theta_i,\theta_r), \qquad \eta_{\mathrm{sta}} = \sum_{k\ge 0} P_{\mathrm{sub}}^{(k)} B_T^{\mathsf T} = P_{\mathrm{sub}}\left(I - B_R R\right)^{-1} B_T^{\mathsf T} , \tag{1}
$$

where $\eta_{\mathrm{sta}}$ is the substrate-to-air extraction efficiency and $R = \mathrm{diag}[R_{\mathrm{LED}}(\theta)]$. The escape probability at the $k$th pass is $p_k = P_{\mathrm{sub}}^{(k)} B_T^{\mathsf T}/\sum_\theta P_{\mathrm{sub}}^{(k)}(\theta)$.

Light with uniform radiance in the substrate has the angular distribution $g(\theta) \propto \cos\theta\sin\theta$, normalized to unity, which is also the étendue of each angular interval. The escape probability and the round-trip loss of the FR model are the averages $p = \sum_\theta g\,B_T$ and $A' = 1-\sum_\theta g\,R_{\mathrm{LED}}$ over this distribution.

To separate the angular redistribution from the escape, we normalize the reflection part as

$$
M(\theta_i,\theta_r) = \frac{B_R(\theta_i,\theta_r)}{1-B_T(\theta_i)} , \tag{2}
$$

which is the angular distribution of the reflected light for each incident angle. A passive, reciprocal structure obeys detailed balance in étendue [19,20],

$$
g(\theta_i)\,B_R(\theta_i,\theta_r) = g(\theta_r)\,B_R(\theta_r,\theta_i). \tag{3}
$$

Because each row of $M$ sums to one, $M$ has the form of the transition matrix of a Markov chain [21], and Eq. (3) ensures that its eigenvalues are real. The eigenvalue with the second-largest magnitude, $\lambda_2$, determines how fast an angular distribution relaxes to the stationary one, and we express this rate as a number of passes,

$$
N_{\mathrm{mix}} = \frac{1}{1-|\lambda_2|} , \tag{4}
$$

which we call the angular mixing number. It is the per-pass analog of the transport factor in radiative transfer [22]. Unlike the asymmetry parameter of a scattering medium, which describes a single scattering event inside the volume, $N_{\mathrm{mix}}$ describes one pass at the complete structure including its escape face. Figures 1(b)–1(d) show $M$ for three structures, where a planar interface keeps every angle and has $N_{\mathrm{mix}} = \infty$, whereas a Lambertian scatterer has $N_{\mathrm{mix}} = 1$. The largest eigenvalue of $B_R$ describes the light after many passes. This light escapes with a probability of $p_\infty = 1-\rho(B_R)$ per pass, where $\rho$ is the spectral radius [23,24]. We define the late-pass escape ratio as $\xi = p_\infty/\tilde p$, where $\tilde p$ is the corresponding probability for light with uniform radiance. This ratio equals unity when long-lived light escapes as easily as Lambertian light and tends to zero when some angles neither escape nor mix. The spectral quantities are computed on the angles below 85°, as described in Note S1 of Supplement 1.

**Table 1.** Symbols used in the model

| Symbol | Definition |
|---|---|
| $P_{\mathrm{sub}}(\theta)$, $P_{\mathrm{sub}}^{(k)}(\theta)$ | Angular power distribution in the substrate at the first pass and at the $k$th pass |
| $B_T(\theta_i)$ | Transmission part of the BSDF, i.e., the single-pass escape probability at $\theta_i$ |
| $B_R(\theta_i,\theta_r)$ | Reflection part of the BSDF |
| $M(\theta_i,\theta_r)$ | Reflection part normalized for each incident angle, Eq. (2) |
| $R_{\mathrm{LED}}(\theta)$, $A'$ | Device reflectance for light incident from the substrate, and round-trip loss |
| $g(\theta)$ | Angular distribution of light with uniform radiance, $\propto\cos\theta\sin\theta$ |
| $p$, $\sigma_p^2$ | Mean and variance of $B_T(\theta)$ over $g(\theta)$ |
| $p_k$ | Escape probability at the $k$th pass ($p_0$, first pass) |
| $p_{\mathrm{mix}}$, $p_D$ | Escape probability of light mixed completely at the escape interface and at the device |
| $\lambda_2$, $N_{\mathrm{mix}}$ | Second eigenvalue of $M$, and angular mixing number |
| $\xi$ | Late-pass escape ratio |
| $\eta_{\mathrm{sta}}$, $\eta_{\mathrm{mix}}$ | Substrate-to-air extraction efficiency, and its value for complete mixing at the escape interface |

**Fig. 1.** Multi-pass extraction described by the BSDF of the structure. (a) Schematic of the model. (b)–(d) Normalized reflection part $M$ of (b) a planar interface, (c) the hemispherical MLA, and (d) a scattering layer. (e) Angular distribution of the light incident on the hemispherical MLA at the $k$th pass. (f) Escape probability at the $k$th pass relative to $p$, where the open symbols show $p_{\mathrm{mix}}/p$ and the dotted line shows the FR model. *(`fig1_mixing_concept.png`)*

### 2.2 Reduced model and complete mixing at the escape interface

The reduced model keeps the $B_T(\theta)$ of a structure and replaces $M$ with a one-parameter family. A fraction $1-m$ of the returned light keeps its angle, and a fraction $m$ is spread over a fixed distribution $q$ as

$$
M(\theta_i,\theta_r) = (1-m)\,\delta_{ir} + m\,q(\theta_r). \tag{5}
$$

Equation (3) holds only for $q \propto g\,(1-B_T)$; the light spread into an angle is then proportional to the light returned by this angle. The same form appears in reciprocal reflectance models [25], whereas earlier multi-pass extraction models spread the returned light isotropically [11,15], which violates Eq. (3) whenever $B_T$ depends on angle. Because the matrix of Eq. (5) has the eigenvalues 1 and $1-m$, we set $m = 1-\lambda_2$.

For $m = 1$, the structure mixes the returned light completely, and this light escapes at the next pass with a probability of

$$
p_{\mathrm{mix}} = \sum_\theta q\,B_T = p - \frac{\sigma_p^2}{1-p}, \qquad \sigma_p^2 = \sum_\theta g\,(B_T - p)^2, \tag{6}
$$

while the multi-pass series takes the closed form

$$
\eta_{\mathrm{mix}} = P_{\mathrm{sub}} B_T^{\mathsf T} + \frac{\left(u\,B_T^{\mathsf T}\right)\left[P_{\mathrm{sub}}\,(1-B_T)^{\mathsf T}\right]}{1-u\,(1-B_T)^{\mathsf T}}, \qquad u(\theta) = q(\theta)\,R_{\mathrm{LED}}(\theta) . \tag{7}
$$

Equation (7) equals the FR model only if $B_T(\theta)$ is constant. Since the FR model assigns the probability $p$ to the mixed light, it overestimates the gain from mixing. Note that Eq. (7) is a reference value for rank-one reciprocal mixing rather than an upper bound.

The quantities $p$ and $\sigma_p^2$ are properties of the structure alone. They are defined for light with uniform radiance, whereas the first-pass escape probability in a device, $p_0$, also depends on the angular distribution launched by the cavity and can be larger or smaller than $p$. Moreover, Eq. (6) is not restricted to structures that mix the light. If the incident light has uniform radiance and the device reflectance does not depend on angle, Eq. (3) gives $\sum_{\theta_i} g(\theta_i)\,B_R(\theta_i,\theta_r) = g(\theta_r)\,[1-B_T(\theta_r)]$, so that the light returned at the first pass is distributed in proportion to $g\,(1-B_T)$ for any reciprocal, non-absorbing structure. The escape probability at the second pass is therefore exactly $p_{\mathrm{mix}}$, regardless of whether the structure mixes the light or keeps its angle. Structures that mix remain at this value, whereas structures that do not mix fall below it at later passes. The variance term has a simple meaning. By reciprocity, $B_T(\theta)$ is also the degree to which diffuse light incident from air fills the internal angle $\theta$, so that $\sigma_p^2$ measures how unevenly a structure fills the étendue of the substrate. It is large for refractive surfaces, which transmit inside the critical cone and reflect everything outside it; a planar interface has $p$ = 0.40 but $p_{\mathrm{mix}}$ = 0.06.

### 2.3 Mixing in transmission and at the device

The penalty in Eq. (6) arises because the escape interface itself does the mixing. Reciprocity weights the redistribution in reflection by the return probability of the reflecting element, which is $1-B_T$ in this case. Mixing elsewhere is weighted differently, as summarized in Table 2. A lossless, non-reflecting layer that mixes the light in transmission spreads it in proportion to $g$ at every pass. The mixed light then escapes with the probability $p$, and the FR model is recovered exactly, regardless of the position of the layer in an index-matched substrate.

The device can also mix the light in reflection, for example at a diffusely reflecting electrode. In this case, the device reflection becomes a matrix $D(\theta_i,\theta_r)$ with row sums of $R_{\mathrm{LED}}(\theta_i)$ that obeys Eq. (3). The rank-one matrix that meets both conditions is

$$
D(\theta_i,\theta_r) = \frac{R_{\mathrm{LED}}(\theta_i)\,R_{\mathrm{LED}}(\theta_r)\,g(\theta_r)}{1-A'} . \tag{8}
$$

This matrix spreads the light in proportion to $g\,R_{\mathrm{LED}}$, and the mixed light escapes at the next pass with a probability of

$$
p_D = \frac{\sum_\theta g\,R_{\mathrm{LED}}\,B_T}{1-A'} = p + \frac{\mathrm{Cov}_g(R_{\mathrm{LED}},B_T)}{1-A'}, \tag{9}
$$

where the covariance is taken over $g(\theta)$. No variance term appears, and $p_D = p$ if $R_{\mathrm{LED}}$ does not depend on angle. However, if the device absorbs most strongly inside the escape cone, as strong microcavities do, the covariance is negative and mixing at the device is penalized as well (Note S4).

**Table 2.** Escape probability of completely mixed light for three placements of the mixing, and the resulting $\eta_{\mathrm{sta}}$ of a planar interface in the Al device at 550 nm

| Where the light is mixed | Light is spread in proportion to | Escape probability of the mixed light | $\eta_{\mathrm{sta}}$, planar interface |
|---|---|---|---|
| Escape interface, in reflection | $g\,(1-B_T)$ | $p - \sigma_p^2/(1-p)$ | 0.488 |
| Lossless volume, in transmission | $g$ | $p$ | 0.798 |
| Device, in reflection | $g\,R_{\mathrm{LED}}$ | $p + \mathrm{Cov}_g(R_{\mathrm{LED}},B_T)/(1-A')$ | 0.770 |

### 2.4 Optical simulation

The dipole emission and the stack reflectance were calculated with the Chance–Prock–Silbey model extended to birefringent layers and with the transfer-matrix method, using measured optical constants and an incoherent substrate [26–28]. The reference stack was a green phosphorescent bottom-emitting OLED with an Al cathode on glass. A second stack replaced Al with Ag, and a low-loss stack followed Ref. [13]; the three stacks and their round-trip losses are listed in Table S1. The results are given at 550 nm or are spectrally weighted over the visible range with the emitter spectrum.

The library consisted of 38 structures that were index matched to the substrate, namely a planar interface, six non-absorbing Henyey–Greenstein (HG) scattering layers [29], nine hexagonal MLAs with hemispherical or freeform lenslets, 17 random MLAs with independent lenslet profiles, heights, or positions, and five Gaussian wavy surfaces (Note S2). The BSDFs of the MLAs and textures were obtained with a height-field Monte Carlo (MC) ray tracer, and the escape probability of the hemispherical MLA agreed with the LightTools result. Ray optics is adequate for lenslets with a radius of 10 µm [30]. The HG layers were traced by MC and combined with the planar exit face by the adding method [31]. The angular resolution, the number of rays, the residual asymmetry of the traced matrices, and the treatment of polarization did not affect the conclusions (Note S1).

### 2.5 Device fabrication and characterization

Orange and green bottom-emitting OLEDs with a circular pixel of 1 mm radius were fabricated on glass substrates with a thickness of 0.7 mm. The orange stack was ITO (150 nm) / TAPC (50 nm) / TCTA (10 nm) / TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd (25 nm) / B3PyMPM (45 nm) / LiF (1 nm) / Al (100 nm), and the green devices used Ir(ppy)$_2$acac in the same host. For the MLA devices, a second glass of the same thickness was attached with index-matching oil. This glass carried a hexagonal array of hemispherical or freeform lenslets on a 3 × 3 mm patch centered on the pixel, and the substrate edges were blackened.

The angular intensity $I(\theta)$ and the EQE were measured as described in Ref. [8]. The total EQE is the on-axis EQE of a Lambertian emitter multiplied by the angular factor $F = 2\int_0^{\pi/2}[I(\theta)/I(0)]\sin\theta\,d\theta$.

The model of Section 2.1 assumes a laterally infinite structure, whereas the MLA patch and the substrate of the fabricated devices are finite. Only for these devices, we therefore used MC ray tracing over the actual device layout with the azimuth-resolved BSDF of the MLA (Note S6). The cavity was calibrated on the bare devices, and the angular distributions of the MLA devices were then calculated without further parameters.

---

## 3. Results and discussion

### 3.1 Reflective and transmissive mixing

Figure 1(e) shows the angular distribution of the light incident on the hemispherical MLA at successive passes in the Al device at 550 nm. While 28% of the light lies beyond 60° at the first pass, this share increases to 83% after ten returns, and the escape probability per pass falls to a third of $p$, as shown in Fig. 1(f). This value agrees with the late-pass escape ratio of this structure on the full angular range, $\xi$ = 0.31 (Note S1). With repeated round trips, the light thus accumulates where escape is unfavorable. Structures that mix within one or two passes do not return to $p$ either, and an HG layer and a steep wavy surface settled at their $p_{\mathrm{mix}}$, as predicted by Eq. (6). For the planar interface, the remaining escape at $k = 1$ stems only from the light that was Fresnel reflected inside the critical cone at the first pass, and the escape probability decays rapidly thereafter.

Figure 2(a) compares $p_{\mathrm{mix}}$ with $p$ for all structures. As the figure shows, $p_{\mathrm{mix}}$ never exceeds $p$. For uniform-radiance input, the second-pass escape probability of all 38 structures agreed with $p_{\mathrm{mix}}$ to within 0.001, as expected from Section 2.2. The MLAs have a high $p$ and a $p_{\mathrm{mix}}$ slightly below it, whereas the scattering layers have a lower $p$ as they become optically thicker but a $p_{\mathrm{mix}}$ that is almost equal to $p$. In contrast, shallow wavy surfaces and the planar interface have a low $p_{\mathrm{mix}}$, which corresponds to the case in which the escape condition depends strongly on the angle of incidence, as in TIR. In the three stacks studied, the device reflectance is nearly uncorrelated with $B_T(\theta)$, so that mixing at the device avoids this penalty, and the advantage of mixing at the device over mixing at the escape interface therefore increases with $p - p_{\mathrm{mix}}$, as shown in Fig. 2(b). The benefit of remixing the light at the device thus increases with $\sigma_p$, i.e., with the dependence of $B_T(\theta)$ on $\theta$.

Figure 2(c) shows the gain of each structure if it mixed the light completely in reflection with its own $B_T(\theta)$ unchanged. For the 37 non-planar structures, Eq. (7) changed $\eta_{\mathrm{sta}}$ by less than 2 pp in the Al device at 550 nm, and the spectrally weighted change remained at about 2 pp in all three devices. In contrast, the FR model predicts gains of up to 19 pp for the same structures (Table 3). As expected from Eq. (6), the FR model overestimates the gain from mixing most strongly for the planar interface and for shallow wavy surfaces, which have a large $\sigma_p$, whereas the overestimate is only 1 to 3 pp for structures with a small $\sigma_p$ such as MLAs. Reflective mixing can nevertheless raise the efficiency when the light first delivered to the substrate is concentrated at angles with poor transmission through the structure. At 500 nm, for example, the first-pass escape probability of the hemispherical MLA is well below $p$, and complete mixing would raise $\eta_{\mathrm{sta}}$ by more than 6 pp; the random MLAs and wavy surfaces realize most of this gain (Note S4).

Figure 2(d) shows $\eta_{\mathrm{sta}}$ of scattering layers under the planar exit face as a function of their asymmetry parameter $g_{\mathrm{HG}}$ and reduced optical thickness $\tau^*$. A forward-scattering layer with optimal parameters recovered more than 90% of the difference between the planar interface and the ideal transmissive value in the Al device, and likewise in the other two devices (Note S4). However, thicker layers lose this advantage because they reflect more light back to the OLED. A scattering layer under a planar interface thus raises the efficiency by transmissive mixing, whereas a thin forward-scattering layer under the hemispherical MLA gave no gain and a thicker layer even lowered $\eta_{\mathrm{sta}}$ (Note S4).

This distinction is not specific to OLEDs. Figure 2(e) shows the LEE of a slab with an internal isotropic source and an angle-independent back reflectance. At a refractive index of 1.5, the improvement obtained when the planar exit face mixes the light completely in reflection was less than half of that obtained by mixing at the back reflector. In this case, mixing at the back reflector is equivalent in principle to transmissive mixing, and this ordering persists up to an index of 3.5. In addition, exit faces such as the hemispherical MLA and steep wavy surfaces have a small $\sigma_p^2$ and therefore come close to the FR result without any mixing. The same trend appears in light trapping, as in solar cells, where mixing only the light that the front face reflects never gave a longer path than a Lambertian back reflector (Note S4).

**Table 3.** Gain from complete reflective mixing by the structure and excess of the FR model over the actual $\eta_{\mathrm{sta}}$ for each structure class (Al device, 550 nm)

| Structure class (number) | $\eta_{\mathrm{sta}}$ | Complete reflective mixing (pp) | FR model (pp) |
|---|---|---|---|
| Planar interface (1) | 0.384 | +10.4 | +41.4 |
| Wavy surfaces, rms slope ≤ 0.4 (2) | 0.608–0.719 | −0.4 to +1.8 | +8.8 to +19.3 |
| Wavy surfaces, rms slope ≥ 0.7 (3) | 0.773–0.801 | 0.0 to +0.1 | +1.6 to +3.8 |
| HG scattering layers (6) | 0.579–0.749 | 0.0 to +1.2 | +0.3 to +11.1 |
| Hemispherical MLAs (5) | 0.783–0.793 | +1.3 to +1.7 | +2.1 to +3.2 |
| Freeform MLAs (4) | 0.771–0.789 | +0.1 to +1.5 | +2.5 to +4.4 |
| Random MLAs (17) | 0.785–0.799 | +0.4 to +1.3 | +1.4 to +3.2 |

**Fig. 2.** Dependence of the LEE on where the light is mixed. (a) $p_{\mathrm{mix}}$ against $p$ for all structures. (b) Difference in $\eta_{\mathrm{sta}}$ between complete mixing at the device and at the escape interface. (c) Gain in $\eta_{\mathrm{sta}}$ for complete mixing by the structure (filled symbols) and in the FR model (open symbols). (d) $\eta_{\mathrm{sta}}$ of HG scattering layers under a planar exit face, where $g_{\mathrm{HG}}$ is the asymmetry parameter. (e) LEE of a slab with a back reflector against its refractive index. Panels (a)–(d) are for the Al device at 550 nm. *(`fig2_complete_mixing.png`)*

### 3.2 Reduced model and structure map

Figure 3(a) compares the reduced model with the full series of Eq. (1) for the 38 structures and three devices at 550 nm. With $m = 1-\lambda_2$ and reciprocal spreading, the mean absolute error was 0.29 pp and the largest error was 3.0 pp. Figure 3(b) separates these errors by structure class. The mean error was at most 0.3 pp for the random MLAs, the hemispherical MLAs, and the scattering layers, and it was about 0.6 pp even for the wavy surfaces and the freeform MLAs, which showed the largest errors. Including 500 nm and 600 nm gave the same result (Note S3). In contrast, isotropic spreading of the returned light increased the error to as much as about 10 pp, so that a spreading consistent with reciprocity is required. Because the full series uses the same matrix, the reduced model does not save computation; its purpose is to describe a structure by $B_T(\theta)$ and a single mixing number. In addition, multi-pass ray tracing without the azimuthal average of the BSDF agreed with the full series (Note S3).

Although the reduced model thus agreed with the full series for most structures, it does not describe the extraction of some structures. Figure 3(c) shows the errors for 21 additional structures, which were chosen after the model had been fixed, together with those of the library. First, the reduced model fails when $M$ is reducible, i.e., when the light at some angles remains within these angles after reflection. This is the case for cones, pyramids, and prisms with a side angle of 45°, where near-normal light is retroreflected and trapped, and the errors were about 20 pp. Because this failure can be recognized from $M$ alone, it was predicted for the pyramids and prisms before the series was evaluated. Second, the reduced model assumes that part of the returned light keeps its angle and that the rest is spread evenly over all angles. Structures made of flat facets redirect the light into only a few directions and therefore deviate from this assumption, so that the errors increased from a few pp to 14 pp for cones with a side angle of 60°, even though $M$ is not reducible (Note S3). Note that $M$ was reducible only for a side angle of exactly 45°, and not for 40° or 50°. The full series of Eq. (1) is exact for all of these structures.

Figure 4(a) shows the structures in the $(p, N_{\mathrm{mix}})$ plane, where the structure classes occupy separate regions. The MLAs have the highest escape probabilities but need several passes to mix, whereas the HG layers mix within about two passes but have lower escape probabilities. Randomizing the lenslet profiles of an MLA lowered $N_{\mathrm{mix}}$ from 7 to 2 without lowering $p$, as shown in Fig. 4(b), and $\xi$ increased accordingly, as shown in Fig. 4(c). However, $\eta_{\mathrm{sta}}$ changed by less than 1 pp at 550 nm. Separating the two effects with the reduced model shows that, in the Al device, the faster mixing alone would add about 1 pp, whereas the larger angular variation of $B_T(\theta)$ caused by the randomization costs about 2 pp (Note S4). At 500 nm, where the first-pass distribution does not match the structure, the gain from mixing dominates and $\eta_{\mathrm{sta}}$ increased by about 3 pp. The efficiency is therefore determined mainly by $p$ and its angular variation, as indicated by the nearly vertical contours in Fig. 4(a).

Figure 4(a) also explains why optimizing the lens shape of an MLA gives only small gains. A hemispherical MLA already has an escape probability close to the étendue limit for uniform radiance, $1/n^2$ = 0.439. Although the non-uniform emission of the cavity would allow a first-pass value of up to 0.540 [32], refractive lenslets fill each outgoing direction from a wide range of internal angles and thus transmit about 0.43 in either case. Consistently, in a separate ray-tracing optimization of the lens shape together with the cavity, freeform lenslets exceeded the hemisphere by only 1.3% in total EQE (Note S5). Approaching the bound would require a surface with angle-selective transmission, which is examined in Section 3.4.

**Fig. 3.** Accuracy of the reciprocal reduced model. (a) $\eta_{\mathrm{sta}}$ from the reduced model against the full series for the 38 structures and three devices at 550 nm. (b) Absolute error in (a) for each structure class, where the bars give the mean. (c) Largest error over three devices and three wavelengths for the library structures and for the additional structures (curved structures, faceted structures, and faceted structures with a reducible $M$). *(`fig3_reduced_model.png`)*

**Fig. 4.** Escape probability and mixing number of the structures. (a) $p$ and $N_{\mathrm{mix}}$ of all non-planar structures, with the contours of $\eta_{\mathrm{sta}}$ from the reduced model for the $B_T(\theta)$ shape of the hemispherical MLA (Al device, 550 nm). (b) $N_{\mathrm{mix}}$ against the normalized randomization parameters. (c) Late-pass escape ratio $\xi$ against $N_{\mathrm{mix}}$. *(`fig4_structure_map.png`)*

### 3.3 Fabricated devices

As shown in Section 3.2, changing the lens shape hardly changes the total extraction efficiency as long as the escape probability remains nearly the same. We compared devices carrying hemispherical and freeform MLAs, as shown in Fig. 5(a). Different freeform shapes were used for the orange and the green devices (Note S6), and the escape probabilities obtained by ray tracing are between 0.42 and 0.43 for all three lenses. The angular distribution of the light emitted into air, however, is not determined by $p$ or $N_{\mathrm{mix}}$, and it was therefore calculated by ray tracing over the device layout with the complete BSDF (Section 2.5).

The total EQE measured at a luminance of 1000 cd/m² was nearly the same for the hemispherical and the freeform MLAs, namely 23.6% and 23.3% in the orange devices and 18.0% and 17.8% in the green devices. In contrast, the angular distributions differed markedly, as shown in Figs. 5(b)–5(d). The hemispherical MLA concentrated the emission toward the normal, which gave an angular factor of about 0.7, whereas the angular factor of the freeform MLAs was between 0.9 and 1.1, depending on their shape, and the ray tracing reproduced these angular distributions. The lens shape thus changes the direction of the extracted light rather than its amount. Consequently, a comparison based on the on-axis EQE alone overstates the effect of the hemispherical MLA by a factor of about 1.5, and the angle-integrated EQE should be compared instead.

It should be noted that the MLA patch (3 mm) of these devices is small compared with the substrate thickness (1.4 mm), so that only part of the returned light meets the MLA again [8,17]. The experiment is therefore not a direct test of the multi-pass results of Section 3.1, which apply to laterally extended structures.

**Fig. 5.** Fabricated devices and ray tracing over the device layout. (a) Substrate layout with the pixel and the MLA patch. (b), (c) Normalized angular intensity of the (b) orange and (c) green devices, where the lines show the ray tracing and the symbols show the measurements; angles outside the measured range after the tilt correction are omitted. (d) Angular factor, where the horizontal lines show the ray tracing and the symbols show the measurements. *(`fig5_experiment.png`)*

### 3.4 Limiting factors and upper bounds

Figure 6(a) divides the part of the light in the substrate that is not extracted into three contributions, namely the share lost because the light is not mixed or is mixed in reflection, the share lost because the escape probability is below the étendue limit of $1/n^2$, and the share that remains for $p = 1/n^2$ and complete mixing because of the round-trip loss of the device. The limiting factor differs clearly between the structures. The first share is the largest for the planar interface and for shallow wavy surfaces, with 19 to 41 pp, and the second share amounts to 24 pp for the thick scattering layer. For the MLAs, in contrast, the two shares together are only about 3 pp, and the remaining 18 pp are caused by the device loss.

Which structure is suitable therefore depends on the round-trip loss of the device, as shown in Fig. 6(b). For a small $A'$, the light can return many times, so that the differences between the structures vanish as long as no light is trapped, and even a scattering layer with an escape probability of 0.19 comes close to the MLAs. As $A'$ increases, structures that release much light within the first few passes become more favorable, and the escape probability becomes decisive. The planar interface remains near 0.4 for any $A'$, which shows that a lower round-trip loss pays off only in combination with a structure that mixes the light.

Figure 6(c) shows the upper bounds that passive structures can reach under the condition that the escape probability cannot exceed $1/n^2$. An angle-selective face that transmits only the angles into which the cavity emits most brightly raises the first-pass extraction, but the variance of its $B_T(\theta)$ is large, so that it cannot release the light that it returns. If the face has to mix its returned light itself, even the optimal $B_T(\theta)$ is therefore only 1 pp above an angle-independent transmission in the Al device. In contrast, if the light is mixed separately in a volume, a completely selective face becomes optimal and reaches 0.85, which is 6 pp above the hemispherical MLA (Note S5). Angle selectivity and the recycling of light are thus incompatible at the same face, and extraction and mixing have to be assigned to separate elements.

These results also hold with spectral weighting, and the same ordering appears for exit media with refractive indices of up to 3.5 (Note S4). Although the efficiency advantage of random MLAs and steep wavy surfaces over periodic MLAs is at most 2 pp, they remain attractive because they reduce the angular color shift [33].

**Fig. 6.** Limiting factors and upper bounds. (a) Division of the light in the substrate into the extracted share and three loss contributions for nine structures (Al device, 550 nm). (b) $\eta_{\mathrm{sta}}$ against the round-trip loss, where the lines were calculated with the loss of the Al stack scaled by a common factor and the symbols show the three actual stacks. (c) Upper bounds of $\eta_{\mathrm{sta}}$ relative to the hemispherical MLA for an angle-independent $B_T = 1/n^2$, for the best face that mixes its returned light itself, and for an angle-selective face combined with separate transmissive mixing. *(`fig6_design_limits.png`)*

---

## 4. Conclusion

In this work, we described the escape and return characteristics of outcoupling structures on the OLED substrate with their BSDF and used optical reciprocity to show how the escape probability changes when the light is returned by the structure. For light with uniform radiance, the escape probability at the second pass is $p - \sigma_p^2/(1-p)$ for any reciprocal structure. Structures that mix the light in reflection remain at this value, structures that do not mix fall below it, and only light mixed in transmission through a lossless volume escapes with $p$, as assumed in the FR model of statistical ray optics. The factor that limits the efficiency therefore differs between the structures. It is the place of the mixing for faces that rely on TIR, the escape probability for scattering layers, and the round-trip loss of the device for MLAs, for which the structure accounts for only about 3 pp. The differences between the structures vanish as the round-trip loss decreases, whereas the escape probability becomes decisive as it increases. Under the étendue limit, an angle-selective face cannot release the light that it returns, so that extraction and mixing must be assigned to separate elements, and the corresponding upper bound lies 6 pp above the hemispherical MLA in the Al device. A one-parameter reciprocal model reproduced the full calculation with a mean absolute error of 0.30 pp for curved and random structures, and fabricated devices with different lens shapes showed nearly the same total EQE and differed only in their angular distributions, as expected for structures with nearly the same escape probability. It should be noted that the analysis applies to passive external structures index matched to the substrate and large enough for ray optics.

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

21. D. A. Levin and Y. Peres, *Markov Chains and Mixing Times*, 2nd ed. (American Mathematical Society, 2017).

22. M. C. W. van Rossum and T. M. Nieuwenhuizen, "Multiple scattering of classical waves: microscopy, mesoscopy, and diffusion," Rev. Mod. Phys. **71**, 313–371 (1999).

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
