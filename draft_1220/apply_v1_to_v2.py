"""Manuscript v1 (author's upload of 2026-12-20, figures redrawn) -> v2: text and captions brought into agreement with
the new figures. Usage: python3 apply.py in.docx out.docx"""
import sys
from edit_engine import Doc
d = Doc(sys.argv[1]); E = d.edit

# --- stray empty SEQ field inside "Multi-pass extraction" of the Fig. 1 caption (shows "1" when fields are updated)
from edit_engine import q
p = d.paras[110]; fld = [c for c in p if c.tag == q('r') and (c.find(q('fldChar')) is not None or c.find(q('instrText')) is not None)]
assert len(fld) == 4 and 'SEQ' in ''.join(c.findtext(q('instrText')) or '' for c in fld)
for c in fld: p.remove(c)
# --- Abstract
E(12, "for structures that mix the rays in their volume, such as a Henyey–Greenstein scattering layer,",
      "«when the rays are mixed in a scattering layer,» such as a Henyey–Greenstein scattering layer,")
E(12, "remains almost the same because of the étendue limit.",
      "remains almost the same«, because the escape probability of the microlens array is already close to the étendue limit».")
# --- 2.1, 2.2
E(30, "a hemispherical microlens array, and a scattering layer.", "«a wavy surface», and a scattering layer.")
E(60, "thermal radiometry [32,33].", "thermal radiometry [32,33]« and is compared with the ray-traced distributions in Fig. 1(e)».")
E(62, "{m7} [Fig. 1(e)].", "{m7} [Fig. 1«(f)»].")
# --- 3.1
E(102, "and Al or Ag as the cathode.",
       "and Al or Ag as the cathode. «A third, low-loss stack that follows Ref. [22] is also used (Table S1). The results are given at a wavelength of 550 nm unless stated otherwise.»")
# --- Fig. 1 caption
E(110, "(c) the wavy surface, and (d) the Henyey–Greenstein scattering layer ({m1} = 0.8, {m2} = 1) on a logarithmic scale. (e) Angular power distribution of the light incident on the hemispherical microlens array at {m3} = 0, 1, 2, 4, and 10. (f) Ratio of {m4} to {m5} against the pass number {m6} for five structures. The dashed lines show {m7} from Eq. (5), and the dotted lines show the ratio calculated with the fully randomized model. The data in (e) and (f) are calculated for the Al device at {m8} = 550 nm.",
       "(c) the wavy surface« (rms slope 1.0)», and (d) the Henyey–Greenstein scattering layer ({m1} = 0.8, {m2} = 1) on a «linear color scale, where values above 0.05 are saturated». (e) «Angular distribution of the light reflected by the structure on the first pass for uniform-radiance input {P73.m0} (dashed line). Solid lines show the ray-traced results and open symbols show {P60.m2} for the hemispherical microlens array, the random microlens array, and the wavy surface.» (f) Ratio of {m4} to {m5} against the pass number {m6} for five structures« (Al device, {m8} = 550 nm)». The «dotted lines and the numbers» show {m7} from Eq. (5).",
  allow_mixed=True)
# --- 4.1
E(111, "The angular distributions of the light incident on the hemispherical MLA are tracked over the passes as shown in Fig. 1(e). In the initial pass, only 28% of the light lies in the range {m0}, whereas this increases to 82% at {m1} = 10.",
       "«Figure 1(e) compares the light reflected on the first pass for uniform-radiance input with {P60.m2}. For the hemispherical MLA, the random MLA, and the wavy surface, the ray-traced distributions follow {P60.m2}, regardless of how each structure redistributes the light. Over the following passes, however, the angular distribution of the light incident on the hemispherical MLA shifts toward large angles, as also reported in Ref. [22].» In the initial pass« of the Al device at 550 nm», only 28% of the light lies in the range {m0}, whereas this increases to 82% at {m1} = 10« (Sec. S1)».")
# --- Fig. 2 caption
E(114, "(b) Difference in {m4} between complete mixing at the device and at the escape interface as a function of {m5}. (c) Gain in {m6} for complete mixing at the escape interface (filled symbols) and the gain expected from the fully randomized model (open symbols). Each structure is represented by a single row and is grouped by its type. (d) {m7} of HG scattering layers with various {m8} as a function of {m9}. The planar interface, mixing at the interface, and the ideal mixing layer are shown as gray solid, red solid, and blue dotted lines, respectively. (e) Extraction efficiency of a slab with refractive index {m10} and back reflectance {m11}, in which an isotropic light source is located. The efficiencies are calculated for each mixing position (gray: no mixing at the planar interface; red: mixing at the escape interface; blue: mixing at the back reflector). Open symbols refer to textured surfaces without mixing.",
       "(b) «Gain in {m4} for complete mixing at the escape interface as a function of {P126.m2}. (c) Gain in {m6} expected from the fully randomized model as a function of {m5}. The planar interface ({P126.m2} = ∞) lies outside the range of (b) and (c), with gains of 10.4 pp and 41.4 pp, respectively.» (d) {m7} of HG scattering layers «on the planar interface» with various {m8}« (g in the legend)» as a function of {m9}. (e) Extraction efficiency of a slab with refractive index {S:n|slab} and back reflectance {m11}, in which an isotropic light source is located. The efficiencies are calculated for each mixing position («black»: no mixing at the planar interface; red: mixing at the escape interface; blue: mixing at the back reflector«; solid lines: {P114.m11} = 0.90; dashed lines: {P114.m11} = 0.98»). «Open symbols show ray-traced textured exit faces at {P114.m11} = 0.90 without additional mixing.»",
  allow_mixed=True)
# --- 4.2
E(115, "depends on the incident angle [Fig. 2(b)].",
       "depends on the incident angle«: it is 28 pp for the planar interface (Table 2), up to 15 pp for the wavy surfaces, and below 3 pp for the MLAs».")
E(116, "Next, Fig. 2(c) shows the gain in", "Next, Fig. 2«(b)» shows the gain in")
E(116, "if the full spectrum is considered. In contrast, the fully randomized model predicts a gain of up to 19 pp for these structures. This overestimation is largest for the shallow wavy surfaces, and only 1–3 pp for the MLAs.",
       "if the full spectrum is considered. «This gain tends to increase with {P126.m2}, since a structure that already mixes the light within a few passes has little to gain from further mixing.» In contrast, the fully randomized model predicts a gain of up to 19 pp for these structures«, which is nearly proportional to {P114.m5} [Fig. 2(c)]». This overestimation is largest for the shallow wavy surfaces, and only «1–4 pp» for the MLAs.")
E(117, "can achieve an {m3} of over 92% of that of the ideal mixing layer.",
       "can «recover about 92% of the difference in {m3} between the planar interface without a scattering layer (0.384) and the ideal mixing layer (0.798, Table 2)».")
E(118, "in a slab with {m0} = 1.5,", "in a slab with {S:n|slab} = 1.5,")
E(118, "the result is close to the fully randomized model without mixing at the interface.",
       "the result is close to the fully randomized model without mixing at the interface« [symbols in Fig. 2(e)]».")
# --- Fig. 3 caption, 4.3
E(121, "according to the type of structure, where the bar for each type shows the average value. (c) Maximum error of the structures in the library and of the newly added structures.",
       "according to the type of structure. (c) Maximum error of the structures in the library and of the newly added structures«, which are grouped into curved structures, faceted structures, and structures with a reducible {P30.m0}».",
  allow_mixed=True)
E(122, "and some scattering layers [Fig. 3(b)], and it persists",
       "and some scattering layers [Fig. 3(b)]«, where the average error is 0.63 pp for the wavy surfaces and the freeform MLAs and below 0.3 pp for the other types», and it persists")
# --- Fig. 4 caption, 4.4
E(126, "(c) Late-pass escape ratio against {m5}.", "(c) Late-pass escape ratio {P111.m3} against {m5}.", allow_mixed=True)
E(126, "(a) {m1} and {m2} for each structure.", "(a) {m1} and {m2} for each structure« (the planar interface, for which {P126.m2} = ∞, is not shown)».", allow_mixed=True)
E(129, "To approach this limit, a different approach with selectivity in the angle of incidence on the structure is needed. Section 4.5 examines whether this approach can increase {m3}.",
       "«Therefore, changing the lenslet profile leaves little room for a higher {m3}. The only remaining route toward the limit of 0.540 is an interface whose {P129.m1} is selective in the angle of incidence, and Section 4.5 examines how much this route can add.»")
# --- Fig. 5 caption, 4.5
E(133, "for nine different structures (device with an Al electrode, {m1} = 550 nm).",
       "for nine different structures (device with an Al electrode, {m1} = 550 nm). «In the legend, “No or reflective mixing” denotes the loss from no mixing or from mixing at the escape interface.»", allow_mixed=True)
E(133, "(b) {m2} as a function of the round-trip loss {m3}. For the lines, the round-trip loss is varied by multiplying the absorption {m4} of the Al stack by the same factor at all angles, whereas the symbols denote {m5} of the three device stacks. (c) Upper bound of {m6} relative to the hemispherical MLA for an angle-independent {m7}, for the best interface with complete mixing at the escape interface, and for an angle-selective interface combined with the ideal mixing layer. The gray dotted line refers to the round-trip loss of the device with an Al electrode.",
       "(b) {m2} «of six structures» as a function of the round-trip loss {m3}. «The» round-trip loss is varied by multiplying the absorption {m4} of the Al stack by the same factor at all angles. (c) Upper bound of {m6} relative to the hemispherical MLA «when the escape probability for uniform radiance cannot exceed {P136.m0}:» for an angle-independent {m7}« (black)», for the best «angle-selective» interface with complete mixing at the escape interface« (red)», and for an angle-selective interface combined with the ideal mixing layer« (blue)». «The round-trip loss of the device with an Al electrode is 0.167.»",
  allow_mixed=True)
E(136, "on the incident angle of the light in the substrate.",
       "on the incident angle of the light in the substrate«, not to the angular distribution of the light emitted into air».")
E(136, "Consequently, in the case of complete mixing", "Consequently, «for the device with an Al electrode,» in the case of complete mixing")
# --- Fig. 6 caption, 4.6
E(139, "(a) orange and (b) green OLEDs. (c)",
       "(a) orange and (b) green OLEDs. «Lines show the ray-tracing simulation with the device layout, symbols show the mean of the measured devices, and the dashed line shows a Lambertian emitter. The measured profiles of the green OLEDs with MLAs are shown up to 60°.» (c)", allow_mixed=True)
E(139, "Total EQE of the orange (filled) and green (open) OLEDs at 1000 cd/m",
       "Total EQE of the orange and green OLEDs «with the hemispherical (red) and freeform (blue) MLAs» at 1000 cd/m", allow_mixed=True)
E(139, "(lines: calculated with the ray-tracing simulation, filled symbols: orange OLEDs, open symbols: green OLEDs).",
       "(lines: calculated with the ray-tracing simulation, «circles: measured orange OLEDs, triangles: measured green OLEDs»). «For the green OLEDs with MLAs, the intensity at 70° and 80° was taken from the ray-tracing simulation when the angular factor and the total EQE were calculated, because these angles were not measured or were excluded owing to suspected stray light (Sec. S6).»", allow_mixed=True)
E(140, "and characterizing them [Fig. 6(a)].", "and characterizing them.")
E(141, "As shown in Figs. 6(b) and 6(c),", "As shown in Figs. 6«(a)» and 6«(b)»,")
E(141, "[Fig. 6(d)]", "[Fig. 6«(c)»]")
E(141, "as illustrated in Fig. 6(e).", "as illustrated in Fig. 6«(d)».")
E(141, "Thus, an attempt to improve the optical properties of OLEDs by modulating the lenslet profile is likely to end up modifying the angular characteristics, not increasing the extraction efficiency.",
       "Thus, an attempt to improve the «total efficiency» of OLEDs by modulating the lenslet profile is likely to end up modifying the angular characteristics, not increasing the extraction efficiency. «This conclusion concerns the angle-integrated efficiency; the intensity in the normal direction does depend on the lenslet profile, as the angular factors in Fig. 6(d) show.»")
# --- Conclusion
E(143, "is only 6 pp higher than the hemispherical MLA.", "is only 6 pp higher than the hemispherical MLA« for the device with an Al electrode».")
# --- References: titles checked against Crossref / OpenAIRE on 2026-12-20
for i in (178, 183, 184, 187, 198): E(i, " [title to be verified]", "")
E(186, "[title to be added],", "«\"Thermodynamics of light extraction from luminescent materials,\"»")
# --- End matter (provisional)
d.append(145, " [to be added]")
d.append(146, " The authors declare no conflicts of interest. [to be confirmed]")
d.append(147, " Data underlying the results presented in this paper are not publicly available at this time but may be obtained from the authors upon reasonable request. [to be confirmed]")
d.append(148, " See Supplement 1 for supporting content.")
d.save(sys.argv[2]); print(len(d.log), 'edits')
for i, o, n, dropped in d.log:
    if dropped: print('dropped equations in', i, dropped)
