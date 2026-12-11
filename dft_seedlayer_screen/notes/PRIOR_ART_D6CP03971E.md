# Prior-art check: PCCP 2026, doi 10.1039/d6cp03971e (checked 2026-12-11)

**Abroshan, Giesen, Winget, Kwak, Halls (Schrödinger), "Anode chemisorption and interfacial
charge transfer: a mechanistic picture of HAT-CN as a hole-injection layer in OLEDs", PCCP 2026.**

Access: Crossref metadata, abstract and reference list only. RSC full text returned 403.

Abstract (Crossref): HAT-CN chemisorbs to the ITO anode through multiple nitrile groups and raises
the local work function. Its high Tg keeps the layer intact as the HTL interface broadens. At the
HAT-CN:HTL contact the HOMO–LUMO gap collapses to about 0.5 eV.

Methods, inferred from the reference list:
- Quantum ESPRESSO, PBE, ultrasoft pseudopotentials: periodic slabs on ITO (In2O3, Marezio 1966).
- Desmond MD plus Schrödinger MS Suite 2026-3 and an ML force field (arXiv:2505.06462): amorphous
  film / interface broadening.

## Overlap with this project

| Item | This paper | This project | Overlap |
|---|---|---|---|
| Substrate | ITO (oxide) | Ag adatom / ultrathin Ag | none |
| Question | HIL mechanism (WF, CT) | Ag seed/nucleation descriptor | none |
| Nitrile chemisorption of HATCN | yes (on ITO) | yes (Ag–N≡C E_b 1.63 eV) | conceptual only |
| HATCN:HTL charge transfer | yes (gap ~0.5 eV) | ΔG_CT, λ vs NPB (dimers) | partial |
| Seed descriptor / Konica validation | no | yes (ρ = 0.89) | none |
| New molecule design (Hz-X-Hz) | no | yes | none |
| Rs/T experiment | no (apparently) | planned | none |

## Use
- Cite it in the introduction or discussion for HATCN nitrile chemisorption and the HATCN:HTL
  charge-transfer gap. In an inverted TEOLED, HATCN is both the Ag seed and the hole injector, so
  this paper supports the injector half.
- Caveat to address: interface broadening (HTL/HATCN intermixing). If the HATCN layer is thin
  (≤2 nm), the HTL may lower the surface nitrile density that Ag sees. Put an AFM/XPS check or a
  HATCN thickness series in the experiment plan.
- Competitive note: the Schrödinger group is active in OLED interface simulation. A step to
  metal/organic seed work is possible, so publish the descriptor paper soon.
