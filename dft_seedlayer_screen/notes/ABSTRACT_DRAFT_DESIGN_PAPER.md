# 논문 2 (지표 기반 seed 설계) abstract 초안 (2026-12-05)

계산 결과만으로 쓴 버전이다. 숫자 출처: `CANDIDATE_COMPARISON.md`, `KONICA_TABLE2_RESCORE.md`, `SYNTHESIS_HZ_CCN_HZ.md`.

## 제목 후보

1. Heptazine dimers as transparent, amorphous seed layers for ultrathin silver electrodes: descriptor-guided design beyond HATCN
2. Beyond HATCN: a validated descriptor and non-degenerate acceptor design for organic seed layers of ultrathin Ag electrodes

## Abstract (약 240단어)

Ultrathin (<10 nm) silver electrodes for top-emitting and transparent OLEDs rely on an organic seed layer that traps Ag adatoms. The benchmark seed, HATCN, binds Ag strongly but forms crystalline films, and its radical anion at the Ag interface absorbs in the visible. Here we introduce a two-tier descriptor for seed performance: a binding gate on the hybrid-DFT Ag adsorption energy (E_b ≥ 0.30 eV), followed by the areal density of trapping sites. Against reported sheet resistances of 5 nm Ag on eleven N-heterocyclic seeds, the descriptor reproduces the ranking with Spearman ρ = 0.89. Applied to commercial hole-injection materials and p-dopants, it finds no replacement for HATCN: NDP-9 and F6-TCNNQ bind Ag more strongly but offer only 30–37% of its site density. Guided by the descriptor, we design s-heptazine dimers bridged by NCN, O, S or C(CN)₂ linkers. All four pass the binding gate (E_b = 0.59–1.14 eV) and raise the site density by about 20%. They also carry a lower shape-based crystallization risk, and their radical anions absorb 6–180 times less visible light than that of HATCN. As charge-generation acceptors they offer up to 0.39 eV more driving force against NPB, with one-third of HATCN's reorganization energy (0.06–0.07 vs 0.19 eV), because they lack the degenerate LUMO that makes the HATCN anion Jahn–Teller active. Two routine settings hide this distortion and misstate HATCN's reorganization energy by up to fivefold: Fermi smearing in tight-binding optimization and default SCF guesses for the anion. Finally, reaction thermodynamics for SNAr routes from cyameluric chloride identify the cyanamide-bridged dimer as the most accessible target.

## 짧은 버전 (약 150단어)

Organic seed layers enable continuous silver films only a few nanometres thick, but the standard seed, HATCN, crystallizes and its interfacial radical anion absorbs visible light. We define a two-tier descriptor: a hybrid-DFT Ag-binding gate, followed by the areal density of trapping sites. It reproduces reported sheet-resistance rankings of 5 nm Ag (ρ = 0.89) and shows that no commercial p-type material outperforms HATCN. Using the descriptor, we design s-heptazine dimers that pass the binding gate with 20% higher site density and a lower crystallization risk. Their anions absorb 6–180 times less visible light, and they provide stronger charge-generation driving force with one-third of HATCN's reorganization energy. We trace HATCN's large reorganization energy to Jahn–Teller distortion of its degenerate LUMO, which routine computational settings conceal. Reaction thermodynamics single out a cyanamide-bridged dimer as the synthetic lead.

## 쓰기 전에 짚을 점

- **실험 없음.** 지금 상태로는 계산 논문(J. Mater. Chem. C, Chem. Mater., npj Comput. Mater. 급)이다. 합성 1종과 Ag 5 nm 면저항·투과율만 붙어도 급이 크게 오른다.
- **"amorphous", "crystallization"**: 결정화 위험은 분자 모양 기반 점수다. 본문에서 그렇게 밝히고, abstract에서는 "shape-based"를 유지한다.
- **ΔG_CT**: 기체상 값이고 HATCN과의 차이만 주장한다.
- **Hz-NCN-Hz 이성질체**: 카보다이이미드 이성질체가 0.19 eV 더 안정하다(PBE0). 심사에서 반드시 물을 것이므로, 제출 전에 카보다이이미드의 seed 지표를 계산해 둔다.
- **지표 검증 범위**: Konica 11종은 피리딜 N 계열이다. HATCN·heptazine 같은 니트릴·트리아진 계열로의 외삽은 근거가 약하다. 논문 1(시판 물질 실험)이 이 계열의 검증 역할을 해야 한다.
