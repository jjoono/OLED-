# B3PyMPM:Cs₂CO₃ 대 HATCN: Ag seed 성능 차이 (2026-12-10)

질문: B3PyMPM:Cs₂CO₃ 위와 HATCN 위에서 초박막 Ag(5–12 nm) 성장 차이가 큰가?

## 1. 우리 계산 (기존 결과 + 추정)

| 층 | 최강 자리 E_b (PBE0, eV) | 결합 자리 | 자리 밀도 D (1000 Å²당) | Konica 척도 N 밀도 (×10⁻³ Å⁻²) |
|---|---|---|---|---|
| HATCN | 1.63 (aza 포켓, 니트릴 N) | 12 | **37.8** | 37.8 (aza만 18.9) |
| B3PyMPM | 0.42 (피리딜 N) | 6 | 7.9 | 9.0 |
| B3PyMPM:Cs₂CO₃ 5–20 wt% | Cs 이웃 자리 약 0.9로 가정* | 6 + Cs당 1–2 | **8.2–10.7 (추정)** | – |

\* Bphen⁻Cs⁺에서 계산한 값(0.89 eV, `COMMON_OLED_MATERIALS_SEED_RANKING.md`)을 빌려 왔다. B3PyMPM에는 킬레이트 포켓이 없어 Cs⁺ 자리가 다를 수 있다. B3PyMPM–Cs는 계산하지 않았다. 도핑 몰비: 5/10/15/20 wt% → B3PyMPM당 Cs 0.20/0.42/0.67/0.95개. Cs가 피리딜 N을 막는 효과는 넣지 않았다(상한).

- 자리 밀도는 3.5–4.6배, 최강 자리 결합은 약 1.8배(0.9 대 1.63 eV) 차이 난다.
- Cs 도핑으로 늘어나는 자리는 Cs 함량이 정한다. 10 wt%에서 D가 7.9 → 8.5–9.2로 조금 오를 뿐이다.
- **보정 범위 주의:** B3PyMPM의 N 밀도 9.0은 Konica 특허 데이터의 최상위 화합물(No09 8.99 → Ag 5 nm에서 122 Ω/□, No11 8.25 → 52 Ω/□)과 같은 수준이다. 반면 HATCN의 37.8은 보정 범위 밖이다. 따라서 "B3PyMPM 위 Ag 5 nm는 도통한다"는 Konica 기반 예측과 "HATCN이 그보다 얇게 닫힌다"는 외삽은 근거의 강도가 다르다.

## 2. 문헌 (출처 대조 완료, 같은 연구 안 직접 비교는 없음)

**HATCN을 seed로 쓴 Ag 성장 데이터가 문헌에 없다.**
- 여러 검색에서 HATCN 위 Ag의 연속화 두께, 두께별 면저항, AFM/SEM을 보고한 논문을 찾지 못했다. HAT-CN/Ag/HAT-CN 양극(Jeon 2015)은 소자 효율만 보고한다.
- 최근 문헌에서 HATCN은 대부분 Ag **위** 캡핑층(n ≈ 1.81)이다. Ag 아래 seed로는 p-bPPhenB, MoO₃, Al, Cs₂CO₃가 쓰인다.
- HATCN–Ag 결합의 근거는 Ag(111) 위 HATCN 표면과학이다(분자당 전자 약 1개 이동, 900 K까지 탈착 안 함, 일함수 +1 eV). 증착 순서가 반대라 성장 데이터가 아니다.

**Cs 함유 층: 순수 박층과 도핑 막의 결과가 갈린다.**
- 순수 Cs₂CO₃ 1–1.5 nm 박층은 Ag seed로 작동한다. Ag가 더 연속적이고 균일해진다(Cho 2011, 투명 OLED 투과율 최대 80%). Cs₂CO₃ 1 nm 위 Ag 8 nm 음극도 보고됐다(Kim 2015, 소자 투과율 74%).
- Yb 박층(0.1–5 nm) 위 Ag 5 nm는 20–30 Ω/□였다. Yb가 없으면 ≥10 MΩ/□였다(Joled 특허).
- n-도핑 유기 ETL 위 Ag는 섬 성장이 보고됐다.
  - n-도핑 ETL 90 nm 위 9·11·18 nm Ag가 퍼콜레이션된 섬 구조였다(Osram 특허, 도펀트 미특정).
  - Bphen:Liq 위 Ag는 20 nm 미만에서 연속막이 안 됐다(Light Sci. Appl. 2025).
- 해석: 표면이 Cs로 덮인 박층은 자리 밀도가 높다. 유기 매트릭스에 10 wt% 희석된 Cs는 자리가 드문드문하다. 우리 지표의 "자리 밀도는 Cs 함량이 정한다"와 맞는다.

**N-헤테로고리 ETL 자체도 좋은 seed가 될 수 있다.**
- p-bPPhenB(페난트롤린) 위 Ag는 2.1 Ω/□, 550 nm 투과율 83.8%였다. 110 °C 100 h 뒤에도 유지됐다(Kim, Lampande, Kwon 2019).
- p-bPPhenB의 우리 D는 5.9로 B3PyMPM(7.9)보다 낮다. 따라서 B3PyMPM 계열도 Ag 두께가 10 nm 이상이면 실용 수준일 수 있다.

**Cs₂CO₃ 쪽의 공정·신뢰성 문제**
- 증착 중 분해된다. 남는 화학종은 연구마다 다르다: 금속 Cs, CsO₂와 Cs 아산화물, 분해되지 않은 Cs₂CO₃.
- Cs⁺가 열로 확산한다. B3PyMPM 층이 늦추긴 하지만 100 °C에서 발광층까지 간다.
- Bphen:Cs₂CO₃ 소자의 T70은 2 h였다. 유기 n-도펀트 소자는 45 h였다.
- 대면적에서는 진공 오염과 균일도 문제로 Cs₂CO₃ seed를 쓰지 않는다(Sci. Adv. 2026).

## 3. 판단

1. **결합 자리 기준으로는 차이가 크다.** 자리 밀도가 약 4배, 결합 세기가 약 1.8배 차이 난다. Ag 5–8 nm 구간에서 HATCN 위가 먼저 닫힐 것으로 예측한다. 10–12 nm 이상에서는 차이가 줄어들 것이다.
2. **실측 차이의 크기는 아직 모른다.**
   - B3PyMPM은 이미 Konica의 좋은 피리딜 seed 수준이다.
   - HATCN은 보정 범위 밖이다.
   - 두 물질을 같은 조건에서 비교한 문헌이 없다.
3. **Cs₂CO₃ 도핑은 차이를 거의 줄이지 못한다.** 계산(D +0.3–2.8)과 문헌(도핑 막 위 섬 성장) 모두 같은 방향이다. 효과를 보려면 Cs₂CO₃를 1 nm 박층으로 따로 올려야 한다.
4. **소자 쪽 차이가 더 클 수 있다.**
   - HATCN은 아래층에서 전자를 받아도 Ag 결합이 유지된다(계산 157: 1.61 → 1.77 eV).
   - Cs 자리는 도펀트 전자에 의존하고 Cs가 이동한다.
   - 장기 안정성 면에서 HATCN이 유리하다.

## 4. 실험 제안 (보유 물질만으로, 문헌에 없는 첫 직접 비교)

같은 증착 배치·속도에서 Ag 4, 5, 6, 8, 10, 12 nm에 대해 면저항과 투과율을 잰다. 가능하면 SEM도 찍는다. seed는 아래 다섯 가지다.
- HATCN 5 nm
- B3PyMPM 25 nm
- B3PyMPM:Cs₂CO₃ (10 wt%) 25 nm
- B3PyMPM:Cs₂CO₃ / Cs₂CO₃ 1 nm
- TPBi 25 nm (예측 2 검증용 대조군)

판정 기준: 면저항이 처음 측정되는 두께와 8 nm에서의 면저항. 사전 등록 예측(`PREDICTION_REGISTER.md`)과 함께 쓴다.

## 출처

- Cho, Choi, Yoo, Opt. Express 19, 1113 (2011): https://doi.org/10.1364/OE.19.001113
- Kim et al., Adv. Funct. Mater. 2015 (ZnS/Cs₂CO₃/Ag 8 nm): https://doi.org/10.1002/adfm.201502542
- Joled US10529953B2: https://patents.google.com/patent/US10529953B2/en
- Osram US9786868B2: https://patents.google.com/patent/US9786868B2/en
- Light Sci. Appl. 2025 (Bphen:Liq/Ag): https://pmc.ncbi.nlm.nih.gov/articles/PMC11759713/
- Sci. Adv. 2026 (대면적 투명 OLED seed 비교): https://pmc.ncbi.nlm.nih.gov/articles/PMC13475577/
- Kim, Lampande, Kwon, ACS Photonics 2019 (p-bPPhenB/Ag): https://doi.org/10.1021/acsphotonics.9b01155
- Bae et al., Adv. Electron. Mater. 2019 (p-bPPhenB/Ag/HATCN): https://doi.org/10.1002/aelm.201900620
- Jeon, Choi, Kim, J. Nanosci. Nanotechnol. 2015 (HAT-CN/Ag/HAT-CN): https://doi.org/10.1166/jnn.2015.11190
- Bröker et al., PRL 104, 246805 (2010): https://doi.org/10.1103/PhysRevLett.104.246805
- HATCN on Ag(111), 전자 이동 (arXiv 2212.06943): https://arxiv.org/pdf/2212.06943
- Li et al., APL 90, 012119 (2007) (Cs₂CO₃ → 금속 Cs): https://doi.org/10.1063/1.2429920
- Huang, Xu, Yang, AFM 2007 (CsO₂ + 아산화물): https://doi.org/10.1002/adfm.200700051
- Chen & Wu, JAP 104, 113713 (2008) (분해 안 됨): https://doi.org/10.1063/1.3033501
- Wong, 열안정 inverted OLED (Cs⁺ 확산, B3PYMPM): https://ira.lib.polyu.edu.hk/bitstream/10397/95463/1/Wong_Thermally_Stable_Inverted.pdf
- ACS AMI 2015 (Bphen:Cs₂CO₃ 수명 2 h vs 45 h): https://doi.org/10.1021/acsami.5b00839
- Ossila B3PymPm (Rb₂CO₃ 15 wt% 도핑 예, LUMO 3.53 eV): https://www.ossila.com/products/b3pympm
