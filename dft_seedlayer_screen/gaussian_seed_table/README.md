# Ag 단원자 결합 표의 Gaussian 계산 파일과 조건

대상 표 (+ NDP-9):

| 물질 | E_b (eV) | q(Ag₁) (e) | Δq (e) |
|---|---|---|---|
| HATCN | 1.63 | +0.57 | −0.20 |
| F4TCNQ | 1.21 | +0.55 | −0.27 |
| F6-TCNNQ | 1.20 | +0.64 | −0.26 |
| p-bPPhenB | 0.79 | +0.15 | −0.31 |
| Bphen | 0.62 | −0.09 | −0.35 |
| B3PyMPM | 0.42 | −0.07 | −0.24 |
| NPB | 0.25 | −0.06 | −0.02 |
| MoOx | 2.16 | +0.72 | +0.46 |
| NDP-9 (추가) | 2.24 | +0.54 | −0.18 |

이 폴더는 표의 E_b와 q(Ag₁)를 Gaussian 16으로 그대로 재현할 수 있는 입력 파일 묶음이다. 캠페인 당시 실제로 돌린 원본 입력도 함께 넣었다.
**Δq는 Gaussian 값이 아니다.** GFN2-xTB로 계산한 값이다(3절).

---

## 0. 폴더 구조와 실행 순서

```
gaussian_seed_table/
  00_Ag_atom/Ag_atom_sp.gjf          Ag 원자 (0 2) — 모든 E_b에 공통
  01_HATCN/ … 09_NDP-9/
     <M>_Ag1_sp.gjf                  착물 단일점 → E(complex), Mulliken q(Ag1)
     <M>_mol_sp.gjf                  분자 단일점 (착물 안의 구조 그대로) → E(molecule)
     <M>_Ag1.xyz                     착물 구조 (Ag가 마지막 원자)
     opt/<M>_Ag1_opt.gjf             Ag만 최적화 (선택 사항, 자리를 어떻게 찾았는지 재현)
     original/                       캠페인 때 실제로 돌린 Gaussian 입력 (참고용)
  RUN_ALL.bat                        번호 폴더의 *.gjf를 순서대로 g16 실행 (opt/, original/은 실행하지 않음)
  harvest_gaussian.py                .out을 읽어 E_b와 q(Ag1) 표를 출력
```

1. `RUN_ALL.bat`을 이 폴더에서 실행한다. 단일점 19개이고, 끝난 작업(.out에 Normal termination)은 건너뛴다.
2. `python harvest_gaussian.py`로 E_b와 q(Ag1)를 읽는다.
3. `%NProcShared`/`%Mem`은 60원자 미만 8코어/48 GB, 그 이상 16코어/96 GB로 넣었다. 장비에 맞게 고쳐도 결과는 바뀌지 않는다.

---

## 1. 공통 계산 조건 (모든 Gaussian 작업)

```
#P PBE1PBE/Def2SVP EmpiricalDispersion=GD3BJ SP SCF=(XQC,MaxCycle=128,VShift=300) NoSymm
```

| 항목 | 설정 | 설명 |
|---|---|---|
| 프로그램 | Gaussian 16 Rev. C.01 (Windows G16W) | 원 계산 환경 |
| 범함수 | `PBE1PBE` (= PBE0, HF 교환 25%) | 순수 PBE는 Ag–억셉터 전하이동계에서 SCF 해가 둘로 갈려 0.5 eV까지 흔들렸다. 25% 정확교환이 gap을 벌려 이를 없앤다. |
| 기저 | `Def2SVP` | Ag, Mo는 Gaussian이 def2 ECP를 자동으로 붙인다(내핵 28전자, Stuttgart–Köln ECP). 별도 `Pseudo=Read`가 필요 없다. |
| 분산 보정 | `EmpiricalDispersion=GD3BJ` | Grimme D3, Becke–Johnson 감쇠. G16은 D3 에너지를 `SCF Done`에 포함시킨다. |
| 적분 격자 | 기본값 (G16: UltraFine) | 따로 지정하지 않았다. |
| 밀도 적합 | **사용 안 함** | `/Auto` fitting은 벤젠 총에너지를 0.226 eV 바꾸고 더 느려서 기각했다. |
| SCF | `XQC,MaxCycle=128,VShift=300` | DIIS가 진동하면 QC로 자동 전환한다. VShift(0.3 Ha)는 수렴 경로만 바꾸고 수렴한 에너지는 바꾸지 않는다(소수점 9자리 동일 확인). |
| 대칭 | `NoSymm` | 좌표를 입력 그대로 유지한다(동결 좌표·Ag 위치 보존). |
| 전하/다중도 | 착물 + Ag₁ `0 2`, 분자 `0 1`, Ag 원자 `0 2`, 착물 + Ag₂ `0 1` | 다중도 2는 자동으로 비제한(UPBE1PBE)이 된다. S² ≈ 0.75–0.77을 확인했다. |
| 안정성 검사 | `Stable` 사용 안 함 | 대신 PBE0 + VShift로 같은 해에 도달하는지 반복 실행으로 확인했다. |
| BSSE | **counterpoise 보정 없음** | def2-SVP의 BSSE는 HATCN 0.12, F4TCNQ 0.08, Mo3O9 0.07, 벤젠 0.04 eV(`runs/eb_bsse_basis.json`). 절대값보다 순서로 읽는다(5절). |

### 결합에너지 정의

```
E_b = E(molecule) + E(Ag atom) − E(complex)        (모두 SCF Done, D3 포함)
```

- 분자는 착물 안의 구조 그대로 단일점을 계산한다. 기판을 동결했으므로 분자 변형 에너지는 들어가지 않는다.
- E_b > 0이면 결합이다. 1 Ha = 27.211386 eV.
- q(Ag₁)은 착물 출력의 Mulliken 전하 중 Ag 원자 값이다. 개각이므로 `Mulliken charges and spin densities` 블록에서 읽는다.

### 구조 (기판은 모든 작업에서 동결)

- 유기 분자는 RDKit 3D 생성 → GFN2-xTB 최적화(xtb 6.7.1, `--opt tight`)로 만들었다. PBE0에서는 기판을 다시 최적화하지 않았다.
- Mo3O9는 PBE-D3BJ/def2-SVP로 최적화한 구조다.
- Ag 위치는 Gaussian `Opt`로 Ag만 최적화했다. 데카르트 좌표 입력에서 기판 원자는 freeze code `-1`, Ag는 `0`이다(`opt/` 파일 형식 참조).
  - 기본 수렴 기준과 `MaxCycles=80`을 썼다.
  - HATCN aza 포켓은 사이트 조사(package F)에서 `Opt=(Loose,MaxCycles=60)`으로 찾았다.

---

## 2. 물질별 출처

| 폴더 | E_b 출처 | 착물 구조(Ag 위치) | 원 계산 | 참고 |
|---|---|---|---|---|
| 01_HATCN | **Gaussian**, package F 사이트 조사 | aza 포켓(고리 N 두 개 킬레이트), Ag–N 2.27 Å | `original/HATCN_1atop.gjf` (Opt=Loose) → `HATCN_mol.gjf` | 처음 쓰던 니트릴 포켓 자리(`original/HATCN_site.gjf`)는 0.604 eV. 8개 자리 중 최강 자리가 1.631 |
| 02_F4TCNQ | **Gaussian**, stage 1 | 니트릴 N 위, Ag–N 2.10 Å | `original/F4TCNQ_site.gjf` → `F4TCNQ_mol.gjf` | 사이트 조사에서도 최강 자리였다 |
| 03_F6-TCNNQ | **PySCF** (같은 수준) | GFN2 사이트 조사(`lpF14`)의 Ag 위치, Ag–N 2.07 Å. **PBE0로는 Ag를 이완하지 않았다** | 분자 전체(26원자) | 여기의 `_sp` 두 개가 표 값을 그대로 재현하는 Gaussian 입력이다 |
| 04_p-bPPhenB | **Gaussian**, stage 1 | 페난트롤린 킬레이트, Ag–N 2.35/2.37 Å | `original/pbPPhenB_site.gjf` (Ag를 0.81 Å 밖으로 밀고 시작) → `pbPPhenB_mol.gjf` | |
| 05_Bphen | **Gaussian**, stage 1 | 페난트롤린 킬레이트, Ag–N 2.51 Å (×2) | `original/Bphen_site.gjf` → `Bphen_mol.gjf` | |
| 06_B3PyMPM | **Gaussian**, stage 1 | 피리딜 N, Ag–N 2.66 Å | `original/B3PyMPM_site.gjf` → `B3PyMPM_mol.gjf` | |
| 07_NPB | **PySCF** (같은 수준, fragment) | GFN2 사이트(`bridge6`), 고리 사이 C–C 위, 최근접 H 2.73 Å. PBE0 이완은 하지 않았다 | 전자 항: Ag 반경 5 Å fragment(40원자) / D3: 분자 전체 | 여기 입력은 **분자 전체**(79원자)다. fragment 값과는 약 0.01 eV 이내로 맞을 것으로 예상한다(검증한 4종의 최대 차이 0.013 eV) |
| 08_MoOx_Mo3O9 | **Gaussian**, package E 산화물 사이트 조사 | Mo3O9 고리의 다리 O(μ2-O)에 고리 평면 바깥쪽에서 접근, Ag–O 2.09 Å | `original/Mo3O9_bridgeO_out.gjf` → `Mo3O9_mol.gjf` | MoOx 막을 Mo3O9 클러스터 하나로 근사했다. 다른 자리: 말단 O 위 2.161, 다리 O 수직 2.154 eV |
| 09_NDP-9 | **PySCF** (같은 수준, 분자 전체 48원자) | GFN2 사이트(`atop10`), 시아노 N 두 개 사이, Ag–N 2.17 Å. PBE0 이완은 하지 않았다 | 분자 전체 | 다른 두 자리는 분자 전체 기준 1.23, 1.05 eV. NDP-9 구조는 특허에 그려진 [3]라디알렌 구조다(Novaled는 공식 공개하지 않았다) |

### 예상 결과 (검산용)

| 물질 | 원자 수(착물) | E(complex) (Ha, 원 계산) | E_b (eV) | q(Ag₁) Mulliken |
|---|---|---|---|---|
| HATCN | 31 | −1487.26603225 | 1.631 | +0.572 |
| F4TCNQ | 21 | −1220.50829616 | 1.208 | +0.545 |
| F6-TCNNQ | 27 | (PySCF) | 1.202 | +0.638 |
| p-bPPhenB | 73 | −1978.80201161 | 0.785 | 표 +0.15 |
| Bphen | 43 | −1178.78016935 | 0.621 | 표 −0.09 |
| B3PyMPM | 70 | −1897.87812316 | 0.416 | 표 −0.07 |
| NPB | 79 | (PySCF, fragment) | 0.254 | −0.060 |
| Mo3O9 | 13 | −1027.62105206 | 2.164 | +0.722 |
| NDP-9 | 49 | (PySCF) | 2.240 | +0.543 |

- PySCF 값을 Gaussian과 비교하는 기준은 `notes/CLOUD_VS_WORKSTATION.md`에 있다.
  - 같은 구조에서는 E_b가 1 meV 이내로 일치했다(HATCN 1.631 / 1.631, B3PyMPM 0.416 / 0.416).
  - 총에너지는 원자당 약 0.3 meV 차이가 났다. PySCF의 density fitting과 격자 차이 때문이며, E_b에서는 상쇄된다.
- 이번 정리 과정에서 각 `<M>_mol_sp.gjf`의 분자 좌표를 원 캠페인 입력(`original/*_mol.gjf`)과 대조했다. HATCN만 0.0013 Å 차이가 있고(xyz 저장 자릿수 차이), 나머지는 일치한다.

---

## 3. Δq — GFN2-xTB 값 (Gaussian 아님)

`Δq = q_total(Ag₂) − q(Ag₁)`이다. 두 번째 Ag가 붙을 때 Ag 전체가 가진 전하가 어떻게 변하는지를 본다. 음수이면 Ag₂가 되면서 전자를 되돌려받아 금속 쪽으로 돌아간다는 뜻이다.

| 항목 | 설정 |
|---|---|
| 프로그램 | tblite (GFN2-xTB), ASE BFGS |
| Ag₁ | GFN2 다중 사이트 조사에서 가장 깊은 자리(기판 동결, Ag만 이완, `fmax 0.05 eV/Å`) |
| Ag₂ | Ag₁에서 2.60 Å 떨어진 국소 접평면의 3방향에서 시작해 두 Ag를 이완하고, 가장 낮은 에너지를 택한다 |
| 다중도 | Ag 홀수 2, 짝수 1. 전자 온도 300 K(수렴 실패 시 1500 K) |
| 전하 | GFN2 Mulliken (`get_charges()`) |
| 스크립트 | `scripts/142_xtb_survey.py`(HATCN, F4TCNQ, p-bPPhenB, Bphen, B3PyMPM), `148_common_materials_survey.py`(F6-TCNNQ, NPB), `175_ndp9_direct.py`(NDP-9) |

- **같은 열의 q(Ag₁)(PBE0)와 Δq(GFN2)는 수준이 다르다.** GFN2의 Ag₁ 전하는 PBE0보다 작다. 예를 들어 HATCN은 GFN2 +0.31, PBE0 +0.57이다.
- GFN2로 계산한 Δq의 순서가 PBE0로 계산한 Δq의 순서와 같다는 것은 package G의 16개 구조에서 확인했다.
- **MoOx의 Δq +0.46은 Mo3O9 클러스터 값이 아니다.**
  - 주기 슬랩 MoO₃(010)에서 GFN2로 구한 값이다(전자 온도 1000 K, `scripts/146`, `runs/moo3_slab_xtb.json`). 같은 행의 E_b와 q(Ag₁)는 Mo3O9 클러스터 PBE0 값이다.
  - 산화물은 클러스터가 모두 가장자리여서, 막 표면에 더 가까운 슬랩 값을 썼다.
  - 표나 논문에서는 이 혼용을 각주로 밝히는 것이 좋다.

### Gaussian으로 계산한 Ag₂ (교차 검증, package G)

`original/*_Ag2.gjf`는 HATCN, F4TCNQ, Mo3O9 각각의 가장 깊은 자리에 Ag 두 개를 올려 PBE0로 최적화한 입력이다. 기판은 동결하고 Ag 두 개는 자유롭게 두었으며, 설정은 `Opt=(Loose,MaxCycles=80)`, `0 1`이다. `original/*_svp.gjf`는 같은 구조의 단일점으로, `Pop=(NBO,Hirshfeld)`를 붙였다.

PBE0 Mulliken 기준 Ag 전체 전하는 다음과 같다.

| | Ag₁ | Ag₂ | Δq (PBE0) | Δq (표, GFN2) |
|---|---|---|---|---|
| HATCN | +0.57 | +0.20 | −0.37 | −0.20 |
| F4TCNQ | +0.55 | +0.16 | −0.39 | −0.27 |
| Mo3O9 (클러스터) | +0.72 | +0.82 | +0.10 | (슬랩 +0.46) |

부호와 순서(유기 억셉터 < 0 < 산화물)는 두 수준에서 같다.
나머지 물질의 Ag₂ Gaussian 입력이 필요하면 GFN2 Ag₂ 구조로부터 같은 형식으로 만들 수 있다.

---

## 4. `original/` 파일 설명

| 파일 | 무엇 | route 차이 |
|---|---|---|
| `*_site.gjf` | stage 1: Ag만 최적화(기판 `-1`). 이전 수준(PBE/psi4)에서 남은 Ag 위치에서 출발 | `Opt=(MaxCycles=80)` |
| `HATCN_1atop.gjf` | package F 사이트 조사 중 aza 포켓으로 간 작업 | `Opt=(Loose,MaxCycles=60)`, `%NProcShared=3` |
| `Mo3O9_bridgeO_out.gjf` | package E 산화물 사이트 조사, 표의 MoOx 자리 | `Opt=(MaxCycles=80)` |
| `*_mol.gjf` | E_b용 분자 단일점(package C) | 같음 |
| `*_Ag2.gjf`, `*_svp.gjf` | package G Ag₂ 최적화, 전하 단일점 | 위 3절 |
| `00_Ag_atom/original/Ag_atom.gjf` | Ag 원자 | 같음 |

- `*_site.gjf`와 `HATCN_1atop.gjf`는 원래 생성 스크립트(`scripts/126_relax_sites.py`, `131_site_spread.py`)를 다시 실행해 만든 것이다.
  - 저장소에 남아 있던 같은 스크립트 산출물(`site_spread/HATCN_7hollow.gjf`)과 좌표·route가 글자 단위로 같았다.
- stage 1 최적화가 끝난 뒤의 E_b 단일점(분자 + Ag 원자)은 `%Chk`/`Guess=Read` 없이 새로 계산했다.

---

## 5. 해석할 때 주의할 점

- **Ag 원자 하나 + 분자 하나 모델이다.** 막 표면, 이웃 분자, Ag 클러스터 효과는 들어 있지 않다.
- **기판을 동결했다.** 분자 이완을 허용하면 E_b가 조금 커진다.
- **BSSE를 보정하지 않았다.** counterpoise와 def2-TZVP로 점검하면 HATCN aza 포켓 1.631(SVP) → 1.516(SVP+CP) → 1.496(TZVP+CP), Mo3O9 2.164 → 1.944(TZVP+CP), F4TCNQ 1.208 → 1.130(SVP+CP)이다. 순서는 유지된다(`runs/eb_bsse_basis.json`).
- **Mulliken 전하는 기저에 민감하다.** Hirshfeld, NPA, IAO로 바꿔도 순서는 같았다(`charge_jobs/`, `runs/charge_robustness_local.json`).
- **F6-TCNNQ, NPB, NDP-9의 Ag 위치는 GFN2가 찾은 자리를 PBE0 단일점으로 평가한 것이다.**
  - `opt/` 입력으로 PBE0 이완을 하면 E_b가 약간 커질 수 있다.
  - 같은 방식으로 평가한 DMABN, Liq, Cu4I4 세 경우에는 GFN2 위치와 PBE0 이완 위치의 E_b 차이가 0.03 eV 이내였다.
- 생성 스크립트는 `scripts/191_gaussian_seed_table_package.py`다.
