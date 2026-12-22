# BSDF 계산용 구조 목록과 LightTools 요소 파일 (2026-12-22)

본문 구조 라이브러리(보충 자료 표 S2)는 38개이고, 그 가운데 표면 구조는 31개입니다. 평면 계면 1개는 요소 파일이 필요 없고,
HG 산란층 6개는 부피 산란이라 요소 파일로 만들 수 없습니다. 그림 3(c)에 추가한 21개 구조(구면 캡, 범프, 고리 물결, 원뿔, 피라미드,
프리즘 격자)는 이 목록에 넣지 않았습니다. 각진 구조는 자유 곡면 격자로 옮기면 모서리가 뭉개지기 때문입니다.

`.ent` 파일은 Python 광선 추적이 쓴 형상 정의에서 직접 만들었습니다 (`make_library_ents.py`). `ent/` 폴더는 용량 때문에 저장소에 올리지 않고
압축 파일로 따로 전달합니다. 스크립트를 실행하면 같은 파일이 다시 만들어집니다.

| # | 이름 | 종류 | 바꾼 변수 | 그룹 | 요소 파일 | Scale | StretchZ |
|---|---|---|---|---|---|---|---|
| 1 | `hemi_0-20` | 반구형 MLA (육각 배열) | EQE 0-20 | hex | `hemi_0-20.1.ent` | 1.0 | 1.0 |
| 2 | `hemi_20-40` | 반구형 MLA (육각 배열) | EQE 20-40 | hex | `hemi_20-40.1.ent` | 1.0 | 1.0 |
| 3 | `hemi_40-60` | 반구형 MLA (육각 배열) | EQE 40-60 | hex | `hemi_40-60.1.ent` | 1.0 | 1.0 |
| 4 | `hemi_60-80` | 반구형 MLA (육각 배열) | EQE 60-80 | hex | `hemi_60-80.1.ent` | 1.0 | 1.0 |
| 5 | `hemi_total` | 반구형 MLA (육각 배열) | EQE total | hex | `hemi_total.1.ent` | 1.0 | 1.0 |
| 6 | `free_20-40` | 자유형 MLA (육각 배열) | EQE 20-40 | hex | `free_20-40.1.ent` | 1.0 | 1.0 |
| 7 | `free_40-60` | 자유형 MLA (육각 배열) | EQE 40-60 | hex | `free_40-60.1.ent` | 1.0 | 1.0 |
| 8 | `free_60-80` | 자유형 MLA (육각 배열) | EQE 60-80 | hex | `free_60-80.1.ent` | 1.0 | 1.0 |
| 9 | `free_total` | 자유형 MLA (육각 배열) | EQE total | hex | `free_total.1.ent` | 1.0 | 1.0 |
| 10 | `A_shape0.0` | 랜덤 MLA | lenslet shape, spread 0.0 | random | `A_shape0.0.1.ent` | 0.1 | 1.0 |
| 11 | `A_shape0.1` | 랜덤 MLA | lenslet shape, spread 0.1 | random | `A_shape0.1.1.ent` | 0.1 | 1.0 |
| 12 | `A_shape0.2` | 랜덤 MLA | lenslet shape, spread 0.2 | random | `A_shape0.2.1.ent` | 0.1 | 1.0 |
| 13 | `A_shape0.4` | 랜덤 MLA | lenslet shape, spread 0.4 | random | `A_shape0.4.1.ent` | 0.1 | 1.0 |
| 14 | `A_shape0.7` | 랜덤 MLA | lenslet shape, spread 0.7 | random | `A_shape0.7.1.ent` | 0.1 | 1.0 |
| 15 | `A_shape1.0` | 랜덤 MLA | lenslet shape, spread 1.0 | random | `A_shape1.0.1.ent` | 0.1 | 1.0 |
| 16 | `B_aspect0.2` | 랜덤 MLA | lenslet height, spread 0.2 | random | `B_aspect0.2.1.ent` | 0.1 | 1.0 |
| 17 | `B_aspect0.4` | 랜덤 MLA | lenslet height, spread 0.4 | random | `B_aspect0.4.1.ent` | 0.1 | 1.0 |
| 18 | `B_aspect0.6` | 랜덤 MLA | lenslet height, spread 0.6 | random | `B_aspect0.6.1.ent` | 0.1 | 1.0 |
| 19 | `C_jitter0.05` | 랜덤 MLA | lenslet position, jitter 0.05 | random | `C_jitter0.05.1.ent` | 0.1 | 1.0 |
| 20 | `C2_jitter0.05_r20` | 랜덤 MLA | lenslet position, jitter 0.05, radius spread 0.2 | random | `C2_jitter0.05_r20.1.ent` | 0.1 | 1.0 |
| 21 | `C_jitter0.1` | 랜덤 MLA | lenslet position, jitter 0.1 | random | `C_jitter0.1.1.ent` | 0.1 | 1.0 |
| 22 | `C2_jitter0.1_r20` | 랜덤 MLA | lenslet position, jitter 0.1, radius spread 0.2 | random | `C2_jitter0.1_r20.1.ent` | 0.1 | 1.0 |
| 23 | `C_jitter0.2` | 랜덤 MLA | lenslet position, jitter 0.2 | random | `C_jitter0.2.1.ent` | 0.1 | 1.0 |
| 24 | `C2_jitter0.2_r20` | 랜덤 MLA | lenslet position, jitter 0.2, radius spread 0.2 | random | `C2_jitter0.2_r20.1.ent` | 0.1 | 1.0 |
| 25 | `C_jitter0.3` | 랜덤 MLA | lenslet position, jitter 0.3 | random | `C_jitter0.3.1.ent` | 0.1 | 1.0 |
| 26 | `C2_jitter0.3_r20` | 랜덤 MLA | lenslet position, jitter 0.3, radius spread 0.2 | random | `C2_jitter0.3_r20.1.ent` | 0.1 | 1.0 |
| 27 | `W_slope0.2` | 물결 표면 | rms slope 0.2 | wavy | `wavy_P7_slope1.1.ent` | 0.1 | 0.2 |
| 28 | `W_slope0.4` | 물결 표면 | rms slope 0.4 | wavy | `wavy_P7_slope1.1.ent` | 0.1 | 0.4 |
| 29 | `W_slope0.7` | 물결 표면 | rms slope 0.7 | wavy | `wavy_P7_slope1.1.ent` | 0.1 | 0.7 |
| 30 | `W_slope1.0` | 물결 표면 | rms slope 1.0 | wavy | `wavy_P7_slope1.1.ent` | 0.1 | 1.0 |
| 31 | `W_slope1.5` | 물결 표면 | rms slope 1.5 | wavy | `wavy_P7_slope1.1.ent` | 0.1 | 1.5 |

## 요소 파일의 형상

- **육각 배열 MLA (9개)**: 렌즈 하나(반지름 1, 원형 조리개)의 높이 격자 161 × 161. 프로파일은 최적화 결과의 제어점을 PCHIP으로 이은 것에 높이 배율을 곱한 것으로,
  Python 계산(`multipass_reset/run_bsdfs.py`)과 같습니다. 조리개 바깥의 격자는 테두리 기울기를 매끄럽게 이어 붙인 값이라 테두리에서 꺾임이 없습니다.
  `free_40-60`은 테두리 기울기가 −49로 매우 가팔라서, 테두리 근처 1~2%는 격자가 따라가지 못합니다.
- **랜덤 MLA (17개)**: 6 × 6 슈퍼셀의 한 주기(12 × 20.785)를 높이 격자 265 × 441(간격 0.05)로 담았습니다. 난수 순서는 `multipass_reset/run_random_sweep.py`와 같고,
  무작위 점 400개에서 Python이 추적한 높이 함수와 차이가 1e-14 이하입니다. 렌즈 테두리의 꺾임은 격자 간격 정도로 무뎌집니다.
- **물결 표면 (5개)**: `wavy_P7_slope1.1.ent` 하나에 StretchZ = rms 기울기를 줍니다. 높이가 기울기에 비례하는 같은 표면이기 때문입니다.

## 모델 준비 (그룹마다 한 번)

스크립트는 요소 파일, Scale, StretchZ, 굴절률, 입사각만 바꿉니다. 아래 값은 모델에서 미리 맞춰 두어야 합니다.

| 그룹 | 바탕 모델 | 배치 | X/Y 간격 | 영역 크기 | 광원 크기 |
|---|---|---|---|---|---|
| `hex` | `hexagonal_half_sphere_MLA_BSDF_JH_test.2.lts` | 육각 | 1.7321 / 2 (그대로) | 346.41 × 200 (그대로) | 2 × 3.4641 (그대로) |
| `random` | `wavysurface_1.lts` | 사각 | 1.2 / 2.07846 | 50 × 50 (그대로) | 1.2 × 2.07846 |
| `wavy` | `wavysurface_1.lts` | 사각 | 8.4 / 8.4 | 8.4 × 8.4 | 1.2 × 1.2 |

- `hex`: 요소의 렌즈 반지름이 1이므로 Scale = 1에서 간격 1.7321 × 2와 맞습니다 (지금 모델의 Scale 0.332는 반지름 3짜리 요소용).
- `random`: 요소의 긴 변(20.785)이 Y 간격 방향입니다. 광원의 긴 변이 요소의 긴 변과 같은 방향인지 3D 화면에서 확인하세요.
  이 그룹은 타일이 맞닿으므로 이음매가 렌즈를 가르는 곳에서 옆면 누설이 조금 남을 수 있습니다 (이음매 간격이 물결 표면 때의 10배 이상이라 훨씬 작을 것으로 예상).
- `wavy`: 요소가 하나만 놓이고 광원이 그 가운데에 오는지 확인하세요.
- 세 그룹 모두 굴절률은 스크립트가 `N_SUB`(기본 1.51)로 맞춥니다.

## 실행

1. `structures.csv`, `bsdf_all_structures.m`, `ent/` 폴더를 한 폴더에 두고 스크립트의 `LIB_DIR`을 그 경로로 바꿉니다.
2. LightTools에서 그룹의 모델을 열고 위 표대로 맞춥니다.
3. 스크립트의 `GROUP`을 정하고 실행합니다. 처음에는 `ONLY = {'hemi_total'}`처럼 하나만 돌려 요소가 제대로 놓이는지 3D 화면에서 확인하세요.
4. 구조마다 `result/<이름>.mat`과 `.csv`(180 × 90)가 저장됩니다. 10개 입사각마다 중간 저장하므로, 중단되면 다시 실행해 이어 갈 수 있습니다.
5. `summary_<그룹>.csv`에 p, p_mix, 1/n², 상세 균형 잔차가 정리됩니다. p가 1/n²을 넘으면 표시가 붙습니다.

MATLAB과 LightTools에서 실행해 보는 확인은 하지 못했습니다. 스크립트의 LightTools 호출은 `hexagonal_half_sphere_MLA_BSDF.m`과 `objFcn_supercell.m`에서 쓰던 것만 썼습니다.
