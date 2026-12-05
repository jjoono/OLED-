# 유기발광다이오드 기판 광추출에서 반사 혼합과 투과 혼합의 상반성 기반 분석

*(영문 원고 `manuscript_draft.md`의 한국어 대응본. 구성, 수치, 그림·표·식 번호, 참고문헌 번호는 영문본과 같다.)*

**저자** — [미정]

---

## 초록

유기발광다이오드(OLED) 기판에 붙이는 광추출 구조는 구조와 소자 사이를 여러 번 오가는 빛을 조금씩 내보내며, 통계 광선광학의 완전 무작위화 모델은 이 빛이 패스마다 같은 확률 $p$로 탈출한다고 가정한다. 이 연구에서는 구조의 탈출 특성과 반환 특성을 양방향 산란 분포 함수로 기술하고, 탈출면이 반사로 재분배한 빛에는 이 가정이 성립하지 않음을 광학적 상반성으로 보인다. 균일 휘도의 빛에 대해 두 번째 패스의 탈출 확률은 상반성을 만족하는 어떤 구조에서든 $p - \sigma_p^2/(1-p)$이며, 여기서 $\sigma_p^2$은 단일 패스 탈출 확률의 각도 분산이고, 빛을 섞는 구조는 이 값에 머문다. 반면 산란 부피를 투과하면서 섞인 빛은 $p$로 탈출한다. 그 결과 내부 전반사에 의존하는 면의 효율은 빛을 섞는 위치가, 산란층의 효율은 낮은 탈출 확률이, 마이크로렌즈 배열의 효율은 소자의 왕복 손실이 제한하며, 마이크로렌즈 배열에서 구조가 차지하는 몫은 수 %p에 불과하다. 에텐듀 한계 아래에서 각도 선택적인 면은 첫 패스의 추출을 높이지만 자신이 되돌려 보낸 빛을 내보내지 못하므로, 추출과 혼합을 서로 다른 요소에 맡겨야 하고, 그때의 상한은 Al 음극에서 반구 마이크로렌즈 배열보다 6 %p 높다. 반구와 자유형 마이크로렌즈 배열을 붙인 소자의 측정에서 전체 효율은 거의 같고 방출의 각도 분포만 달랐다.

---

## 1. 서론

유기발광다이오드(OLED)는 면발광이 가능하고 색순도가 높으며 다양한 공정과 폭넓게 호환되어, 디스플레이 시장에 자리 잡았고 조명으로 확장되고 있다 [REF]. 이러한 성공에는 고효율·고색순도 발광체와 같은 재료 차원의 개발이 큰 역할을 했다. 100%에 가까운 내부 양자 효율이 보고되었고, 최근에는 수평 배향률이 100%에 가까운 발광층도 구현되었다 [REF]. 여기에 마이크로캐비티에 기반한 정교한 광학 설계가 더해져 외부 양자 효율(EQE)이 40%를 넘는 평면 OLED가 구현되었다 [REF]. 그러나 내부 양자 효율과 수평 배향률이 모두 100%에 가까워졌는데도 광추출 효율은 이 수준에 크게 못 미친다. 생성된 빛의 상당 부분이 도파 모드와 표면 플라스몬 모드, 전극 흡수, 기판과 공기 사이 계면의 내부 전반사로 손실되기 때문이다 [1,2].

이를 해결하기 위해 다양한 광추출 기법이 제시되었다. 마이크로렌즈 배열(MLA), 산란층, 주름 구조, 텍스처 필름이 대표적이며 [3–7], 이를 통해 평면 소자보다 높은 효율이 구현되었다. 거시적인 반구 렌즈는 기판 손실의 대부분을 없애 그보다 높은 효율을 주지만 [REF], OLED의 면발광이라는 장점과 맞지 않고 크기 때문에 디스플레이나 조명에 쓰기 어렵다. 기판에 붙이는 평면형 구조로 보고된 EQE는 대체로 50%와 60% 사이에 머문다 [8,9]. 통계 광선광학에 따르면 기판 속의 빛이 공기로 추출되는 효율은 탈출 확률과 소자의 왕복 손실이 정한다 [10–12]. 완전히 무작위화된 빛에 대해 기판→공기 추출 효율은 $\eta_{\mathrm{sta}} = p/[p+(1-p)A']$이며, 여기서 $p$는 균일 휘도 빛의 탈출 확률, $A'$은 왕복 손실이고, 최근 연구도 왕복 손실이 효율의 상한을 정한다는 점을 지적했다 [13]. 그러나 이 식은 빛이 매 패스마다 완전히 섞인다고 가정한다. 실제 구조는 그렇지 않아서, 추출되지 않은 빛의 대부분을 들어온 각도 근처로 되돌려 보내는 구조도 있고, 빛을 섞는 구조도 섞인 빛을 모든 각도에 고르게 퍼뜨리지는 못한다. 소자의 왕복 손실은 전달 행렬법으로 예측하거나 투과율과 반사율 측정으로 구할 수 있다. 반면 구조 쪽에서는 개별 구조의 재분배 특성이 광선추적으로 계산되어 왔지만 [14–17], 각도 혼합이 탈출 확률을 어떻게 바꾸는지, 그리고 한 구조 안에서 탈출 확률과 혼합이 서로 어떻게 묶여 있는지는 잘 알려지지 않았다. 예를 들어 산란층은 빛을 잘 섞지만 후방 산란 때문에 탈출 확률이 낮고, MLA는 탈출 확률이 높지만 빛을 거의 섞지 않는다. 그래서 주어진 구조의 효율이 탈출 확률, 혼합의 부족, 소자 손실 중 무엇에 의해 제한되는지 구분하기 어려웠고, 빛을 더 빨리 섞는 설계 [18]가 실제로 이득이 되는지도 알기 어려웠다.

이 연구에서는 OLED 광추출 구조의 탈출 특성을 하나의 행렬 표현과 소수의 파라미터로 기술한다. 평면 계면, MLA, 산란층, 물결면을 포함한 모든 구조는 같은 표현 안에서 탈출 확률 $p$, 그 각도 분산 $\sigma_p^2$, 혼합수로 기술되며, 구조 종류에 따라 이 값들이 뚜렷하게 갈린다. 광학적 상반성에 따르면 탈출면이 반사로 섞은 빛의 탈출 확률은 $p - \sigma_p^2/(1-p)$로 줄어드는 반면, 부피에서 섞이는 빛에는 이런 감소가 없고, 소자에서 섞이는 빛은 소자 반사율이 탈출 확률과 상관되어 있을 때만 감소를 겪는다. 그 결과 MLA에서는 어떤 혼합도 효율을 수 %p 넘게 바꾸지 못하는 반면, 내부 전반사에 의존하는 면에서는 섞는 위치가 결정적이다. 이 관계식으로 주어진 구조의 효율을 제한하는 요인을 구분할 수 있고, 더 빨리 섞는 설계의 이득을 구조의 탈출 확률 분포로 미리 판단할 수 있으며, 수동 구조가 도달할 수 있는 상한을 왕복 손실의 함수로 제시할 수 있다. 세 가지 소자 적층에서 38개 구조를 평가하고, 반구 MLA와 자유형 MLA를 붙인 두 가지 발광체의 소자를 측정하여 렌즈 형상이 전체 효율이 아니라 방출의 각도 분포를 바꾼다는 것을 확인한다.

---

## 2. 이론과 방법

### 2.1 각도 분해 모델과 상반성

그림 1(a)는 모델을 보여주며, 표기는 참고문헌 [13]을 따르고 기호는 표 1에 정리했다. 기판 속의 빛은 행벡터 $P_{\mathrm{sub}}(\theta)$로 기술한다. 이는 발광체가 극각 $\theta$의 1° 구간마다 결합시키는 파워이며, 방위각과 편광에 대해 더하고 합이 1이 되도록 규격화한다. 구조는 광선추적으로 구해 방위각에 대해 평균한 양방향 산란 분포 함수(BSDF)로 기술한다. 투과 부분 $B_T(\theta_i)$는 $\theta_i$로 입사한 빛이 한 번의 패스에서 공기로 탈출할 확률이고, 반사 부분 $B_R(\theta_i,\theta_r)$는 이 빛이 $\theta_r$로 되돌아올 확률이다. 구조는 흡수가 없으므로 $B_T(\theta_i) + \sum_{\theta_r} B_R(\theta_i,\theta_r) = 1$이다. 소자는 되돌아온 빛을 각도 분해 반사율 $R_{\mathrm{LED}}(\theta)$로 반사하고, 따로 언급하지 않으면 각도를 유지한다. $P_{\mathrm{sub}}^{(k)}$가 $k$번째 패스에서 구조에 입사하는 빛이고 첫 패스가 $k = 0$이면

$$
P_{\mathrm{sub}}^{(k+1)}(\theta_r) = R_{\mathrm{LED}}(\theta_r)\sum_{\theta_i} P_{\mathrm{sub}}^{(k)}(\theta_i)\,B_R(\theta_i,\theta_r), \qquad \eta_{\mathrm{sta}} = \sum_{k\ge 0} P_{\mathrm{sub}}^{(k)} B_T^{\mathsf T} = P_{\mathrm{sub}}\left(I - B_R R\right)^{-1} B_T^{\mathsf T} \tag{1}
$$

이고, $\eta_{\mathrm{sta}}$는 기판→공기 추출 효율, $R = \mathrm{diag}[R_{\mathrm{LED}}(\theta)]$이다. $k$번째 패스의 탈출 확률은 $p_k = P_{\mathrm{sub}}^{(k)} B_T^{\mathsf T}/\sum_\theta P_{\mathrm{sub}}^{(k)}(\theta)$이다.

기판 속에서 휘도가 균일한 빛의 각도 분포는 $g(\theta) \propto \cos\theta\sin\theta$이며 합이 1이 되도록 규격화한다. 이는 각 각도 구간의 에텐듀이기도 하다. 완전 무작위화 모델의 탈출 확률과 왕복 손실은 이 분포에 대한 평균 $p = \sum_\theta g\,B_T$와 $A' = 1-\sum_\theta g\,R_{\mathrm{LED}}$이다.

각도 재분배를 탈출과 분리하기 위해 반사 부분을

$$
M(\theta_i,\theta_r) = \frac{B_R(\theta_i,\theta_r)}{1-B_T(\theta_i)} \tag{2}
$$

로 규격화하며, 이는 입사각마다 반사된 빛의 각도 분포이다. 수동 상반 구조는 에텐듀에 대한 상세균형

$$
g(\theta_i)\,B_R(\theta_i,\theta_r) = g(\theta_r)\,B_R(\theta_r,\theta_i) \tag{3}
$$

을 만족한다 [19,20]. $M$의 각 행의 합은 1이므로 $M$은 마르코프 연쇄의 전이 행렬과 같은 형태이고 [21], 식 (3) 때문에 고유값은 실수이다. 절댓값이 두 번째로 큰 고유값 $\lambda_2$는 각도 분포가 정상 분포로 이완되는 속도를 정하며, 이를 패스 수로 나타낸

$$
N_{\mathrm{mix}} = \frac{1}{1-|\lambda_2|} \tag{4}
$$

를 각도 혼합수라 부른다. 이는 복사 전달의 수송 인자에 대응하는 패스당 양이다 [22]. 산란 매질의 비대칭 파라미터는 부피 안에서 일어나는 산란 한 번을 기술하는 반면, $N_{\mathrm{mix}}$는 탈출면을 포함한 구조 전체를 한 번 지나는 패스를 기술한다. 그림 1(b)–1(d)는 세 구조의 $M$을 보여주며, 평면 계면은 모든 각도를 유지하므로 $N_{\mathrm{mix}} = \infty$이고 램버시안 산란체는 $N_{\mathrm{mix}} = 1$이다. $B_R$의 가장 큰 고유값은 여러 번 순환한 빛을 기술한다. 이 빛은 패스 한 번당 $p_\infty = 1-\rho(B_R)$의 확률로 탈출하며, $\rho$는 스펙트럼 반경이다 [23,24]. 후기 패스 탈출비를 $\xi = p_\infty/\tilde p$로 정의하며, 여기서 $\tilde p$는 균일 휘도 빛에 대한 같은 확률이다. 이 비는 오래 살아남은 빛이 램버시안 빛만큼 쉽게 탈출하면 1이고, 탈출하지도 섞이지도 않는 각도가 있으면 0에 가까워진다. 스펙트럼 양은 Supplement 1의 노트 S1에 설명한 대로 85° 미만의 각도에서 계산한다.

**표 1.** 모델에 쓰는 기호

| 기호 | 정의 |
|---|---|
| $P_{\mathrm{sub}}(\theta)$, $P_{\mathrm{sub}}^{(k)}(\theta)$ | 첫 패스와 $k$번째 패스에서 기판 속 빛의 각도별 파워 분포 |
| $B_T(\theta_i)$ | BSDF의 투과 부분, 즉 $\theta_i$에서 한 번의 패스로 탈출할 확률 |
| $B_R(\theta_i,\theta_r)$ | BSDF의 반사 부분 |
| $M(\theta_i,\theta_r)$ | 입사각마다 규격화한 반사 부분, 식 (2) |
| $R_{\mathrm{LED}}(\theta)$, $A'$ | 기판 쪽에서 입사하는 빛에 대한 소자 반사율과 왕복 손실 |
| $g(\theta)$ | 균일 휘도 빛의 각도 분포, $\propto\cos\theta\sin\theta$ |
| $p$, $\sigma_p^2$ | $g(\theta)$에 대한 $B_T(\theta)$의 평균과 분산 |
| $p_k$ | $k$번째 패스의 탈출 확률($p_0$은 첫 패스) |
| $p_{\mathrm{mix}}$, $p_D$ | 탈출면에서 완전히 섞인 빛과 소자에서 완전히 섞인 빛의 탈출 확률 |
| $\lambda_2$, $N_{\mathrm{mix}}$ | $M$의 두 번째 고유값과 각도 혼합수 |
| $\xi$ | 후기 패스 탈출비 |
| $\eta_{\mathrm{sta}}$, $\eta_{\mathrm{mix}}$ | 기판→공기 추출 효율과, 탈출면에서 완전히 섞을 때의 값 |

**그림 1.** 구조의 BSDF로 기술한 다중 패스 추출. (a) 모델의 개략도. (b)–(d) (b) 평면 계면, (c) 반구 MLA, (d) 산란층의 규격화한 반사 부분 $M$. (e) $k$번째 패스에서 반구 MLA에 입사하는 빛의 각도 분포. (f) $k$번째 패스의 탈출 확률을 $p$로 나눈 값. 빈 기호는 $p_{\mathrm{mix}}/p$, 점선은 완전 무작위화 모델이다. *(`fig1_mixing_concept.png`)*

### 2.2 축약 모델과 탈출면에서의 완전 혼합

축약 모델은 구조의 $B_T(\theta)$를 유지하고 $M$을 파라미터가 하나인 족으로 바꾼다. 되돌아온 빛 중 $1-m$은 각도를 유지하고, $m$은 고정된 분포 $q$로 다음과 같이 퍼진다.

$$
M(\theta_i,\theta_r) = (1-m)\,\delta_{ir} + m\,q(\theta_r). \tag{5}
$$

식 (3)은 $q \propto g\,(1-B_T)$일 때만 성립하며, 이때 어떤 각도로 퍼지는 빛은 그 각도가 되돌려 보내는 빛에 비례한다. 같은 형태가 상반적인 반사율 모델에 나오는 반면 [25], 기존의 다중 패스 추출 모델은 되돌아온 빛을 등방으로 퍼뜨리며 [11,15], 이는 $B_T$가 각도에 따라 다르면 식 (3)을 어긴다. 식 (5)의 행렬은 고유값 1과 $1-m$을 가지므로 $m = 1-\lambda_2$로 둔다.

$m = 1$이면 구조는 되돌아온 빛을 완전히 섞고, 이 빛은 다음 패스에서

$$
p_{\mathrm{mix}} = \sum_\theta q\,B_T = p - \frac{\sigma_p^2}{1-p}, \qquad \sigma_p^2 = \sum_\theta g\,(B_T - p)^2 \tag{6}
$$

의 확률로 탈출하며, 다중 패스 급수는 닫힌 형태

$$
\eta_{\mathrm{mix}} = P_{\mathrm{sub}} B_T^{\mathsf T} + \frac{\left(u\,B_T^{\mathsf T}\right)\left[P_{\mathrm{sub}}\,(1-B_T)^{\mathsf T}\right]}{1-u\,(1-B_T)^{\mathsf T}}, \qquad u(\theta) = q(\theta)\,R_{\mathrm{LED}}(\theta) \tag{7}
$$

를 가진다. 식 (7)은 $B_T(\theta)$가 상수일 때만 완전 무작위화 모델과 같다. 완전 무작위화 모델은 섞인 빛에 확률 $p$를 주므로 혼합의 이득을 과대평가한다. 식 (7)은 계수 1의 상반 혼합에 대한 기준값이며 상한은 아니라는 점에 유의해야 한다.

$p$와 $\sigma_p^2$은 구조만의 성질이다. 이 값들은 균일 휘도의 빛에 대해 정의한 것이며, 실제 소자에서 첫 패스의 탈출 확률 $p_0$은 캐비티가 내보내는 각도 분포에도 좌우되어 $p$보다 클 수도 작을 수도 있다. 또한 식 (6)은 빛을 섞는 구조에만 해당하지 않는다. 입사하는 빛이 균일 휘도이고 소자 반사율이 각도에 무관하면, 식 (3)에서 $\sum_{\theta_i} g(\theta_i)\,B_R(\theta_i,\theta_r) = g(\theta_r)\,[1-B_T(\theta_r)]$이므로, 첫 패스에서 되돌아온 빛은 상반성을 만족하는 무흡수 구조라면 어떤 것이든 $g\,(1-B_T)$에 비례하여 분포한다. 따라서 두 번째 패스의 탈출 확률은 구조가 빛을 섞든 각도를 유지하든 정확히 $p_{\mathrm{mix}}$이다. 빛을 섞는 구조는 이 값에 머물고, 섞지 않는 구조는 이후 패스에서 그보다 더 내려간다. 분산 항에는 간단한 뜻이 있다. 상반성에 따르면 $B_T(\theta)$는 공기 쪽에서 들어온 확산광이 기판 속 각도 $\theta$를 채우는 정도이기도 하므로, $\sigma_p^2$은 구조가 기판의 에텐듀를 얼마나 고르지 않게 채우는지를 나타낸다. 이 항은 임계 원뿔 안에서는 투과시키고 밖에서는 모두 반사하는 굴절면에서 크며, 평면 계면은 $p$ = 0.40이지만 $p_{\mathrm{mix}}$ = 0.06이다.

### 2.3 투과에 의한 혼합과 소자에서의 혼합

식 (6)의 감소는 탈출면 자신이 빛을 섞기 때문에 생긴다. 상반성은 반사에 의한 재분배에 반사 요소의 반환 확률을 가중치로 주며, 여기서는 그것이 $1-B_T$이다. 표 2에 정리한 것처럼 다른 곳에서 섞으면 가중치가 달라진다. 반사가 없는 무손실 층이 투과로 빛을 섞으면, 빛은 패스마다 $g$에 비례하여 퍼진다. 그러면 섞인 빛은 $p$의 확률로 탈출하고, 굴절률이 정합된 기판 안에서 층의 위치와 무관하게 완전 무작위화 모델이 정확히 재현된다.

소자도 반사로 빛을 섞을 수 있으며, 확산 반사 전극이 그 예이다. 이 경우 소자 반사는 행의 합이 $R_{\mathrm{LED}}(\theta_i)$이고 식 (3)을 만족하는 행렬 $D(\theta_i,\theta_r)$가 된다. 두 조건을 만족하는 계수 1 행렬은

$$
D(\theta_i,\theta_r) = \frac{R_{\mathrm{LED}}(\theta_i)\,R_{\mathrm{LED}}(\theta_r)\,g(\theta_r)}{1-A'} \tag{8}
$$

이다. 이 행렬은 빛을 $g\,R_{\mathrm{LED}}$에 비례하여 퍼뜨리고, 섞인 빛은 다음 패스에서

$$
p_D = \frac{\sum_\theta g\,R_{\mathrm{LED}}\,B_T}{1-A'} = p + \frac{\mathrm{Cov}_g(R_{\mathrm{LED}},B_T)}{1-A'} \tag{9}
$$

의 확률로 탈출한다. 공분산은 $g(\theta)$에 대한 것이다. 분산 항은 나타나지 않으며, $R_{\mathrm{LED}}$가 각도에 무관하면 $p_D = p$이다. 그러나 강한 마이크로캐비티처럼 소자가 탈출 원뿔 안에서 가장 강하게 흡수하면 공분산이 음이 되어 소자에서의 혼합도 감소를 겪는다(노트 S4).

**표 2.** 혼합 위치 세 가지에서 완전히 섞인 빛의 탈출 확률과, 그에 따른 평면 계면의 $\eta_{\mathrm{sta}}$(Al 소자, 550 nm)

| 빛을 섞는 위치 | 빛이 퍼지는 비례 | 섞인 빛의 탈출 확률 | 평면 계면의 $\eta_{\mathrm{sta}}$ |
|---|---|---|---|
| 탈출면, 반사 | $g\,(1-B_T)$ | $p - \sigma_p^2/(1-p)$ | 0.488 |
| 무손실 부피, 투과 | $g$ | $p$ | 0.798 |
| 소자, 반사 | $g\,R_{\mathrm{LED}}$ | $p + \mathrm{Cov}_g(R_{\mathrm{LED}},B_T)/(1-A')$ | 0.770 |

### 2.4 광학 시뮬레이션

쌍극자 발광과 적층 반사율은 복굴절 층으로 확장한 Chance–Prock–Silbey 모델과 전달 행렬법으로 계산했고, 측정한 광학 상수를 쓰며 기판은 비간섭으로 다루었다 [26–28]. 기준 적층은 유리 위에 만든 Al 음극의 녹색 인광 하부 발광 OLED이다. 두 번째 적층은 Al을 Ag로 바꾼 것이고, 저손실 적층은 참고문헌 [13]을 따랐으며, 세 적층과 각각의 왕복 손실은 표 S1에 있다. 결과는 550 nm에서 제시하거나 가시광 영역에 걸쳐 발광 스펙트럼으로 가중한다.

라이브러리는 기판과 굴절률이 정합된 38개 구조로 이루어진다. 평면 계면 하나, 흡수 없는 Henyey–Greenstein(HG) 산란층 6종 [29], 반구 또는 자유형 렌즈의 육각 MLA 9종, 렌즈마다 프로파일, 높이, 또는 위치를 따로 준 무작위 MLA 17종, 가우스 물결면 5종이다(노트 S2). MLA와 텍스처의 BSDF는 높이장 몬테카를로 광선추적기로 구했고, 반구 MLA의 탈출 확률은 LightTools 결과와 일치했다. 반지름 10 µm의 렌즈에는 광선광학이 적합하다 [30]. HG 산란층은 몬테카를로로 추적하고 평면 출사면과 adding method로 결합했다 [31]. 각도 분해능, 광선 수, 추적한 행렬의 잔여 비대칭, 편광을 다루는 방식은 결론에 영향을 주지 않았다(노트 S1).

### 2.5 소자 제작과 측정

화소가 반지름 1 mm의 원인 주황과 녹색 하부 발광 OLED를 두께 0.7 mm의 유리 기판에 제작했다. 주황 적층은 ITO (150 nm) / TAPC (50 nm) / TCTA (10 nm) / TCTA:B3PyMPM:Ir(dmppy-ph)$_2$tmd (25 nm) / B3PyMPM (45 nm) / LiF (1 nm) / Al (100 nm)이고, 녹색 소자는 같은 호스트에 Ir(ppy)$_2$acac를 썼다. MLA 소자에는 같은 두께의 두 번째 유리를 굴절률 정합 오일로 붙였다. 이 유리에는 화소 중심의 3 × 3 mm 패치에 반구 또는 자유형 렌즈의 육각 배열이 있으며, 기판 측면은 검게 칠했다.

각도별 세기 $I(\theta)$와 EQE는 참고문헌 [8]의 방법으로 측정했다. 전체 EQE는 램버시안 발광체의 정면 EQE에 각도 인자 $F = 2\int_0^{\pi/2}[I(\theta)/I(0)]\sin\theta\,d\theta$를 곱한 값이다.

2.1절의 모델은 가로 방향으로 무한한 구조를 가정하지만, 제작 소자의 MLA 패치와 기판은 유한하다. 그래서 이 소자들에 대해서만 MLA의 방위각을 구분한 BSDF를 써서 실제 소자 배치 위에서 몬테카를로 광선추적을 했다(노트 S6). 캐비티는 bare 소자에서 보정했고, 그다음 MLA 소자의 각도 분포는 추가 파라미터 없이 계산했다.

---

## 3. 결과와 논의

### 3.1 반사 혼합과 투과 혼합

그림 1(e)는 Al 소자 550 nm에서 연이은 패스마다 반구 MLA에 입사하는 빛의 각도 분포를 보여준다. 첫 패스에서는 빛의 28%가 60° 밖에 있지만 열 번 되돌아온 뒤에는 이 비율이 83%로 늘고, 그림 1(f)에서 보듯이 패스당 탈출 확률은 $p$의 3분의 1로 떨어진다. 이 값은 전체 각도 범위에서 구한 이 구조의 후기 패스 탈출비 $\xi$ = 0.31과 일치한다(노트 S1). 즉 왕복을 거듭함에 따라 빛은 점점 탈출이 불리한 곳에 모이게 된다. 한두 번의 패스로 섞는 구조도 $p$로 돌아가지 않으며, HG 산란층과 가파른 물결면은 식 (6)이 예측한 대로 각자의 $p_{\mathrm{mix}}$에 머물렀다. 평면 계면에서 $k = 1$에 남아 있는 탈출은 첫 패스에서 임계 원뿔 안의 빛이 Fresnel 반사된 것에서만 나오며, 그 뒤에는 탈출 확률이 빠르게 0에 가까워진다.

그림 2(a)는 모든 구조의 $p_{\mathrm{mix}}$를 $p$와 비교한다. 그림에서 볼 수 있듯이 $p_{\mathrm{mix}}$는 항상 $p$ 이하의 값을 가진다. 균일 휘도의 빛을 넣으면 38개 구조 모두에서 두 번째 패스의 탈출 확률이 2.2절에서 예상한 대로 $p_{\mathrm{mix}}$와 0.001 이내로 일치했다. MLA는 $p$가 높은 대신 $p_{\mathrm{mix}}$가 $p$보다 조금 낮으며, 산란층은 광학적으로 두꺼울수록 $p$가 낮아지더라도 $p_{\mathrm{mix}}$가 $p$와 거의 같아진다. 반대로 얕은 물결면이나 평면 계면은 낮은 $p_{\mathrm{mix}}$를 가지며, 이는 전반사와 같이 탈출 조건이 입사각에 따라 크게 달라지는 경우에 해당한다. 이 연구의 세 적층에서는 소자 반사율이 $B_T(\theta)$와 거의 상관되어 있지 않아 소자에서의 혼합이 이 감소를 피하며, 결과적으로 그림 2(b)에서 보듯이 탈출면 혼합에 대한 소자 혼합의 우위는 $p - p_{\mathrm{mix}}$와 함께 커진다. 즉 $B_T(\theta)$가 $\theta$에 크게 의존하여 $\sigma_p$가 클수록 소자에서 빛을 다시 섞는 이익이 커진다.

그림 2(c)는 각 구조가 자신의 $B_T(\theta)$를 유지한 채 반사하는 과정에서 빛을 완전히 섞을 때의 이득을 보여준다. 평면이 아닌 37개 구조에서 식 (7)은 Al 소자 550 nm에서 $\eta_{\mathrm{sta}}$를 2 %p 미만으로 바꾸었고, 스펙트럼 가중을 한 변화도 세 소자 모두에서 약 2 %p에 머물렀다. 반면 완전 무작위화 모델은 같은 구조에서 최대 19 %p의 이득을 예측한다(표 3). 식 (6)에서 볼 수 있듯이 완전 무작위화 모델은 $\sigma_p$가 큰 평면 계면과 얕은 물결면에서 혼합의 이득을 가장 크게 과대평가하며, MLA와 같이 $\sigma_p$가 작은 구조에서는 과대평가가 1에서 3 %p에 그친다. 한편 반사 혼합은 처음 기판에 전달된 빛이 구조를 잘 투과하지 못하는 각도에 집중되어 있을 때 추출 효율을 높일 수 있다. 예를 들어 500 nm에서는 반구 MLA의 첫 패스 탈출 확률이 $p$보다 훨씬 낮은데, 이때 완전 혼합은 $\eta_{\mathrm{sta}}$를 6 %p 이상 높이며, 무작위 MLA와 물결면이 이 이득의 대부분을 실현한다(노트 S4).

그림 2(d)는 평면 출사면 아래에 둔 산란층의 비대칭 파라미터 $g_{\mathrm{HG}}$와 축소 광학 두께 $\tau^*$에 따른 $\eta_{\mathrm{sta}}$를 나타낸다. 그림에서 볼 수 있듯이 최적 조건의 전방 산란층은 Al 소자에서 평면 계면과 이상적 투과 혼합 값 사이 차이의 90% 이상을 회복했으며, 다른 두 소자에서도 마찬가지였다(노트 S4). 하지만 산란층이 더 두꺼워지면 OLED 쪽으로 더 많은 빛을 반사하므로 이 이점을 잃는다. 이처럼 평면 계면 아래의 산란층은 투과 혼합을 통해 추출 효율을 높이지만, 반구 MLA 아래에 둔 얇은 전방 산란층은 이득을 주지 않았고, 더 두꺼운 산란층은 오히려 $\eta_{\mathrm{sta}}$를 낮추었다(노트 S4).

이러한 구분은 OLED에만 해당하지 않는다. 그림 2(e)는 내부 등방 광원과 각도에 무관한 후면 반사율을 가진 슬랩의 광추출 효율을 보여준다. 굴절률 1.5에서 평면 출사면이 반사로 빛을 완전히 섞을 때 얻는 향상은 후면 반사체에서 섞을 때 얻는 향상의 절반에 못 미쳤다. 이 경우 후면 반사체에서의 혼합은 투과 혼합과 원리적으로 같으며, 이러한 순서는 굴절률 3.5까지 유지된다. 또한 반구 MLA나 가파른 물결면과 같은 출사면은 $\sigma_p^2$이 작아서 혼합 없이도 완전 무작위화 결과에 가깝다. 이러한 경향은 태양전지와 같은 광 포획에서도 똑같이 나타나서, 전면이 반사하는 빛만 섞는 경우는 램버시안 후면 반사체보다 경로가 길어진 적이 없었다(노트 S4).

**표 3.** 구조 종류별 구조 자체의 완전 반사 혼합에 의한 이득과, 완전 무작위화 모델이 실제 $\eta_{\mathrm{sta}}$를 넘는 양(Al 소자, 550 nm)

| 구조 종류(개수) | $\eta_{\mathrm{sta}}$ | 완전 반사 혼합 (%p) | 완전 무작위화 모델 (%p) |
|---|---|---|---|
| 평면 계면 (1) | 0.384 | +10.4 | +41.4 |
| 물결면, rms 기울기 ≤ 0.4 (2) | 0.608–0.719 | −0.4에서 +1.8 | +8.8에서 +19.3 |
| 물결면, rms 기울기 ≥ 0.7 (3) | 0.773–0.801 | 0.0에서 +0.1 | +1.6에서 +3.8 |
| HG 산란층 (6) | 0.579–0.749 | 0.0에서 +1.2 | +0.3에서 +11.1 |
| 반구 MLA (5) | 0.783–0.793 | +1.3에서 +1.7 | +2.1에서 +3.2 |
| 자유형 MLA (4) | 0.771–0.789 | +0.1에서 +1.5 | +2.5에서 +4.4 |
| 무작위 MLA (17) | 0.785–0.799 | +0.4에서 +1.3 | +1.4에서 +3.2 |

**그림 2.** 빛을 섞는 위치에 따른 광추출 효율. (a) 모든 구조의 $p_{\mathrm{mix}}$ 대 $p$. (b) 소자에서의 완전 혼합과 탈출면에서의 완전 혼합 사이의 $\eta_{\mathrm{sta}}$ 차이. (c) 구조 자체의 완전 혼합에 의한 $\eta_{\mathrm{sta}}$ 이득(채운 기호)과 완전 무작위화 모델의 이득(빈 기호). (d) 평면 출사면 아래 HG 산란층의 $\eta_{\mathrm{sta}}$이며, $g_{\mathrm{HG}}$는 비대칭 파라미터이다. (e) 후면 반사체가 있는 슬랩의 광추출 효율 대 굴절률. (a)–(d)는 Al 소자 550 nm에 대한 것이다. *(`fig2_complete_mixing.png`)*

### 3.2 축약 모델과 구조 지도

그림 3(a)는 550 nm에서 38개 구조와 세 소자에 대해 축약 모델을 식 (1)의 전체 급수와 비교한다. $m = 1-\lambda_2$와 상반적 퍼짐을 쓰면 평균 절대 오차는 0.29 %p, 최대 오차는 3.0 %p였다. 그림 3(b)는 이 오차를 구조 종류별로 나눈 것이다. 무작위 MLA, 반구 MLA, 산란층에서는 평균 오차가 0.3 %p 이하이고, 오차가 가장 큰 물결면과 자유형 MLA에서도 평균 약 0.6 %p에 그친다. 500 nm와 600 nm를 포함해도 결과는 같았다(노트 S3). 반면 되돌아온 빛을 등방으로 퍼뜨리면 오차가 최대 약 10 %p로 커지므로, 상반성을 만족하는 퍼짐이 필요하다. 전체 급수도 같은 행렬을 쓰므로 축약 모델이 계산을 줄여 주지는 않으며, 축약 모델의 목적은 구조를 $B_T(\theta)$와 혼합수 하나로 기술하는 것이다. 또한 BSDF를 방위각 평균하지 않은 다중 패스 광선추적은 전체 급수와 일치했다(노트 S3).

이처럼 대부분의 구조에서 축약 모델은 BSDF에 기반한 전체 급수와 일치했지만, 일부 구조에서는 추출 특성을 기술하지 못한다. 그림 3(c)는 모델을 확정한 뒤 고른 21개 추가 구조에서의 오차를 라이브러리 구조와 함께 보여준다. 먼저, 축약 모델은 $M$이 가약일 때, 즉 일부 각도의 빛이 반사 뒤에도 그 각도들 안에만 머물 때 실패한다. 옆면 각도가 45°인 원뿔, 피라미드, 프리즘이 이 경우이며, 수직에 가까운 빛이 역반사되어 갇히고 오차는 약 20 %p였다. 이 실패는 $M$만 보고 미리 알 수 있어서, 피라미드와 프리즘에서는 급수를 계산하기 전에 예측했다. 다음으로, 축약 모델은 되돌아온 빛의 일부가 각도를 유지하고 나머지는 모든 각도로 고르게 퍼진다고 가정한다. 평평한 면으로 이루어진 구조는 빛을 몇 개의 정해진 방향으로만 꺾으므로 이 가정에서 벗어나며, 가약이 아니더라도 오차가 수 %p에서 옆면 각도 60°의 원뿔의 14 %p까지 커졌다(노트 S3). 한편 가약은 옆면 각도가 정확히 45°일 때만 나타났고, 40°와 50°에서는 나타나지 않았다. 식 (1)의 전체 급수는 이 모든 구조에서 정확하다.

그림 4(a)는 구조들을 $(p, N_{\mathrm{mix}})$ 평면에 나타낸 것이며, 구조 종류마다 서로 다른 영역을 차지한다. MLA는 탈출 확률이 가장 높지만 섞는 데 여러 번의 패스가 필요한 반면, HG 산란층은 약 두 번의 패스 안에 섞지만 탈출 확률이 낮다. 예를 들어 MLA의 렌즈 프로파일을 무작위화하면 그림 4(b)에서 보듯이 $p$를 낮추지 않고 $N_{\mathrm{mix}}$가 7에서 2로 줄었고, 그에 따라 그림 4(c)에서 보듯이 $\xi$가 올랐다. 그러나 550 nm에서 $\eta_{\mathrm{sta}}$는 1 %p 미만으로 변했다. 두 효과를 축약 모델로 나누어 보면, Al 소자에서 혼합이 빨라져 얻는 이득은 약 1 %p인 반면, 무작위화로 $B_T(\theta)$의 각도 편차가 커지면서 약 2 %p를 잃기 때문이다(노트 S4). 첫 패스 분포가 구조와 어긋나는 500 nm에서는 혼합의 이득이 더 커서 $\eta_{\mathrm{sta}}$가 약 3 %p 올랐다. 따라서 효율은 주로 $p$와 그 각도 편차가 정하며, 그림 4(a)의 거의 수직인 등고선이 이를 보여준다.

그림 4(a)는 MLA의 렌즈 형상 최적화가 작은 이득만 주는 이유도 설명한다. 반구 MLA는 이미 균일 휘도의 에텐듀 한계 $1/n^2$ = 0.439에 가까운 탈출 확률을 가진다. 캐비티의 고르지 않은 방출은 첫 패스에서 최대 0.540까지 허용하지만 [32], 굴절 렌즈는 나가는 방향 하나하나를 넓은 범위의 내부 각도로 채우므로 어느 경우에나 약 0.43을 투과시킨다. 이와 일관되게, 렌즈 형상과 캐비티를 함께 최적화한 별도의 광선추적 계산에서도 자유형 렌즈는 반구를 전체 EQE에서 1.3% 넘는 데 그쳤다(노트 S5). 따라서 상한에 다가가려면 각도 선택적 투과를 가진 표면이 필요하며, 이는 3.4절에서 다룬다.

**그림 3.** 상반적 축약 모델의 정확도. (a) 550 nm에서 38개 구조와 세 소자에 대한 축약 모델의 $\eta_{\mathrm{sta}}$ 대 전체 급수. (b) (a)의 절대 오차를 구조 종류별로 나타낸 것이며, 막대는 평균이다. (c) 세 소자와 세 파장에서의 최대 오차를 라이브러리 구조와 추가 구조(곡면 구조, 면 구조, $M$이 가약인 면 구조)에 대해 나타낸 것이다. *(`fig3_reduced_model.png`)*

**그림 4.** 구조의 탈출 확률과 혼합수. (a) 평면이 아닌 모든 구조의 $p$와 $N_{\mathrm{mix}}$, 그리고 반구 MLA의 $B_T(\theta)$ 형태에 대한 축약 모델의 $\eta_{\mathrm{sta}}$ 등고선(Al 소자, 550 nm). (b) 규격화한 무작위화 파라미터에 대한 $N_{\mathrm{mix}}$. (c) 후기 패스 탈출비 $\xi$ 대 $N_{\mathrm{mix}}$. *(`fig4_structure_map.png`)*

### 3.3 제작 소자

3.2절에서 보았듯이 렌즈 형상을 바꾸어도 탈출 확률이 거의 같으면 총 추출 효율은 거의 변하지 않는다. 이를 반구 MLA와 자유형 MLA를 붙인 소자에서 비교했다(그림 5(a)). 자유형 렌즈는 주황 소자와 녹색 소자에 서로 다른 형상을 썼으며(노트 S6), 광선추적으로 구한 탈출 확률은 세 렌즈 모두 0.42에서 0.43이다. 한편 공기 중으로 나온 빛의 각도 분포는 $p$나 $N_{\mathrm{mix}}$로 정해지지 않으므로, BSDF 전체를 쓰는 소자 배치 광선추적으로 계산했다(2.5절).

휘도 1000 cd/m²에서 측정한 전체 EQE는 반구 MLA와 자유형 MLA에서 거의 같아서, 주황 소자에서 23.6%와 23.3%, 녹색 소자에서 18.0%와 17.8%였다. 반면 각도 분포는 뚜렷하게 달랐다(그림 5(b)–5(d)). 반구 MLA는 방출을 수직 방향으로 모아 각도 인자가 약 0.7이었고, 자유형 MLA는 형상에 따라 0.9에서 1.1이었으며, 광선추적은 이 각도 분포를 재현했다. 즉 렌즈 형상은 추출되는 빛의 양이 아니라 방향을 바꾼다. 따라서 정면 EQE만으로 비교하면 반구 MLA의 효과를 약 1.5배 과대평가하게 되며, 각도 적분 EQE로 비교해야 한다.

다만 이 소자는 MLA 패치(3 mm)가 기판 두께(1.4 mm)에 비해 작아서 되돌아온 빛의 일부만 다시 MLA를 만나므로 [8,17], 가로 방향으로 넓은 구조에 대한 3.1절의 다중 패스 결과를 직접 시험한 것은 아니다.

**그림 5.** 제작 소자와 소자 배치 광선추적. (a) 화소와 MLA 패치가 있는 기판 배치. (b), (c) (b) 주황과 (c) 녹색 소자의 규격화한 각도별 세기이며, 선은 광선추적, 기호는 측정이고, 기울기 보정 뒤 측정 범위를 벗어난 각도는 뺐다. (d) 각도 인자이며, 가로선은 광선추적, 기호는 측정이다. *(`fig5_experiment.png`)*

### 3.4 효율을 제한하는 요인과 수동 구조의 상한

그림 6(a)는 기판 속의 빛 중 추출되지 않는 몫을 세 가지로 나눈 것이다. 빛이 섞이지 않거나 반사로 섞여서 잃는 몫, 탈출 확률이 에텐듀 한계 $1/n^2$에 못 미쳐 잃는 몫, 그리고 $p = 1/n^2$이고 빛이 완전히 섞여도 소자의 왕복 손실 때문에 남는 몫이다. 구조마다 제한 요인이 뚜렷하게 다르다. 평면 계면과 얕은 물결면에서는 첫째 몫이 19에서 41 %p로 가장 크고, 두꺼운 산란층에서는 둘째 몫이 24 %p에 이른다. 반면 MLA에서는 두 몫을 합쳐도 약 3 %p에 그치고, 나머지 18 %p는 소자 손실에서 온다.

따라서 어떤 구조가 적합한지는 소자의 왕복 손실에 달려 있다(그림 6(b)). $A'$이 작으면 빛이 여러 번 되돌아올 수 있으므로 갇히는 빛만 없으면 구조 사이의 차이가 사라지고, 탈출 확률이 0.19인 산란층도 MLA에 가까운 효율을 낸다. $A'$이 커질수록 처음 몇 패스에 많이 내보내는 구조가 유리해져 탈출 확률이 결정적이 된다. 평면 계면은 $A'$과 무관하게 0.4 근처에 머물며, 이는 왕복 손실을 줄이는 것이 빛을 섞는 구조와 함께일 때만 효과가 있음을 보여준다.

그림 6(c)는 탈출 확률이 $1/n^2$을 넘지 못한다는 조건에서 수동 구조가 도달할 수 있는 상한이다. 캐비티가 가장 밝게 내보내는 각도만 투과시키는 각도 선택적인 면은 첫 패스의 추출을 높이지만, $B_T(\theta)$의 분산이 커서 자신이 되돌려 보낸 빛을 내보내지 못한다. 그래서 면이 되돌아온 빛을 스스로 섞어야 한다면, Al 소자에서 최적의 $B_T(\theta)$도 각도에 무관한 투과보다 1 %p 높을 뿐이다. 반면 빛을 부피에서 따로 섞으면 완전히 선택적인 면이 최적이 되어 0.85에 이르며, 이는 반구 MLA보다 6 %p 높다(노트 S5). 즉 각도 선택성과 빛의 재순환은 같은 면에서 양립하지 않으며, 추출과 혼합을 서로 다른 요소에 맡겨야 한다.

이 결과들은 스펙트럼 가중을 해도 유지되고, 굴절률 3.5까지의 출사 매질에서도 같은 순서가 나타난다(노트 S4). 무작위 MLA와 가파른 물결면은 주기 MLA에 대한 효율의 우위가 최대 2 %p이지만, 각도에 따른 색 변화를 줄이므로 여전히 유용하다 [33].

**그림 6.** 효율을 제한하는 요인과 상한. (a) 아홉 구조에 대해 기판 속의 빛을 추출된 몫과 세 가지 손실로 나눈 것(Al 소자, 550 nm). (b) 왕복 손실에 따른 $\eta_{\mathrm{sta}}$이며, 선은 Al 적층의 손실을 같은 비율로 조절하여 계산한 것이고 기호는 실제 세 적층이다. (c) 반구 MLA를 기준으로 한 $\eta_{\mathrm{sta}}$의 상한이며, 각도에 무관한 $B_T = 1/n^2$, 되돌아온 빛을 스스로 섞는 면 중 최적, 각도 선택적인 면에 투과 혼합을 따로 둔 경우이다. *(`fig6_design_limits.png`)*

---

## 4. 결론

이 연구에서는 OLED 기판에 붙이는 추출 구조의 탈출 특성과 반환 특성을 BSDF로 기술하고, 구조가 빛을 되돌려 보낼 때 탈출 확률이 어떻게 달라지는지를 광학적 상반성으로 보였다. 균일 휘도의 빛에 대해 두 번째 패스의 탈출 확률은 상반성을 만족하는 어떤 구조에서든 $p - \sigma_p^2/(1-p)$이다. 반사로 빛을 섞는 구조는 이 값에 머물고, 섞지 않는 구조는 그보다 더 내려가며, 손실 없는 부피를 투과하며 섞인 빛만이 통계 광선광학의 완전 무작위화 모델이 가정하는 대로 $p$로 탈출한다. 그래서 효율을 제한하는 요인이 구조마다 다르다. 내부 전반사에 의존하는 면에서는 빛을 섞는 위치가, 산란층에서는 탈출 확률이, MLA에서는 소자의 왕복 손실이 제한하며, MLA에서 구조가 차지하는 몫은 약 3 %p에 불과하다. 왕복 손실이 작아질수록 구조 사이의 차이는 사라지고, 커질수록 탈출 확률이 결정적이 된다. 에텐듀 한계 아래에서 각도 선택적인 면은 자신이 되돌려 보낸 빛을 내보내지 못하므로 추출과 혼합을 서로 다른 요소에 맡겨야 하며, 그때의 상한은 Al 소자에서 반구 MLA보다 6 %p 높다. 파라미터가 하나인 상반적 모델은 곡면 구조와 무작위 구조에서 전체 계산을 평균 절대 오차 0.30 %p로 재현했고, 렌즈 형상이 다른 제작 소자는 탈출 확률이 거의 같은 구조에서 예상되는 대로 전체 EQE가 거의 같고 각도 분포만 달랐다. 이 분석은 기판과 굴절률이 정합되고 광선광학이 성립할 만큼 큰 수동 외부 구조에 적용된다는 점에 유의해야 한다.

---

## 연구비

[미정]

## 감사의 글

[미정]

## 이해 상충

저자들은 이해 상충이 없음을 밝힌다.

## 데이터 가용성

이 논문의 결과를 뒷받침하는 데이터는 현재 공개되어 있지 않으나 합당한 요청이 있으면 저자에게서 받을 수 있다.

## 보충 문서

보충 내용은 Supplement 1을 참조한다.

---

## 참고문헌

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
