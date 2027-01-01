---
title: "논문 리뷰: DeepONet, 함수를 입력으로 받는 신경망"
description: "DeepONet은 입력 함수를 해로 보내는 규칙을 배운다. 핵심 식을 기호 하나씩 읽고, 아주 작은 DeepONet의 weight를 손으로 정해 보고, 정리가 무엇을 보장하는지 확인한다."
project: paper-reviews
---

**논문.** Lu Lu, Pengzhan Jin, George Em Karniadakis, *DeepONet: Learning nonlinear operators for identifying differential equations based on the universal approximation theorem of operators*, [arXiv:1910.03193](https://arxiv.org/abs/1910.03193). 저널판은 [Nature Machine Intelligence 3, 218–229 (2021)](https://doi.org/10.1038/s42256-021-00302-5)에 있다. 나는 arXiv판을 읽었다.

핵심은 한 문장이다. **DeepONet은 입력 함수와 좌표를 신경망 두 개에 따로 넣고, 두 출력을 곱해서 더해 해를 만든다.**

처음에는 정리를 읽기가 어려웠다. 이 글은 읽으면서 생긴 질문을 순서대로 따라간다.

## 1. 무엇을 배우는가?

$[0, 1]$ 위의 작은 방정식을 하나 보자.

$$
s'(x) = u(x), \qquad s(0) = 0.
$$

$u$는 우리가 정하고, $s$가 해다. $u$가 바뀌면 $s$도 바뀐다.

| 입력 $u(x)$ | 해 $s(y)$ |
|---|---|
| $5$ | $5y$ |
| $2 + 3x$ | $2y + 1.5y^2$ |
| $1 + 4x$ | $y + 2y^2$ |

"$u$를 넣으면 $s$가 나온다"는 이 규칙을 **operator**라 하고 $G$로 쓴다. $G(u)$는 해 전체이고, $G(u)(y)$는 그 해의 점 $y$에서의 값이다. $u = 2 + 3x$, $y = 1$이면 $G(u)(y) = 3.5$다.

보통의 PINN은 이 표의 한 줄을 배운다. $u$가 바뀌면 다시 학습해야 한다. DeepONet은 규칙 $G$를 배운다. 학습이 끝나면 새 $u$는 forward pass 한 번으로 풀린다.

## 2. 식 앞에 나오는 말들

정리는 $K_1$, $K_2$, $V$, $C(K_1)$, Banach space $X$로 시작한다. 하나씩 예를 들면 어렵지 않다.

- **Compact 집합**: $\mathbb{R}^d$에서는 닫혀 있고 유계라는 뜻이다. $[0, 1]$은 compact다. $(0, 1)$은 양 끝점이 빠져 있어서 아니다. $[0, \infty)$는 위로 끝이 없어서 아니다. 꼭 한 덩어리일 필요는 없다. $[0, 1] \cup [2, 3]$과 $\{0, 1, 2\}$도 compact다.
- **$K_1$과 $K_2$**: $u$가 정의된 곳이 $K_1$, 해가 정의된 곳이 $K_2$다. 위의 예에서는 둘 다 $[0, 1]$이다.
- **$C(K_1)$**: $K_1$ 위의 연속함수를 모두 모은 집합이다. 이 집합의 원소 하나는 숫자가 아니라 함수 하나다.
- **$V$**: $C(K_1)$ 안의 compact 집합이다. 입력으로 허용하는 함수들의 모임이다. 예를 들어 $|a| \le 5$, $|b| \le 5$인 직선 $a + bx$를 모두 모은 집합이 있다. $5$도 $2 + 3x$도 여기 들어간다. 함수들의 집합에서는 닫혀 있고 유계인 것만으로는 부족하고, equicontinuous여야 한다 (Arzelà–Ascoli 정리, 논문 부록).
- **$X$**: Banach space, 곧 norm이 있고 극한이 빠져 있지 않은 벡터공간이다. $\mathbb{R}^d$도 그중 하나다. 논문의 실험에서는 $K_1$이 구간이므로 $X$를 $\mathbb{R}$로 읽어도 된다.

## 3. 식

Theorem 1의 내용은 이렇다. 오차 $\varepsilon > 0$을 아무렇게나 고르자. 그러면 아래 식을 만족하는 크기 $n, p, m$과 sensor 위치 $x_j$, weight들이 있다.

$$
\Bigg| G(u)(y) - \sum_{k=1}^{p} \underbrace{\sum_{i=1}^{n} c_i^k\, \sigma\Big(\sum_{j=1}^{m} \xi_{ij}^k\, u(x_j) + \theta_i^k\Big)}_{\text{branch } B_k} \; \underbrace{\sigma(w_k \cdot y + \zeta_k)}_{\text{trunk } T_k} \Bigg| < \varepsilon
$$

이 부등식은 모든 $u \in V$와 모든 $y \in K_2$에서 성립한다.

앞의 $G(u)(y)$는 실제 해이고, 뒤의 합은 신경망의 출력이다. 그러니까 정리가 하는 말은 이것이다. **이런 모양의 신경망은 실제 해에 원하는 만큼 가까워질 수 있다.**

기호는 모두 신경망에서 늘 보던 것들이다.

| 기호 | 뜻 |
|---|---|
| $u(x_j)$ | sensor $j$에서 잰 $u$의 값. 이 숫자 $m$개가 branch의 입력이다 |
| $\xi_{ij}^k,\ \theta_i^k$ | branch $k$의 은닉층 weight와 bias |
| $c_i^k$ | branch $k$의 출력층 weight |
| $w_k,\ \zeta_k$ | trunk의 weight와 bias |
| $\sigma$ | activation function |
| $m,\ n,\ p$ | sensor 개수, 은닉 뉴런 개수, branch·trunk 쌍의 개수 |

그래도 Σ가 눈에 잘 안 들어와서 그림으로 그렸다. 타일 하나가 숫자 하나다. 여기서는 $m = 5$, $n = 4$, $p = 3$이다.

<div class="wide">

![DeepONet 식을 타일로 그린 그림. 1단계: k마다 4×5 weight 행렬에 sensor 값 5개를 곱하고 bias를 더해 은닉층 값 4개를 얻는다. 2단계: weight 4개와 은닉층 값 4개를 곱해서 더해 숫자 B_k 하나를 얻는다. 3단계: weight 3개에 y를 곱하고 bias를 더해 trunk 값 T_k 3개를 얻는다. 4단계: B와 T를 곱해서 더하면 G(u)(y)의 예측이 나온다.](../../assets/posts/paper-reviews/deeponet-tiles-ko.png)

</div>

①과 ②가 branch다. $u$를 숫자 $B_1, B_2, B_3$으로 바꾼다. ③이 trunk다. $y$를 숫자 $T_1, T_2, T_3$으로 바꾼다. ④에서 짝끼리 곱해서 모두 더한다.

## 4. 왜 곱하는가?

가장 궁금했던 부분이다. 두 가지 설명이 도움이 됐다.

**PINN의 출력층에서 weight만 바꿔 끼운 것이다.** PINN의 마지막 층은 $\sum_k W_k\, h_k(y)$다. $h_k(y)$는 마지막 은닉층의 값이고 $W_k$는 weight다. 학습이 끝나면 $W_k$는 고정된 숫자라서 해가 하나만 나온다. DeepONet의 마지막 층은 $\sum_k B_k(u)\, T_k(y)$다. weight 자리에 다른 신경망의 출력이 들어갔다. $u$가 바뀌면 weight가 바뀌고, weight가 바뀌면 해가 바뀐다. 논문도 같은 설명을 한다.

**더하기로는 부족하다.** 두 출력을 더해서 $B(u) + T(y)$로 만들었다고 하자. $u$가 바뀌면 $B(u)$만 바뀌는데, 이 값은 모든 $y$에서 같은 숫자다. 그래서 곡선이 위아래로 움직일 수만 있다. 하지만 $5y$와 $2y + 1.5y^2$는 모양이 다르다. 곱하면 $u$가 곡선의 모양까지 바꿀 수 있다.

세 번째 방법도 있다. $u$와 $y$를 이어 붙여 큰 신경망 하나에 넣는 것이다. 논문은 이것을 baseline으로 쓴다. 결과는 8절에 있다.

## 5. 손으로 만든 DeepONet

학습 없이 $s' = u$를 푸는 DeepONet을 만들어 보자. Sensor는 $x_1 = 0.25$, $x_2 = 0.75$ 두 개, $p = 2$다. weight는 직접 정했다.

$$
\begin{aligned}
B_1 &= u(0.25), & B_2 &= u(0.75) - u(0.25), \\
T_1 &= \text{ReLU}(y), & T_2 &= \text{ReLU}(y - 0.5).
\end{aligned}
$$

이 branch는 $\sigma$가 없는 선형층 하나다. 여기서는 $G$가 $u$에 대해 선형이라서 이걸로 충분하다.

- $u = 2 + 3x$이면 sensor 값이 $2.75$와 $4.25$다. 그래서 $B_1 = 2.75$, $B_2 = 1.5$다. $y = 1$에서 예측은 $2.75 \times 1 + 1.5 \times 0.5 = 3.5$이고, 정답도 $3.5$다.
- $u = 5$이면 sensor 값이 둘 다 $5$다. 그래서 $B_1 = 5$, $B_2 = 0$이다. 예측은 $5y$이고, 정확한 해와 같다.

![위: trunk 곡선 T1 = ReLU(y)와 T2 = ReLU(y - 0.5). 왼쪽 아래: u = 2 + 3x이면 branch가 2.75와 1.5를 내고, 두 곡선을 그만큼 곱해서 더한 예측이 y = 0.5와 y = 1에서 실제 해와 만난다. 오른쪽 아래: u = 5이면 branch가 5와 0을 내고, 예측이 실제 해와 똑같다.](../../assets/posts/paper-reviews/deeponet-byhand-ko.png)

두 경우에 trunk 곡선은 똑같다. 바뀐 것은 숫자 $B_1$, $B_2$ 두 개뿐이다. **Trunk는 basis function을 내고, branch는 그 계수를 낸다.**

$u = 2 + 3x$일 때 가장 큰 오차는 약 $0.094$다. 직선 두 조각으로는 포물선을 그대로 따라갈 수 없기 때문이다. Trunk 곡선을 늘리면 ($p$를 키우면) 오차가 줄어든다. 학습한 DeepONet도 구조는 똑같다. $B_k$와 $T_k$를 사람이 정하지 않고 데이터에서 찾을 뿐이다.

신경망 전체가 Python 몇 줄이다.

```python
import numpy as np

def deeponet(u, y):
    B = np.array([[1, 0], [-1, 1]]) @ u(np.array([0.25, 0.75]))  # branch
    T = np.maximum(y - np.array([0, 0.5]), 0)                    # trunk
    return B @ T

print(deeponet(lambda x: 2 + 3 * x, 1.0))  # 3.5
```

## 6. 정리는 왜 성립하는가?

논문은 Theorem 1을 증명하지 않고 [Chen and Chen (1995)](https://doi.org/10.1109/72.392253)에서 가져온다. 생각의 흐름은 두 단계다.

1. $u$를 하나 고정하자. $G(u)$는 $y$의 연속함수이므로 은닉층 하나짜리 신경망 $\sum_k B_k\, \sigma(w_k \cdot y + \zeta_k)$로 근사할 수 있다. $V$가 compact라서 $V$ 안의 모든 $u$에 같은 $w_k$, $\zeta_k$를 쓸 수 있다. $u$에 따라 달라지는 것은 계수 $B_k$뿐이다.
2. $B_k(u)$는 함수를 받아 숫자 하나를 내고, 이것도 연속이다. 그래서 sensor 값 $u(x_1), \dots, u(x_m)$을 받는 신경망을 하나 더 써서 근사할 수 있다.

2를 1에 넣으면 위의 식이 나온다. 곱하기는 "계수 × basis function"에서 온 것이다.

이 정리에는 한계가 있고, 논문도 그렇게 적었다. 정리는 좋은 weight가 **있다**고만 말한다. 학습으로 그 weight를 찾을 수 있는지, 처음 보는 $u$에도 잘 맞는지는 말하지 않는다.

## 7. 정리에서 DeepONet으로

정리에 나온 신경망은 얕다. 논문은 세 가지를 바꾼다.

- **더 깊은 신경망.** Branch와 trunk에 층을 여러 개 쓸 수 있다.
- **Branch를 하나로.** 정리에는 branch 신경망이 $p$개 따로 있다. 이것을 *stacked* DeepONet이라 부른다. *Unstacked* DeepONet은 출력이 $p$개인 branch 하나를 쓴다. 파라미터가 더 적다.
- **Bias.** Branch에 bias를 넣고, 마지막에 bias $b_0$을 하나 더한다.

**학습 데이터.** 데이터 하나는 $(u, y, G(u)(y))$ 세 개 묶음이다. $u$ 하나를 수치해법으로 풀고, 여러 점 $y$에서 해의 값을 읽는다. 함수 100개에 점을 100개씩 쓰면 데이터가 10,000개다. 그러니까 지도학습이고, loss에 PDE residual은 없다.

지킬 것이 하나 있다. Sensor 위치는 모든 $u$에서 같아야 한다. $y$는 아무 데나 잡아도 된다.

## 8. 논문의 결과

아래 숫자는 논문에서 옮긴 것이다. 실험을 직접 다시 돌리지는 않았다.

| 문제 | 결과 |
|---|---|
| $s' = u$ | Fully connected network는 grid search로 찾은 가장 좋은 것이 test MSE 약 $10^{-4}$다. DeepONet은 generalization error가 훨씬 작아서 test error가 더 작다 |
| $s' = -s^2 + u$ | Unstacked DeepONet의 test error가 stacked보다 작다 |
| 외력 $u(t)$가 있는 진자 | Sensor가 적을 때 MSE가 $4.6^{-m}$처럼 줄어든다. 10개쯤부터는 늘려도 나아지지 않는다. 예측 시간 $T$가 길어지면 MSE가 $8^T$처럼 커진다 |
| Diffusion–reaction PDE | 입력 함수 100개에 점 1000개씩으로 test MSE가 약 $10^{-5}$다 |

나에게는 첫 줄이 핵심이다. $u$와 $y$를 이어 붙인 신경망도 $G$를 배울 수는 있다. 하지만 처음 보는 입력에는 DeepONet이 더 잘 맞는다. 논문은 그 이유를 구조에서 찾는다. $u$와 $y$가 서로 다른 것이라는 사실이 신경망 두 개로 이미 나뉘어 들어 있다는 것이다.

## 9. 한계

- **학습이 끝나면 basis가 고정된다.** 모든 예측은 같은 trunk 곡선 $p$개의 합이다. 해에 가파른 front가 있고 $u$에 따라 그 위치가 움직이면 곡선이 많이 필요하다. [Lanthaler et al. (2022)](https://arxiv.org/abs/2210.01074)가 이 문제를 다룬다.
- **Sensor가 고정된다.** Sensor 위치가 바뀌면 학습한 branch를 쓸 수 없다.
- **풀어 둔 예제가 필요하다.** 수치해법으로 학습 데이터를 먼저 만들어야 한다.

## 요약

- Operator $G$는 함수 $u$를 받아 해를 낸다.
- DeepONet은 $\sum_k B_k(u)\, T_k(y)$를 계산한다. Branch가 계수를, trunk가 basis function을 낸다.
- 정리는 그런 신경망이 있다는 것까지만 말한다. 잘 학습하는 것은 다른 문제다.

다음에 읽을 논문은 Fourier neural operator (FNO)다. 목표는 같지만, 층마다 Fourier 변환으로 정보를 섞는다. [이 글](/blog/2026-11-05-neural-operator-fno/)에서 FNO를 써 봤다.
