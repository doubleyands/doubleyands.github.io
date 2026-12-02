---
title: "PINNs, Problem 12: The Klein–Gordon Equation"
description: "Problem 12 of 30 in my PINN series: a nonlinear wave equation with a cubic term. NTK reaches about 2.1e-4. BRDR is about 8 times worse and RBA about 27 times worse, and the ranges do not overlap. As in the wave problem, RBA and BRDR fit the start and the ends loosely."
pubDate: 2026-12-02
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, Klein-Gordon equation]
---

This is Problem 12 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

This problem is close to the wave equation in [Problem 7](/blog/2026-11-20-pinn-07-wave/). It has the same $u_{tt} - u_{xx}$ part, but it adds a **nonlinear** term $u^3$.

## 1. The problem

The nonlinear Klein–Gordon equation:

$$
u_{tt} - u_{xx} + u^3 = f(x, t),
$$

for $x \in (0, 1)$ and $t \in (0, 1]$. I chose the answer first and made the equation fit it. The exact solution is

$$
u(x, t) = x \cos(5\pi t) + (x t)^3,
$$

and the source $f$ is what you get when you put this $u$ into the left side. The start shape $u(x, 0) = x$, the start speed $u_t(x, 0) = 0$, and the values at the two ends $x = 0$ and $x = 1$ all come from the same exact solution. So I can measure the error on a grid without a numerical solver.

{{fig-solution}}

Why can this be hard for a PINN?

- **It is a wave.** As in Problem 7, the equation has a second derivative in $t$. It needs the start shape and the start speed, and nothing damps an error once it is there.
- **The terms have very different sizes.** In $x \cos(5\pi t)$, the term $u_{tt}$ is as large as $25\pi^2 \approx 247$, while $u$ itself is at most about 1.5. At the first step, the mean squared equation residual is about $10^4$, and the condition ones are 0.03 to 2.5.
- **The cubic term.** $u^3$ makes the equation nonlinear. But here $|u^3| \le 3.5$, which is small next to $u_{tt}$. So I do not expect the nonlinear part to be the main problem, and the results below agree with that.

## 2. What is different from Problem 1

- There are four loss terms: the equation at 8,192 random points in $(0, 1) \times (0, 1)$, the start shape at 256 points on $t = 0$, the start speed at 256 other points on $t = 0$, and the two ends at 256 points (128 on each end). Each seed has its own points.
- The test grid has $101 \times 101$ evenly spaced points in $[0, 1] \times [0, 1]$.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (2.09 ± 0.32)×10⁻⁴ | 1.74×10⁻⁴ – 2.50×10⁻⁴ | 7.3×10⁻³ (2.0×10⁻³ – 1.3×10⁻²) |
| RBA | (5.7 ± 1.7)×10⁻³ | 4.01×10⁻³ – 7.67×10⁻³ | 7.2×10⁻³ (6.7×10⁻³ – 1.3×10⁻²) |
| BRDR | (1.63 ± 0.26)×10⁻³ | 1.32×10⁻³ – 1.90×10⁻³ | 5.2×10⁻³ (2.7×10⁻³ – 1.5×10⁻²) |

All 15 runs finished without problems. **NTK is the best, then BRDR, then RBA, and no two ranges overlap.** The worst NTK seed ($2.5 \times 10^{-4}$) is about 5 times better than the best BRDR seed ($1.3 \times 10^{-3}$). The worst BRDR seed ($1.9 \times 10^{-3}$) is about 2 times better than the best RBA seed ($4.0 \times 10^{-3}$). On average, BRDR is 7.8 times worse than NTK, and RBA is 27 times worse.

The last column is interesting. At the end of Adam, the three methods are close, and their ranges overlap. **The gap opens in the L-BFGS part.** L-BFGS cuts the median error by 33 times for NTK, by 3.1 times for BRDR, and by only 1.4 times for RBA.

## 4. Training

{{fig-training}}

- **NTK** is very fast at the start. Every seed is below error 0.1 by step 200 and below 0.01 between steps 1,400 and 2,300. But then it stops getting better. The smoothed median is lowest near step 9,000 (about $2.6 \times 10^{-3}$) and then moves up and down between about $3 \times 10^{-3}$ and $1 \times 10^{-2}$. I saw the same thing in [Problem 5](/blog/2026-11-16-pinn-05-heat/) and [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/).
- **RBA and BRDR** go down slowly but steadily. They get below 0.01 only after step 6,400 (RBA) or 7,500 (BRDR). At the end of Adam, they are about as good as NTK.
- In the **L-BFGS** part, NTK drops by more than 10 times in the first 100 iterations. RBA and BRDR move much less.

So during Adam, NTK is held back by its own ups and downs, not by a bad balance of the terms. L-BFGS removes the ups and downs, and then the balance matters. The next section shows the balance.

## 5. Why NTK wins: the conditions

Here are the final RMS residuals of each term (range over 5 seeds):

| weighting | equation | start shape | start speed | two ends |
|---|---|---|---|---|
| NTK | 0.019 – 0.022 | 2.4×10⁻⁵ – 5.1×10⁻⁵ | 1.7×10⁻⁴ – 2.8×10⁻⁴ | 4.1×10⁻⁵ – 5.3×10⁻⁵ |
| RBA | 0.015 – 0.017 | 6.9×10⁻⁴ – 1.2×10⁻³ | 1.0×10⁻³ – 1.5×10⁻³ | 1.8×10⁻³ – 3.2×10⁻³ |
| BRDR | 0.0097 – 0.013 | 2.7×10⁻⁴ – 7.9×10⁻⁴ | 9.0×10⁻⁴ – 2.0×10⁻³ | 5.3×10⁻⁴ – 7.0×10⁻⁴ |

This is the same picture as in Problem 7.

- RBA and BRDR have a **smaller** equation residual than NTK: 0.67 to 0.80 times (RBA) and 0.44 to 0.60 times (BRDR) the NTK value of the same seed.
- But their condition residuals are much **larger**. For the same seed, RBA is 15 to 47 times larger at the start shape and 43 to 66 times larger at the two ends. BRDR is 9 to 32 times larger at the start shape and 12 to 17 times larger at the ends. The start speed is 4 to 10 times larger for both.

The weights at the end explain this. Compared with the mean weight of the equation points:

- **NTK** gives the start shape 6,200 to 7,600 times the weight of the equation term, the two ends 5,000 to 6,000 times, and the start speed 450 to 540 times. It sees the gap in size between the terms.
- **RBA** gives the condition points only 1.5 to 2.9 times the mean equation weight.
- **BRDR** gives the start shape 5 to 18 times, the ends 9 to 22 times, and the start speed 1.0 to 2.9 times.

So BRDR puts more weight on the ends than RBA does, and its end residual is about 3 to 5 times smaller than RBA's. This fits the order of the final errors: BRDR is better than RBA. But neither of them comes close to the weights of NTK. As in Problem 7, RBA and BRDR do not look at the size of one term next to the other terms, so they cannot close a gap of this size.

## 6. Where the error is

{{fig-error}}

{{fig-time}}

For seed 0:

- **At $t = 0$**, the error matches the start-shape residual. It is $3.0 \times 10^{-5}$ for NTK (start-shape residual $2.6 \times 10^{-5}$), and $7.7 \times 10^{-4}$ for both RBA ($6.9 \times 10^{-4}$) and BRDR ($7.9 \times 10^{-4}$).
- **NTK** grows slowly with $t$, to $1.1 \times 10^{-4}$ at $t = 1$. At 83% of the test points, its error is below $10^{-4}$.
- **RBA** grows about 5 times from $t = 0$ to $t = 1$, to $4.0 \times 10^{-3}$. Its largest error, $1.6 \times 10^{-2}$, is at the end $x = 0$ at $t = 1$. Its error is also larger near both ends ($x < 0.2$ and $x > 0.8$) than in the middle. This fits its large residual at the ends.
- **BRDR** dips to about $3 \times 10^{-4}$ near $t = 0.08$ and then stays between about $4 \times 10^{-4}$ and $1.2 \times 10^{-3}$. It does not grow much.

So the start error is almost the same for RBA and BRDR, but RBA's error grows over time and BRDR's does not. The difference between them is the ends, where RBA is about 3 to 5 times worse.

The errors here are much smaller than in Problem 7. There, RBA and BRDR stopped at about $4 \times 10^{-2}$ to $7 \times 10^{-2}$. Here they reach $1.3 \times 10^{-3}$ to $7.7 \times 10^{-3}$. One possible reason is the shape of the solution: here it is simple in $x$ (a straight line times a wave in $t$, plus a small cubic part), while the solution in Problem 7 had four bumps in $x$. I did not test this.

The point weights of RBA and BRDR (seed 0) have only a weak pattern. Averaged in five bands in $x$, the equation weight of RBA goes from 0.66 times its mean near $x = 0$ to 1.5 times near $x = 1$, and the one of BRDR goes from 2.1 times near $x = 0$ to 0.64 times near $x = 1$. In five bands in $t$, both stay between 0.91 and 1.22. I could not link these patterns to the error, so I do not show a weight chart.

## 7. Summary

- On the nonlinear Klein–Gordon equation, NTK reaches $(2.09 \pm 0.32) \times 10^{-4}$, BRDR $(1.63 \pm 0.26) \times 10^{-3}$, and RBA $(5.7 \pm 1.7) \times 10^{-3}$. No two ranges overlap.
- At the end of Adam, the three are close. The gap opens in L-BFGS, which helps NTK by 33 times and RBA by only 1.4 times.
- As in the wave problem, RBA and BRDR fit the equation a little better than NTK, but they fit the start shape and the ends 9 to 66 times worse. In a wave, these errors do not fade.
- The cubic term did not cause trouble here. It is small next to $u_{tt}$, and the story is the same as for the linear wave.

**Problem 13** (on Friday) is the KdV equation, with a soliton.

The code is in [scripts/posts/pinn/12-klein-gordon](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/12-klein-gordon): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
