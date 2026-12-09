---
title: "PINNs, Problem 15: The Sine-Gordon Equation and a Breather"
description: "Problem 15 of 30 in my PINN series: a breather that swings up and down in place for one full period. All three weightings reach about 1e-4 to 1e-3. NTK has the lowest mean (1.4e-4), and BRDR (2.5e-4) is within the seed spread. BRDR is already good after Adam, and L-BFGS helps NTK the most."
pubDate: 2026-12-09
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, sine-Gordon equation, breather]
---

This is Problem 15 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

Like [Problem 12](/blog/2026-12-02-pinn-12-klein-gordon/) (Klein–Gordon), this is a wave equation with a nonlinear term. But this time the solution is a famous special wave: a **breather**.

## 1. The problem

The sine-Gordon equation:

$$
u_{tt} - u_{xx} + \sin u = 0,
$$

for $x \in (-10, 10)$ and $t \in (0, 8]$. It has an exact solution called a breather:

$$
u(x, t) = 4 \arctan\!\left( \frac{\sqrt{1 - \omega^2}}{\omega} \,
\frac{\sin(\omega t)}{\cosh\!\big(\sqrt{1 - \omega^2}\, x\big)} \right),
\qquad \omega = 0.8 .
$$

With $\omega = 0.8$, the factor $\sqrt{1 - \omega^2}$ is $0.6$. The breather stays at $x = 0$ and swings up and down. One full swing takes $2\pi / \omega \approx 7.85$, so the time window holds almost exactly one swing. The largest value of $|u|$ is $4 \arctan(0.75) \approx 2.57$.

The start value $u(x, 0)$ is **zero everywhere**. All the motion comes from the start speed $u_t(x, 0) = 2.4 / \cosh(0.6 x)$. The values at the two ends $x = \pm 10$ come from the exact solution. There, $u$ is small but not zero.

{{fig-solution}}

What should we expect?

- **It is a wave.** As in [Problem 7](/blog/2026-11-20-pinn-07-wave/) and Problem 12, the network must get the start value and the start speed right, and nothing damps an error once it is there.
- **The time window is long.** It is 8 time units, and the solution changes sign once in it.
- **But the terms have similar sizes.** $|\sin u| \le 1$, $|u| \le 2.6$, and the second derivatives are of order 1. At the first step, the mean squared residuals are 0.11 to 0.36 (equation), 0.03 to 0.52 (start value), 0.68 to 1.3 (start speed), and 0.05 to 0.27 (ends). This is very different from Problem 12, where the equation term was about 10,000 times larger than the others.

## 2. What is different from Problem 1

- There are four loss terms: the equation at 8,192 random points in $(-10, 10) \times (0, 8)$, the start value at 512 points on $t = 0$, the start speed at 512 other points on $t = 0$, and the two ends at 256 points (128 on each end). Each seed has its own points.
- The test grid has $201 \times 161$ evenly spaced points in $[-10, 10] \times [0, 8]$ (spacing 0.1 in $x$ and 0.05 in $t$).
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (1.44 ± 0.39)×10⁻⁴ | 8.89×10⁻⁵ – 1.85×10⁻⁴ | 3.1×10⁻³ (1.1×10⁻³ – 1.3×10⁻²) |
| RBA | (4.4 ± 4.1)×10⁻⁴ | 2.10×10⁻⁴ – 1.16×10⁻³ | 1.2×10⁻³ (2.4×10⁻⁴ – 3.7×10⁻³) |
| BRDR | (2.54 ± 0.71)×10⁻⁴ | 1.47×10⁻⁴ – 3.27×10⁻⁴ | 3.4×10⁻⁴ (2.2×10⁻⁴ – 7.3×10⁻³) |

All 15 runs finished without problems, and **all three methods solve this problem well**. Every run is below $1.2 \times 10^{-3}$.

- **NTK** has the lowest mean. But the best BRDR seed ($1.47 \times 10^{-4}$) is better than the worst NTK seed ($1.85 \times 10^{-4}$), so the gap between NTK and BRDR is **within the seed spread**.
- **RBA** overlaps with BRDR. Its range just misses the NTK range: the best RBA seed is $2.10 \times 10^{-4}$. One RBA seed (seed 3, $1.16 \times 10^{-3}$) is much worse than the other four ($2.1$ to $3.2 \times 10^{-4}$), and it makes the RBA mean and spread large.

The last column tells a different story. **After Adam, BRDR is the best by far**: its median is about 9 times lower than NTK's. The order flips in the L-BFGS part. I saw the same flip in [Problem 13](/blog/2026-12-04-pinn-13-kdv/) (KdV).

## 4. Training

{{fig-training}}

- **BRDR and RBA are fast at the start.** Every BRDR seed is below error 0.01 between steps 900 and 1,200, and every RBA seed between steps 900 and 1,400. NTK needs 1,600 to 2,600 steps.
- **NTK then stops getting better.** After about step 3,000, its smoothed median moves up and down between about $3 \times 10^{-3}$ and $1 \times 10^{-2}$ until the end of Adam. This is the same as in [Problem 5](/blog/2026-11-16-pinn-05-heat/), [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/) and Problem 12.
- **BRDR keeps going down** in the smoothed median, to about $3 \times 10^{-4}$ at the end of Adam. **RBA** is lowest near step 16,400 (about $5.9 \times 10^{-4}$) and then goes up a little, to about $1.5 \times 10^{-3}$.
- The raw error jumps a lot during Adam. I counted the times it grows more than 10 times from one log to the next (100 steps): 2 to 9 times per run for NTK, 7 to 16 for RBA, and 19 to 21 for BRDR. The rolling median in the chart hides these jumps.

**L-BFGS** changes the picture:

- For **NTK**, the loss drops by 57 to 6,800 times, and the median error drops by 22 times.
- For **BRDR**, four seeds almost do not move: the loss drops by only 1.1 to 1.2 times. The fifth seed (seed 2) ended Adam on a jump ($7.3 \times 10^{-3}$). L-BFGS fixes it, and it becomes the best BRDR seed ($1.47 \times 10^{-4}$). So for BRDR, the final result is mostly the Adam result.
- For **RBA**, the loss drops by 2.5 to 670 times. The bad seed 3 is one of the small ones (2.5 times), and its error stays at $1.16 \times 10^{-3}$. For seed 4, the loss drops by 8 times, but the error goes **up**, from $2.4 \times 10^{-4}$ to $3.2 \times 10^{-4}$. A lower loss does not always mean a lower error.

I did not test why BRDR and RBA seed 3 stop in L-BFGS. One thing to keep in mind: during L-BFGS, the weights stay at their last Adam values.

## 5. The conditions

Here are the final RMS residuals of each term (range over 5 seeds):

| weighting | equation | start value | start speed | two ends |
|---|---|---|---|---|
| NTK | 2.2×10⁻⁴ – 2.7×10⁻⁴ | 3.4×10⁻⁵ – 4.0×10⁻⁵ | 1.4×10⁻⁵ – 2.5×10⁻⁵ | 2.0×10⁻⁵ – 3.9×10⁻⁵ |
| RBA | 3.0×10⁻⁴ – 6.9×10⁻⁴ | 1.9×10⁻⁵ – 5.5×10⁻⁵ | 4.6×10⁻⁵ – 9.6×10⁻⁵ | 1.6×10⁻⁵ – 3.3×10⁻⁵ |
| BRDR | 2.3×10⁻⁴ – 4.0×10⁻⁴ | 5.8×10⁻⁵ – 1.5×10⁻⁴ | 8.4×10⁻⁵ – 1.4×10⁻⁴ | 5.2×10⁻⁵ – 1.2×10⁻⁴ |

And the final weights, compared with the mean weight of the equation points:

| weighting | start value | start speed | two ends |
|---|---|---|---|
| NTK | 0.65 – 0.73 | 5.6 – 6.5 | 0.91 – 0.99 |
| RBA | 2.1 – 2.8 | 1.5 – 2.0 | 2.4 – 3.5 |
| BRDR | 0.12 – 0.26 | 0.61 – 0.87 | 0.20 – 0.29 |

Because the terms have similar sizes, NTK's weights are all close to 1. Only the start speed gets about 6 times more weight. This is very different from Problem 12, where NTK gave the conditions thousands of times more weight. So the large gaps of Problems 7 and 12 do not appear here. The condition residuals of the three methods differ by at most about 10 times, not 50 times.

NTK has the smallest start-speed residual, and it is the only method that puts extra weight there. BRDR gives every condition **less** weight than the equation, and its condition residuals are the largest of the three (1.7 to 9.5 times NTK's, for the same seed). Here, this costs BRDR only a little.

## 6. Where the error is

{{fig-error}}

{{fig-time}}

For seed 0:

- **At $t = 0$**, the error matches the start-value residual: $4.1 \times 10^{-5}$ for NTK (residual $4.0 \times 10^{-5}$), $3.9 \times 10^{-5}$ for RBA ($3.8 \times 10^{-5}$), and $1.1 \times 10^{-4}$ for BRDR ($1.1 \times 10^{-4}$).
- **The error grows slowly with $t$.** From $t = 0$ to $t = 8$, the RMS over $x$ grows from $4.1 \times 10^{-5}$ to $1.3 \times 10^{-4}$ for NTK, from $3.9 \times 10^{-5}$ to $2.1 \times 10^{-4}$ for RBA, and from $1.1 \times 10^{-4}$ to $2.7 \times 10^{-4}$ for BRDR. It does not blow up.
- **For NTK and RBA, the error is spread over all of $x$.** In bands of $|x|$ (0–2, 2–4, …, 8–10), the RMS error is almost the same in every band. This is true even far from the breather, where $|u| \le 0.17$. The largest errors are far out: $3.4 \times 10^{-4}$ at $(x, t) = (-8.7, 4.0)$ for NTK and $9.6 \times 10^{-4}$ at $(8.1, 6.6)$ for RBA.
- **For BRDR, the error is larger near the breather.** The band $|x| < 2$ holds 19% of the test points but 38% of the squared error. The largest error, $8.2 \times 10^{-4}$, is at $(0.7, 7.75)$.

This BRDR pattern fits its weights. Near the breather ($|x| < 2$), BRDR gives the start-value points only 0.07 times the mean equation weight, and 0.28 times for $|x| > 5$. Its error at $t = 0$ is also about 2 times larger for $|x| < 2$ ($1.8 \times 10^{-4}$) than outside ($8.6 \times 10^{-5}$ to $8.7 \times 10^{-5}$). RBA does the opposite: 4.0 times near the breather and 1.7 times for $|x| > 5$. I saw the same small BRDR weight near the solution in Problem 13. But in [Problem 14](/blog/2026-12-07-pinn-14-schrodinger/), the same pattern did not lead to a worse BRDR seed, so I would not call it the cause. I only looked at seed 0 here.

The equation weights of RBA and BRDR (seed 0) have only a weak pattern. Averaged in bands of $|x|$, they stay between 0.82 and 1.30 times their mean. So I do not show a weight chart.

## 7. Summary

- On the sine-Gordon breather, all three weightings work: NTK $(1.44 \pm 0.39) \times 10^{-4}$, BRDR $(2.54 \pm 0.71) \times 10^{-4}$, and RBA $(4.4 \pm 4.1) \times 10^{-4}$, with one bad RBA seed. NTK and BRDR overlap, and BRDR and RBA overlap.
- After Adam, BRDR is the best by far (median $3.4 \times 10^{-4}$ vs $3.1 \times 10^{-3}$ for NTK). L-BFGS cuts NTK's error by 22 times but barely moves four of the five BRDR seeds.
- The terms have similar sizes here, so NTK's weights stay near 1. The big condition gaps of the wave and Klein–Gordon problems do not appear.
- The error grows only 2.4 to 5.5 times over one full swing (seed 0). For NTK and RBA, it is spread evenly in $x$. For BRDR, it is larger near the breather.

**Problem 16** (on Friday) is the eikonal equation.

The code is in [scripts/posts/pinn/15-sine-gordon](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/15-sine-gordon): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
