---
title: "PINNs, Problem 13: The KdV Equation and a Soliton"
description: "Problem 13 of 30 in my PINN series: one soliton of the KdV equation. NTK reaches about 2.5e-4, RBA 4.6e-4 and BRDR 8.3e-4, and the ranges partly overlap. RBA and BRDR are better during Adam but jump up often. BRDR puts little weight near the soliton, and its error sits there."
pubDate: 2026-12-04
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, KdV equation, soliton]
---

This is Problem 13 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

## 1. The problem

The Korteweg–de Vries (KdV) equation:

$$
u_t + 6\, u\, u_x + u_{xxx} = 0,
$$

for $x \in (-10, 10)$ and $t \in (0, 2]$. It has a famous kind of solution, the **soliton**: a single bump that moves at a constant speed and keeps its shape. The nonlinear term $6 u u_x$ makes the bump steeper, the term $u_{xxx}$ spreads it out, and in a soliton the two balance. I use the soliton with speed $c = 4$:

$$
u(x, t) = \frac{c}{2}\,\mathrm{sech}^2\!\left(\frac{\sqrt{c}}{2}\,(x - c t - x_0)\right),
\qquad c = 4,\; x_0 = -4.
$$

So the bump has height 2 and a width of about 1. It starts at $x = -4$ and ends at $x = 4$ at $t = 2$. The start values $u(x, 0)$ and the values at the two ends $x = \pm 10$ come from this exact solution. So I can measure the error on a grid without a numerical solver.

{{fig-solution}}

Why can this be hard for a PINN?

- **A third derivative.** The network must get $u_{xxx}$ right, and the loss needs three derivatives through the network at every equation point.
- **A small bump in a large box.** The bump is about 1 wide, and the box is 20 wide. At any time, only a small part of the box has a nonzero $u$. For example, only about 11% of the equation points are within distance 1 of the bump center.
- **The bump must travel.** It moves 8 units. If the network gets the speed a little wrong, the bump ends in the wrong place, and the error grows with time.

## 2. What is different from Problem 1

- There are three loss terms: the equation at 8,192 random points in $(-10, 10) \times (0, 2)$, the start values at 512 points on $t = 0$, and the two ends at 256 points (128 on each end). Each seed has its own points.
- The test grid has $201 \times 101$ evenly spaced points in $[-10, 10] \times [0, 2]$.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (2.45 ± 0.98)×10⁻⁴ | 1.07×10⁻⁴ – 3.72×10⁻⁴ | 1.0×10⁻² (2.2×10⁻³ – 1.5×10⁻²) |
| RBA | (4.6 ± 1.5)×10⁻⁴ | 3.43×10⁻⁴ – 7.18×10⁻⁴ | 5.1×10⁻³ (2.1×10⁻³ – 8.1×10⁻³) |
| BRDR | (8.3 ± 4.3)×10⁻⁴ | 3.80×10⁻⁴ – 1.45×10⁻³ | 1.6×10⁻³ (4.3×10⁻⁴ – 2.9×10⁻³) |

All 15 runs finished without problems, and all of them find the soliton well. The final errors are all below $1.5 \times 10^{-3}$.

**NTK has the lowest mean, then RBA, then BRDR, but the ranges overlap.** The worst NTK seed ($3.72 \times 10^{-4}$) is worse than the best RBA seed ($3.43 \times 10^{-4}$), and the worst RBA seed ($7.18 \times 10^{-4}$) is worse than the best BRDR seed ($3.80 \times 10^{-4}$). So the gap between NTK and RBA, and the gap between RBA and BRDR, are within the seed spread. NTK and BRDR just miss each other: the worst NTK seed is only a little better than the best BRDR seed. On average, RBA is 1.9 times worse than NTK, and BRDR is 3.4 times worse.

The last column shows the **opposite order**. At the end of Adam, BRDR is the best and NTK is the worst. L-BFGS then cuts the median error by 44 times for NTK, by 13 times for RBA, and by only 1.9 times for BRDR.

## 4. Training

{{fig-training}}

- **RBA and BRDR** go down fast. Every RBA seed is below error 0.01 by step 4,000, and every BRDR seed by step 4,300. But they do not stay down. The error often **jumps up** by more than 10 times from one log to the next (I log every 100 steps), and then comes back down. I count 6 to 14 such jumps per RBA run and 4 to 8 per BRDR run, many of them after step 10,000. The chart shows a rolling median, so it smooths these jumps, but the biggest ones still show up as steps.
- **BRDR** is the lowest for most of the Adam part. Its smoothed median is about $10^{-3}$ after step 10,000.
- **NTK** goes down slowly but smoothly. Its seeds get below 0.01 only between steps 5,300 and 11,400, and it has at most one jump per run. At the end of Adam, its median is about $10^{-2}$.
- In the **L-BFGS** part, NTK drops by more than 10 times in the first 100 iterations. RBA also drops a lot. BRDR moves very little.

So Adam with point weights gets lower errors early, but it is unstable here. L-BFGS does not have this problem, and it helps NTK the most. Section 6 gives one possible reason why it helps BRDR so little.

## 5. The conditions

Here are the final RMS residuals of each term (range over 5 seeds):

| weighting | equation | start values | two ends |
|---|---|---|---|
| NTK | 3.5×10⁻⁴ – 4.7×10⁻⁴ | 2.0×10⁻⁵ – 4.4×10⁻⁵ | 2.2×10⁻⁵ – 3.3×10⁻⁵ |
| RBA | 4.5×10⁻⁴ – 7.1×10⁻⁴ | 3.6×10⁻⁵ – 7.2×10⁻⁵ | 1.7×10⁻⁵ – 4.8×10⁻⁵ |
| BRDR | 4.2×10⁻⁴ – 1.0×10⁻³ | 1.1×10⁻⁴ – 2.5×10⁻⁴ | 6.4×10⁻⁵ – 1.5×10⁻⁴ |

This is not the story of [Problem 7](/blog/2026-11-20-pinn-07-wave/) or [Problem 12](/blog/2026-12-02-pinn-12-klein-gordon/). There, the equation term was thousands of times larger than the condition terms, and only NTK fixed that. Here, the terms have similar sizes: at the first step, the mean squared residual is 0.15 to 0.29 for the equation, 0.23 to 0.50 for the start values, and 0.06 to 0.25 for the ends. So NTK does not need large weights. At the end, it gives the conditions only 5 to 7 times the weight of the equation term.

- **RBA** is close to NTK. Its residuals are 1.1 to 1.8 times the NTK value of the same seed for the equation, and 1.7 to 2.7 times for the start values.
- **BRDR** gives the condition points only 0.03 to 0.17 times the mean weight of the equation points. Its start-value residual is 4.5 to 6.6 times the NTK value of the same seed.

The start residual shows up directly in the error at $t = 0$. For seed 0, the RMS error at $t = 0$ is $4.8 \times 10^{-5}$ for NTK, $7.4 \times 10^{-5}$ for RBA, and $2.5 \times 10^{-4}$ for BRDR. The start-value residuals of the same runs are $4.4 \times 10^{-5}$, $7.2 \times 10^{-5}$ and $2.5 \times 10^{-4}$.

## 6. Where the error is

{{fig-error}}

{{fig-time}}

For seed 0 (this is the worst BRDR seed; only seed 0 saves the full prediction):

- **All three grow with time.** From $t = 0$ to $t = 2$, the RMS error grows 5.9 times for NTK (to $2.8 \times 10^{-4}$), 4.2 times for RBA (to $3.1 \times 10^{-4}$), and 4.4 times for BRDR (to $1.1 \times 10^{-3}$).
- **BRDR's error sits on the soliton.** 86% of its squared error is within distance 2 of the bump center. For NTK this is 52%, and for RBA only 10%. The largest BRDR error, $4.2 \times 10^{-3}$, is just behind the bump near $t = 1.8$.
- **Away from the bump**, all three have a small error that fills the whole box: the RMS error at distance more than 4 from the bump center is $1.4 \times 10^{-4}$ (NTK) to $2.8 \times 10^{-4}$ (RBA, BRDR). In the maps, it shows as light vertical streaks.
- **RBA's error is spread out.** Its error near the bump ($1.7 \times 10^{-4}$, RMS within distance 2) is lower than its error far from the bump ($2.8 \times 10^{-4}$, distance more than 4). Its largest error, $9.0 \times 10^{-4}$, is near $x = 8.7$, far from the bump.

**Is the speed right?** I tracked the top of the bump in each time row. All three keep the height within $7 \times 10^{-4}$ of 2. NTK and RBA also keep the position within $7 \times 10^{-4}$ of the exact one. BRDR falls behind slowly, by up to 0.0028 near $t = 1.8$. That is small, but the bump is steep. A shift $\delta$ of the bump makes an error of about $\delta \cdot \max |u_x|$, and here $\max |u_x| \approx 1.54$. So a shift of 0.0028 gives about $4.4 \times 10^{-3}$, close to the largest BRDR error. Most of the BRDR error is this small delay.

Why does BRDR fit the bump less well? The point weights show a clear pattern:

{{fig-weights}}

The two methods do **opposite** things. RBA gives the equation points next to the bump about 3.1 times the mean weight, and the points far from the bump (distance 4 or more) about 0.6 times. BRDR gives the points next to the bump only 0.09 times the mean weight, and the far points about 1.4 times. This fits the error: RBA has a small error near the bump, and BRDR has its error there.

My reading of the BRDR formula: the weight of a point is large when its residual has dropped **less** than its own past values, and small when it has dropped a lot. Near the bump, the residual was very large at the start, so it has dropped a lot, and the weight becomes small. The weights are frozen for L-BFGS, so L-BFGS also works on a loss that puts little weight near the bump. This may be why L-BFGS helps BRDR so little. I did not test this.

## 7. Summary

- On a KdV soliton, NTK reaches $(2.45 \pm 0.98) \times 10^{-4}$, RBA $(4.6 \pm 1.5) \times 10^{-4}$, and BRDR $(8.3 \pm 4.3) \times 10^{-4}$. The NTK–RBA and RBA–BRDR ranges overlap. NTK and BRDR just miss each other.
- At the end of Adam, the order is the opposite: BRDR is the best and NTK is the worst. RBA and BRDR go down fast, but they jump up many times. L-BFGS helps NTK by 44 times and BRDR by only 1.9 times.
- The loss terms have similar sizes here, so NTK does not need large weights, unlike in the wave problems.
- All three get the soliton speed right. BRDR falls behind by up to 0.0028, and this small delay is most of its error. BRDR puts little weight near the bump, and RBA puts a lot.

**Problem 14** (on Monday) is the nonlinear Schrödinger equation.

The code is in [scripts/posts/pinn/13-kdv](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/13-kdv): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
