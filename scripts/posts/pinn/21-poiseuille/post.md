---
title: "PINNs, Problem 21: Stokes Flow in a Channel (Poiseuille Flow)"
description: "Problem 21 of 30 in my PINN series: slow viscous flow in a 2 × 1 channel, with three outputs (two velocities and the pressure). All 15 runs reach errors between 9e-5 and 2.2e-3, and the three weightings are within the seed spread. For every weighting (seed 0), about 90% of the velocity error sits next to the outlet, where the problem gives only the pressure."
pubDate: 2026-12-23
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, Stokes flow, Poiseuille flow, boundary conditions]
---

This is Problem 21 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

This is the first fluid problem of the series. It is also the first problem with three outputs.

## 1. The problem

A slow, viscous fluid moves through a straight channel, $0 \le x \le 2$ and $0 \le y \le 1$. The network has three outputs: the velocity $(u, v)$ and the pressure $p$. They follow the Stokes equations:

$$
\begin{aligned}
-\frac{\partial p}{\partial x} + \mu \left(u_{xx} + u_{yy}\right) &= 0, \\
-\frac{\partial p}{\partial y} + \mu \left(v_{xx} + v_{yy}\right) &= 0, \\
u_x + v_y &= 0,
\end{aligned}
$$

with the viscosity $\mu = 0.1$. The first two lines say that the pressure push and the friction are in balance. The third line says that the fluid does not pile up anywhere.

The conditions are:

- **Walls** $y = 0$ and $y = 1$: no slip, $u = v = 0$.
- **Inlet** $x = 0$: the velocity is given, $u = 4y(1 - y)$ and $v = 0$.
- **Outlet** $x = 2$: only the pressure is given, $p = 0$.

The exact solution is the classic Poiseuille flow:

$$
u = 4y(1 - y), \qquad v = 0, \qquad p = 8\mu\,(2 - x) = 0.8\,(2 - x).
$$

The velocity is the same parabola at every $x$, and the pressure falls in a straight line. Every output is a polynomial of degree 2 or less.

{{fig-solution}}

Why can this be hard for a PINN?

- **Three outputs are tied together.** The pressure appears only through its derivatives, and the second velocity $v$ must stay at 0.
- **The outlet condition is thin.** For the Stokes equations, a boundary usually gets two conditions at each point (for example, both velocities, as on the walls and the inlet). The outlet gets only one, $p = 0$. Nothing says what the velocity is there. Only the equations hold it.

What makes it easy: the exact solution is very smooth, and at the first step all loss terms have a similar size (mean squared residual 0.04 to 1.9). So there is no big gap between terms, unlike [Problem 7](/blog/2026-11-20-pinn-07-wave/) or [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

## 2. What is different from Problem 1

- There are six loss terms: the three equations at 4,096 random points in the channel (the same points for all three), the walls at 512 points (256 on each wall), the inlet at 256 points and the outlet at 256 points. The wall and inlet terms check both $u$ and $v$. Each seed has its own points.
- NTK gives one weight to each of the six terms. RBA and BRDR give one weight to each point of each term.
- The test grid has $101 \times 51$ evenly spaced points.
- The error of $u$ and $p$ is the relative L2 error, as before. The exact $v$ is 0, so for $v$ I report the RMS error instead. The pressure is fixed by $p = 0$ at the outlet, so I do not subtract its mean.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

Final error of $u$:

| weighting | final error of u, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (3.59 ± 3.28)×10⁻⁴ | 8.99×10⁻⁵ – 9.28×10⁻⁴ | 1.7×10⁻³ (1.3×10⁻³ – 2.6×10⁻³) |
| RBA | (1.05 ± 0.73)×10⁻³ | 3.89×10⁻⁴ – 2.23×10⁻³ | 1.6×10⁻³ (7.7×10⁻⁴ – 2.5×10⁻²) |
| BRDR | (3.41 ± 1.71)×10⁻⁴ | 1.06×10⁻⁴ – 5.20×10⁻⁴ | 7.5×10⁻⁴ (2.1×10⁻⁴ – 1.5×10⁻²) |

The other two outputs (mean ± std over 5 seeds):

| weighting | RMS error of v | relative error of p |
|---|---|---|
| NTK | (4.00 ± 3.68)×10⁻⁴ | (3.05 ± 2.73)×10⁻⁴ |
| RBA | (1.17 ± 0.84)×10⁻³ | (6.40 ± 1.92)×10⁻⁴ |
| BRDR | (4.18 ± 2.12)×10⁻⁴ | (2.74 ± 0.97)×10⁻⁴ |

All 15 runs finished without problems.

- **The three weightings are within the seed spread.** The min–max ranges of $u$ overlap for every pair. NTK and BRDR have about the same mean. RBA has the highest mean, but its best seed ($3.9 \times 10^{-4}$) is better than the worst NTK seed ($9.3 \times 10^{-4}$).
- **NTK has the widest spread.** Its best seed ($9.0 \times 10^{-5}$) is the best of all 15 runs, and its worst seed is 10 times worse.
- **The three outputs move together.** In each run, the errors of $u$, $v$ and $p$ are within about 3 times of each other.
- **L-BFGS helps NTK most.** It cuts the median error of $u$ by 7.1 times for NTK, but only by 1.5 times for RBA and 1.8 times for BRDR.

The exact solution is a simple polynomial, but the error is not very small. In [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/), NTK reached $2.3 \times 10^{-5}$. The next sections show where the error comes from.

## 4. Training

{{fig-training}}

- All 15 runs are below error 0.01 by step 1,100.
- **NTK** falls fast at first. Its smoothed median is lowest near step 2,700 ($1.6 \times 10^{-3}$). Then it goes back up, to about $7 \times 10^{-3}$ near step 6,000, and comes down to $2.7 \times 10^{-3}$ by the end of Adam. We saw this rise before, for example in [Problem 17](/blog/2026-12-14-pinn-17-variable-diffusion/). L-BFGS then brings the median down to $2.4 \times 10^{-4}$.
- **BRDR** is the lowest of the three for most of Adam. It ends Adam at $6.5 \times 10^{-4}$ (smoothed median), and L-BFGS takes it only to $4.2 \times 10^{-4}$.
- **RBA** is the slowest at the start ($2.9 \times 10^{-2}$ at step 1,000, against $3.3 \times 10^{-3}$ for NTK). It ends near $1.0 \times 10^{-3}$.

## 5. Where the error is

Here are the final RMS residuals of each term (range over 5 seeds):

| weighting | three equations | walls | inlet | outlet |
|---|---|---|---|---|
| NTK | 1.5×10⁻⁴ – 2.2×10⁻⁴ | 2.9×10⁻⁵ – 5.2×10⁻⁵ | 1.7×10⁻⁵ – 3.0×10⁻⁵ | 1.0×10⁻⁵ – 3.1×10⁻⁵ |
| RBA | 1.5×10⁻⁴ – 2.3×10⁻⁴ | 5.8×10⁻⁵ – 7.2×10⁻⁵ | 1.8×10⁻⁵ – 2.9×10⁻⁵ | 1.0×10⁻⁵ – 2.1×10⁻⁵ |
| BRDR | 1.5×10⁻⁴ – 2.9×10⁻⁴ | 9.5×10⁻⁵ – 1.8×10⁻⁴ | 7.1×10⁻⁵ – 1.5×10⁻⁴ | 6.0×10⁻⁵ – 1.2×10⁻⁴ |

The equation residuals are almost the same for the three weightings. The condition residuals are small for all of them. So the residuals alone do not tell us much. The error maps do.

{{fig-error}}

All three maps have the same shape: the error is small in most of the channel and large in a band next to the outlet ($x = 2$). The next chart shows the velocity error against $x$.

{{fig-outlet}}

For seed 0:

| weighting | velocity RMS error, x < 1.8 | x ≥ 1.8 | at x = 2 | share of squared velocity error in x ≥ 1.8 |
|---|---|---|---|---|
| NTK | 8.5×10⁻⁵ | 9.3×10⁻⁴ | 1.5×10⁻³ | 94% |
| RBA | 4.2×10⁻⁴ | 4.1×10⁻³ | 6.3×10⁻³ | 92% |
| BRDR | 2.1×10⁻⁴ | 1.9×10⁻³ | 2.8×10⁻³ | 91% |

The strip $x \ge 1.8$ is 11% of the test grid, but it holds 91% to 94% of the squared velocity error. The error starts to rise near $x = 1.4$ to $1.5$ and keeps rising up to the outlet. On the walls and on the inlet, where the velocity is given, the error is small ($2.5 \times 10^{-5}$ to $2.1 \times 10^{-4}$).

This fits the thin outlet condition from Section 1. On the walls and the inlet, the loss sets both velocities directly. At the outlet, it sets only $p$, and the velocity is held only by the equations, which are met to about $2 \times 10^{-4}$. No weighting can fix this, because the missing condition is not in the loss at all. This is like the edges in [Problem 19](/blog/2026-12-18-pinn-19-inverse-heat/), where there was data on one side only. I did not check whether this outlet condition allows more than one exact solution. Here the PINN still finds the right flow, only less accurately near the outlet.

**The pressure.** The pressure appears in the equations only through its derivatives, so adding a constant to $p$ does not change the equations. Only the outlet condition $p = 0$ fixes the level. For seed 0, the NTK pressure is about $1.7 \times 10^{-4}$ too low in the whole channel, and RBA about $4.5 \times 10^{-4}$ too low. This shift goes to 0 only at the outlet. For BRDR, the mean shift is only $4 \times 10^{-6}$. For NTK and RBA, this shift is the largest part of the pressure error.

**The weights.** The loss terms start with similar sizes, so the NTK weights are mild: the condition terms get 1.6 to 4.7 times the weight of the first equation at the end. RBA gives them 1.1 to 2.7 times. BRDR gives them less than the equation: 0.36 to 0.72 times on the walls, 0.25 to 0.56 times on the inlet, and 0.09 to 0.20 times on the outlet. So BRDR has the largest condition residuals in the table above, as in [Problem 5](/blog/2026-11-16-pinn-05-heat/) and [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/). For seed 0, its velocity error on the inlet is $1.5 \times 10^{-4}$, about 6 times that of NTK and RBA. But the outlet band is still the largest part of the error, and the mean BRDR error is about the same as NTK. I do not show a point-weight chart: in seed 0, the RBA and BRDR equation weights near the outlet ($x \ge 1.8$) are only 0.6 to 1.6 times their mean.

## 6. Summary

- On Stokes flow in a channel, all 15 runs find the Poiseuille flow. The final error of $u$ is $(3.59 \pm 3.28) \times 10^{-4}$ for NTK, $(1.05 \pm 0.73) \times 10^{-3}$ for RBA and $(3.41 \pm 1.71) \times 10^{-4}$ for BRDR. The ranges overlap, so the differences are within the seed spread.
- For every weighting (seed 0), about 90% of the velocity error is in the last 10% of the channel, next to the outlet. There the problem gives only $p = 0$ and nothing about the velocity.
- The loss weights cannot add a condition that is not in the loss, so all three weightings show the same picture.

**Problem 22** (on Friday) is Kovasznay flow: the steady Navier–Stokes equations, with the nonlinear term.

The code is in [scripts/posts/pinn/21-poiseuille](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/21-poiseuille): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
