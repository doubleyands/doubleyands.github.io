---
title: "PINNs, Problem 22: Kovasznay Flow (Steady Navier–Stokes)"
description: "Problem 22 of 30 in my PINN series: Kovasznay flow, an exact solution of the steady Navier–Stokes equations at Re = 20. All 15 runs reach errors of u between 4.3e-5 and 1.5e-4. NTK is the most accurate, and its range does not overlap with RBA or BRDR. The pressure error is 4 to 8 times larger on the boundary than inside."
pubDate: 2026-12-25
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, Navier–Stokes, Kovasznay flow]
---

This is Problem 22 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

[Problem 21](/blog/2026-12-23-pinn-21-poiseuille/) was slow flow (Stokes). This problem adds the nonlinear term, so the equations are the steady Navier–Stokes equations.

## 1. The problem

The domain is $-0.5 \le x \le 1$ and $-0.5 \le y \le 1.5$. The network has three outputs: the velocity $(u, v)$ and the pressure $p$. They follow the steady Navier–Stokes equations:

$$
\begin{aligned}
u\,u_x + v\,u_y + p_x - \tfrac{1}{Re}\left(u_{xx} + u_{yy}\right) &= 0, \\
u\,v_x + v\,v_y + p_y - \tfrac{1}{Re}\left(v_{xx} + v_{yy}\right) &= 0, \\
u_x + v_y &= 0,
\end{aligned}
$$

with the Reynolds number $Re = 20$. The terms $u\,u_x + v\,u_y$ and $u\,v_x + v\,v_y$ are new. They multiply the velocity by its own derivatives, so the equations are nonlinear.

Kovasznay (1948) found an exact solution. It looks like the flow behind a grid of thin bars:

$$
\begin{aligned}
u &= 1 - e^{\lambda x}\cos(2\pi y), \\
v &= \frac{\lambda}{2\pi}\, e^{\lambda x}\sin(2\pi y), \\
p &= \tfrac{1}{2}\left(1 - e^{2\lambda x}\right),
\end{aligned}
$$

$$
\lambda = \frac{Re}{2} - \sqrt{\frac{Re^2}{4} + 4\pi^2} \approx -1.81.
$$

On all four edges, both velocities are given from this exact solution. The pressure has no condition anywhere.

{{fig-solution}}

Why can this be hard for a PINN?

- **The equations are nonlinear.** A wrong velocity changes the equations that the velocity itself must satisfy.
- **The pressure has no condition.** It appears in the equations only through $p_x$ and $p_y$, so adding a constant to $p$ changes nothing. For this reason I compare the pressure after removing its mean.
- **The sizes differ.** On the left edge, $u$ goes from $-1.47$ to $3.47$. On the right edge, it is close to 1. The second velocity $v$ is much smaller: its RMS size is 0.22, against 1.26 for $u$.

What makes it easy: the solution is smooth, and at the first step all four loss terms have a similar size (mean squared residual 0.18 to 2.6).

## 2. What is different from Problem 1

- There are four loss terms: the three equations at 8,192 random points in the domain (the same points for all three), and the boundary velocity at 1,024 points on the four edges. Each seed has its own points.
- NTK gives one weight to each of the four terms. RBA and BRDR give one weight to each point of each term.
- The test grid has $76 \times 101$ evenly spaced points (spacing 0.02).
- The error of each output is the relative L2 error. For $p$, I first remove the mean of the prediction and the mean of the exact solution.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

Final error of $u$:

| weighting | final error of u, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (5.23 ± 0.87)×10⁻⁵ | 4.31×10⁻⁵ – 6.63×10⁻⁵ | 2.0×10⁻³ (9.9×10⁻⁴ – 5.4×10⁻³) |
| RBA | (1.31 ± 0.14)×10⁻⁴ | 1.17×10⁻⁴ – 1.50×10⁻⁴ | 5.9×10⁻⁴ (2.9×10⁻⁴ – 6.1×10⁻³) |
| BRDR | (1.08 ± 0.22)×10⁻⁴ | 8.47×10⁻⁵ – 1.34×10⁻⁴ | 3.7×10⁻⁴ (3.5×10⁻⁴ – 4.0×10⁻⁴) |

The other two outputs (mean ± std over 5 seeds):

| weighting | relative error of v | relative error of p |
|---|---|---|
| NTK | (2.81 ± 0.47)×10⁻⁴ | (1.70 ± 0.27)×10⁻⁴ |
| RBA | (7.30 ± 0.93)×10⁻⁴ | (3.96 ± 0.53)×10⁻⁴ |
| BRDR | (4.72 ± 0.72)×10⁻⁴ | (2.52 ± 0.20)×10⁻⁴ |

All 15 runs finished without problems.

- **NTK is the most accurate.** Its worst seed ($6.6 \times 10^{-5}$) is better than the best BRDR seed ($8.5 \times 10^{-5}$) and the best RBA seed ($1.2 \times 10^{-4}$). So its range does not overlap with the other two. It is also the best for $v$ and $p$.
- **RBA and BRDR are within the seed spread.** Their ranges overlap.
- **The relative error of $v$ is 4 to 6 times that of $u$.** This is mostly because $v$ is small. Its RMS size is about 6 times smaller than that of $u$, so the same absolute error gives a larger relative error. In seed 0, the RMS error of $v$ is even a bit smaller than that of $u$ (for example $4.3 \times 10^{-5}$ against $6.3 \times 10^{-5}$ for NTK).
- **This is easier than Problem 21.** NTK reaches $5.2 \times 10^{-5}$ here, about 7 times better than in the Stokes channel ($3.6 \times 10^{-4}$), even with the nonlinear term. In Problem 21, the outlet gave only the pressure, and most of the error sat there. Here both velocities are given on every edge.

## 4. Training

{{fig-training}}

- All three fall from about 0.1 to 0.01 in the first 2,000 steps, and they stay close until about step 4,000.
- After that, **BRDR** is the lowest. It ends Adam at $4.2 \times 10^{-4}$ (smoothed median), with a very small spread: the five seeds end Adam between $3.5 \times 10^{-4}$ and $4.0 \times 10^{-4}$.
- **NTK** is the highest for most of Adam and ends it at $2.1 \times 10^{-3}$.
- **L-BFGS flips the order.** It cuts the median error of $u$ by 40 times for NTK, but only by 4.6 times for RBA and 3.7 times for BRDR. NTK passes BRDR within the first 100 L-BFGS iterations. We saw the same flip in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/), [Problem 12](/blog/2026-12-02-pinn-12-klein-gordon/) and [Problem 15](/blog/2026-12-09-pinn-15-sine-gordon/).

## 5. Where the error is

Here are the final RMS residuals of each term (range over 5 seeds), and the final weight of the boundary term divided by the weight of the first equation:

| weighting | first equation | second equation | continuity | boundary | boundary weight / first equation |
|---|---|---|---|---|---|
| NTK | 8.7×10⁻⁴ – 9.7×10⁻⁴ | 4.4×10⁻⁴ – 5.5×10⁻⁴ | 3.7×10⁻⁴ – 4.3×10⁻⁴ | 8.7×10⁻⁵ – 1.1×10⁻⁴ | 16.5 – 19.4 |
| RBA | 1.0×10⁻³ – 1.5×10⁻³ | 8.3×10⁻⁴ – 1.1×10⁻³ | 7.2×10⁻⁴ – 9.3×10⁻⁴ | 2.3×10⁻⁴ – 3.6×10⁻⁴ | 1.6 – 2.3 |
| BRDR | 6.1×10⁻⁴ – 6.6×10⁻⁴ | 4.1×10⁻⁴ – 5.0×10⁻⁴ | 3.8×10⁻⁴ – 4.5×10⁻⁴ | 2.0×10⁻⁴ – 2.6×10⁻⁴ | 1.3 – 1.5 |

(For RBA, the weight is the mean multiplier $\lambda$; the loss uses $\lambda^2$.)

BRDR meets the first equation better than NTK. But NTK gives the boundary term about 17 to 19 times the weight of the first equation, and its boundary residual is about 2 to 4 times smaller than for RBA and BRDR. The final error of $u$ has the same order as the boundary residual: NTK lowest, then BRDR, then RBA. We saw this in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/) and [Problem 17](/blog/2026-12-14-pinn-17-variable-diffusion/) too.

{{fig-error}}

The error of $u$ has no single hot spot. It is spread over the whole domain, and it is only a bit larger near the edges. For seed 0, the strip within 0.1 of the boundary is 22% of the test grid, and it holds 45% (NTK), 30% (RBA) and 54% (BRDR) of the squared error of $u$.

The pressure is different.

{{fig-pressure}}

For seed 0:

| weighting | RMS pressure error, on the boundary | farther than 0.1 from it | share of squared pressure error within 0.1 of the boundary |
|---|---|---|---|
| NTK | 3.8×10⁻⁴ | 4.9×10⁻⁵ | 86% |
| RBA | 6.5×10⁻⁴ | 1.5×10⁻⁴ | 74% |
| BRDR | 5.4×10⁻⁴ | 7.9×10⁻⁵ | 84% |

On the boundary, the pressure error is 4 to 8 times larger than farther inside. The largest pressure errors (2.0 to 3.3×10⁻³) are on the left edge $x = -0.5$, where the flow is strongest. The velocity has a condition on the boundary, but the pressure does not. Near an edge, the equation points lie on one side only, so only the slope of $p$ from the inside holds it. This is like the edges in [Problem 19](/blog/2026-12-18-pinn-19-inverse-heat/), where there was data on one side only. I did not test this reason.

**Point weights.** For seed 0, the RBA and BRDR equation weights are only a bit larger near the boundary: within 0.05 of an edge, the weight of the first equation is 1.4 times its mean for RBA and 2.0 times for BRDR. So they do not move much weight to the edges, and I do not show a chart.

## 6. Summary

- On Kovasznay flow, all 15 runs find the exact solution. The final error of $u$ is $(5.23 \pm 0.87) \times 10^{-5}$ for NTK, $(1.31 \pm 0.14) \times 10^{-4}$ for RBA and $(1.08 \pm 0.22) \times 10^{-4}$ for BRDR. NTK does not overlap with the other two. RBA and BRDR are within the seed spread.
- BRDR is the best at the end of Adam, but L-BFGS helps NTK the most (40 times), and NTK ends best. NTK gives the boundary the largest weight and has the smallest boundary residual.
- The nonlinear term did not make this problem hard. With both velocities given on every edge, the error is 7 times smaller than in the Stokes channel of Problem 21.
- The pressure has no condition, and its error is largest on the boundary.

**Problem 23** (on Monday) is Taylor–Green flow: the unsteady Navier–Stokes equations, with time.

The code is in [scripts/posts/pinn/22-kovasznay](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/22-kovasznay): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
