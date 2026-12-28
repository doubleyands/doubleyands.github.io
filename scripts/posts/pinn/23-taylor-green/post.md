---
title: "PINNs, Problem 23: The Taylor–Green Vortex (Unsteady Navier–Stokes)"
description: "Problem 23 of 30 in my PINN series: the Taylor–Green vortex, an exact solution of the unsteady Navier–Stokes equations. All 15 runs find the velocity, with errors between 3.2e-4 and 8.5e-4, and the three weightings are within the seed spread. The pressure error looks large (0.03 to 0.34), but almost all of it is a part that depends only on time, and the equations cannot see that part."
pubDate: 2026-12-28
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, Navier–Stokes, Taylor–Green vortex]
---

This is Problem 23 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

[Problem 22](/blog/2026-12-25-pinn-22-kovasznay/) was a steady flow. This problem adds time, so the equations are the unsteady Navier–Stokes equations.

## 1. The problem

The domain is the square $0 \le x, y \le 2\pi$, and the time goes from $t = 0$ to $t = 2$. The network has three inputs $(x, y, t)$ and three outputs: the velocity $(u, v)$ and the pressure $p$. They follow these equations:

$$
\begin{aligned}
u_t + u\,u_x + v\,u_y + p_x - \nu\left(u_{xx} + u_{yy}\right) &= 0, \\
v_t + u\,v_x + v\,v_y + p_y - \nu\left(v_{xx} + v_{yy}\right) &= 0, \\
u_x + v_y &= 0,
\end{aligned}
$$

with the viscosity $\nu = 0.1$. The Taylor–Green vortex is an exact solution:

$$
\begin{aligned}
u &= \sin x \cos y \; F(t), \\
v &= -\cos x \sin y \; F(t), \\
p &= \tfrac{1}{4}\left(\cos 2x + \cos 2y\right) F(t)^2,
\end{aligned}
$$

$$
F(t) = e^{-2\nu t}.
$$

It is four vortices that turn in opposite directions. The pattern keeps its shape, and the viscosity only makes it weaker over time: at $t = 2$, the velocity is $e^{-0.4} \approx 0.67$ times its start value.

The start velocity at $t = 0$ and the velocity on all four edges (at every time) come from this exact solution. The pressure has no condition anywhere.

{{fig-solution}}

Why can this be hard for a PINN?

- **There are three inputs.** The network must fit a function of $x$, $y$ and $t$, and the equation points are spread over a 3D box.
- **The equations are nonlinear,** as in Problem 22.
- **The pressure has no condition.** It appears in the equations only through $p_x$ and $p_y$. I come back to this in Section 6, because it matters more here than in Problem 22.

What makes it easy: the solution is smooth and has a single wave in each direction. At the first step, all five loss terms have a similar size (mean squared residual 0.02 to 0.61).

## 2. What is different from Problem 1

- There are five loss terms: the three equations at 16,384 random points in the space-time box (the same points for all three), the start velocity at 2,048 points at $t = 0$, and the edge velocity at 2,048 points on the four edges. Each seed has its own points.
- NTK gives one weight to each of the five terms. RBA and BRDR give one weight to each point of each term.
- The test grid has $41 \times 41$ points in $(x, y)$ at 11 times ($t = 0, 0.2, \dots, 2$).
- The error of each output is the relative L2 error over the whole test grid. For $p$, I first remove the mean of the prediction and the mean of the exact solution, both over all of $(x, y, t)$.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

Final error of $u$:

| weighting | final error of u, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (4.29 ± 0.43)×10⁻⁴ | 3.68×10⁻⁴ – 4.71×10⁻⁴ | 3.0×10⁻³ (2.1×10⁻³ – 7.7×10⁻³) |
| RBA | (3.84 ± 0.91)×10⁻⁴ | 3.20×10⁻⁴ – 5.43×10⁻⁴ | 6.4×10⁻⁴ (5.8×10⁻⁴ – 3.3×10⁻³) |
| BRDR | (5.39 ± 1.72)×10⁻⁴ | 4.46×10⁻⁴ – 8.46×10⁻⁴ | 9.1×10⁻⁴ (8.8×10⁻⁴ – 1.4×10⁻³) |

The other two outputs (mean ± std over 5 seeds, and min – max for $p$):

| weighting | relative error of v | relative error of p | p, min – max |
|---|---|---|---|
| NTK | (4.11 ± 0.37)×10⁻⁴ | 0.19 ± 0.11 | 0.046 – 0.34 |
| RBA | (3.89 ± 0.51)×10⁻⁴ | 0.15 ± 0.09 | 0.027 – 0.27 |
| BRDR | (5.57 ± 1.73)×10⁻⁴ | 0.12 ± 0.05 | 0.049 – 0.18 |

All 15 runs finished without problems.

- **All 15 runs find the velocity.** The errors of $u$ and $v$ are between $3.2 \times 10^{-4}$ and $8.5 \times 10^{-4}$.
- **The three weightings are within the seed spread.** For $u$, all three ranges overlap. RBA has the lowest mean and BRDR the highest, but the best BRDR seed ($4.5 \times 10^{-4}$) is better than the worst seed of NTK and of RBA.
- **The pressure error looks very large:** 0.03 to 0.34, so about 75 to 800 times the velocity error of the same run. Section 6 shows that this number mostly measures something that the equations do not fix.

## 4. Training

{{fig-training}}

- All three start near $5 \times 10^{-2}$ and reach about $1.3 \times 10^{-2}$ at step 1,000.
- After step 2,000, **RBA** is the lowest. It ends Adam at $6.5 \times 10^{-4}$ (smoothed median), and L-BFGS cuts it only by 1.8 times.
- **BRDR** is in the middle. It ends Adam at $1.0 \times 10^{-3}$, and L-BFGS cuts it by 1.9 times.
- **NTK** is the highest for all of Adam. It even goes back up, to about $1.2 \times 10^{-2}$ near step 6,000, and ends Adam at about $5 \times 10^{-3}$. Then L-BFGS cuts its median error by 7.3 times, and in the first 100 iterations it is already below $10^{-3}$. We saw this "NTK is slow in Adam, L-BFGS fixes it" shape in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/) and [Problem 22](/blog/2026-12-25-pinn-22-kovasznay/). But this time NTK does not pass the others. All three end close together.

## 5. The velocity error

Here are the final RMS residuals of each term (range over 5 seeds), and the final weights of the start and edge terms divided by the weight of the first equation:

| weighting | first equation | continuity | start | edges | start weight / first equation | edge weight / first equation |
|---|---|---|---|---|---|---|
| NTK | 4.1×10⁻⁴ – 4.7×10⁻⁴ | 2.2×10⁻⁴ – 2.4×10⁻⁴ | 1.4×10⁻⁴ – 1.5×10⁻⁴ | 2.0×10⁻⁴ – 2.3×10⁻⁴ | 1.1 – 1.3 | 1.1 – 1.3 |
| RBA | 3.5×10⁻⁴ – 3.9×10⁻⁴ | 3.1×10⁻⁴ – 3.5×10⁻⁴ | 1.1×10⁻⁴ – 1.4×10⁻⁴ | 1.6×10⁻⁴ – 2.0×10⁻⁴ | 1.05 – 1.23 | 1.09 – 1.19 |
| BRDR | 3.3×10⁻⁴ – 6.8×10⁻⁴ | 2.5×10⁻⁴ – 5.0×10⁻⁴ | 1.7×10⁻⁴ – 4.3×10⁻⁴ | 2.4×10⁻⁴ – 4.7×10⁻⁴ | 0.40 – 0.54 | 0.51 – 0.60 |

(For RBA, the weight is the mean multiplier $\lambda$; the loss uses $\lambda^2$. The second equation is almost the same as the first one.)

The terms have a similar size here, so NTK changes the weights only a little: the start and edge terms get 1.1 to 1.3 times the weight of the first equation (and continuity 2.8 to 4.0 times). This is very different from [Problem 22](/blog/2026-12-25-pinn-22-kovasznay/), where NTK gave the edges 17 to 19 times the weight and won by a clear margin. Here no method gives the conditions much more weight, and no method wins. BRDR again gives the conditions less weight than the equations (0.4 to 0.6 times), as in [Problem 5](/blog/2026-11-16-pinn-05-heat/) and [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/).

In seed 0, the velocity error is about the same at every time from $t = 0$ to $t = 1.8$. For NTK and RBA, it is 2 to 3 times larger at the last time $t = 2$: for NTK, the RMS error of $u$ is $1.2$ to $2.1 \times 10^{-4}$ before $t = 2$ and $4.4 \times 10^{-4}$ at $t = 2$. The start $t = 0$ has a condition, but the end $t = 2$ has none. For BRDR, the error at $t = 0$ ($4.8 \times 10^{-4}$) is almost as large as at $t = 2$ ($5.4 \times 10^{-4}$). This fits its small weight on the start condition.

{{fig-error}}

## 6. The pressure

Why is the pressure error so large when the velocity is so good?

The pressure appears in the equations only through $p_x$ and $p_y$. So if $p$ is a solution, then $p + c(t)$ is also a solution for **any** function $c(t)$ of time alone. Nothing in the loss fixes $c(t)$. In [Problem 22](/blog/2026-12-25-pinn-22-kovasznay/) there was no time, so $c$ was just one constant, and removing the mean took it away. Here the error measure removes only one mean over all of $(x, y, t)$. Any change of $c(t)$ over time stays in the error.

To check this, I took the pressure error of seed 0 and computed its mean over $x$ and $y$ at each of the 11 test times:

{{fig-offset}}

The curve is far from 0: up to about 0.07 for RBA and 0.06 for NTK. For comparison, the RMS size of the exact pressure is 0.25 at $t = 0$ and 0.11 at $t = 2$. When I also remove this mean at each time, the pressure error of seed 0 drops a lot:

| weighting (seed 0) | relative error of p, as in the table | after removing the mean at each time | share of the squared error from $c(t)$ |
|---|---|---|---|
| NTK | 0.23 | 0.019 | 99.3% |
| RBA | 0.27 | 0.0097 | 99.9% |
| BRDR | 0.049 | 0.023 | 78% |

So for NTK and RBA, almost all of the pressure error is this free function of time. The network did not get the pressure wrong. It picked a different $c(t)$, and the equations allow that. In seed 0, BRDR happened to pick a curve close to 0 (it is also its best seed for $p$), so its share is smaller.

What remains is still about 25 to 40 times the relative velocity error of the same run. It is largest at the two ends of the time range: for NTK, the RMS of the rest is $4.2 \times 10^{-3}$ at $t = 0$, $1.0 \times 10^{-2}$ at $t = 2$, and $0.5$ to $1.7 \times 10^{-3}$ in between. I did not test why.

**A limit.** The saved results keep the full prediction only for seed 0. So I can split the pressure error only for seed 0. For seeds 1 to 4, I expect the same, but I did not check it. A fair pressure test for this problem should remove the mean at each time, or the problem should fix the pressure at one point for all times. I did not change the problem or train again: this post uses only the saved results.

**Point weights.** For seed 0, the RBA and BRDR weights are only a bit larger near $t = 0$: the weight of the first equation for $t < 0.1$ is 1.4 times its mean for RBA and 1.6 times for BRDR. So I do not show a chart.

## 7. Summary

- On the Taylor–Green vortex, all 15 runs find the velocity. The final error of $u$ is $(4.29 \pm 0.43) \times 10^{-4}$ for NTK, $(3.84 \pm 0.91) \times 10^{-4}$ for RBA and $(5.39 \pm 1.72) \times 10^{-4}$ for BRDR. The three are within the seed spread.
- RBA is the best during Adam. L-BFGS helps NTK the most (7.3 times), but this time all three end close together. The loss terms have similar sizes, so NTK keeps the weights near 1.
- For NTK and RBA, the velocity error is largest at the last time $t = 2$, which has no condition.
- The pressure error in the table (0.03 to 0.34) is mostly a function of time alone that the equations cannot see. In seed 0, it is 99% of the squared pressure error for NTK and RBA. After removing it, the pressure error is about 0.01 to 0.02.

**Problem 24** (on Wednesday) is 2D linear elasticity.

The code is in [scripts/posts/pinn/23-taylor-green](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/23-taylor-green): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
