---
title: "PINNs, Problem 17: Diffusion with a Variable Coefficient"
description: "Problem 17 of 30 in my PINN series: steady diffusion on the unit square, where the coefficient k changes from 0.1 to 1.9. NTK reaches 1.1e-5, about 15 times better than RBA and BRDR (1.6e-4 and 1.7e-4). As in the 2D Poisson problem, the RBA and BRDR error comes from the walls. The small-k parts show up only in the NTK error."
pubDate: 2026-12-14
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, diffusion equation, variable coefficient, boundary conditions]
---

This is Problem 17 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

This problem is close to Problem 9 (the 2D Poisson equation). The new part is a coefficient that changes from place to place.

## 1. The problem

Steady diffusion on the unit square, with $u = 0$ on the four walls:

$$
-\nabla \cdot \big(k(x, y)\, \nabla u\big) = f, \qquad (x, y) \in (0, 1)^2.
$$

The coefficient $k$ is the diffusivity. Think of heat in a plate made of different materials: where $k$ is large, heat moves easily, and where $k$ is small, it moves slowly. Here

$$
k(x, y) = 1 + 0.9 \sin 2\pi x \,\sin 2\pi y,
$$

so $k$ goes from 0.1 to 1.9. It has two high spots, at $(0.25, 0.25)$ and $(0.75, 0.75)$, and two low spots, at $(0.25, 0.75)$ and $(0.75, 0.25)$. The largest $k$ is 19 times the smallest.

I choose $f$ so that the exact solution is known: $u = \sin \pi x \,\sin \pi y$. Then

$$
\begin{aligned}
f &= -k\,(u_{xx} + u_{yy}) - \nabla k \cdot \nabla u \\
&= 2\pi^2 k\, u - \nabla k \cdot \nabla u.
\end{aligned}
$$

On the test grid, $f$ goes from about −13.7 to 31.7.

{{fig-solution}}

Why can this be hard for a PINN?

- **The equation is weak where $k$ is small.** Near a low spot, the equation is about $0.1 \times$ (second derivatives of $u$) plus a term with $\nabla k$. So the same error in $u$ makes a smaller equation residual there. The loss sees this part less.
- **The two terms have very different sizes.** This is the same as in Problem 9. At the first step, the mean squared equation residual is 73 to 400, and the wall one is 0.09 to 0.28.

The exact $u$ itself is simple: one smooth bump. Unlike Problem 9, there is no fast ripple.

## 2. What is different from Problem 1

- There are two loss terms: the equation at 4,096 random points in the square, and the wall condition at 512 points (128 on each wall). Each seed has its own points. This is the same as Problem 9.
- The test grid has $101 \times 101$ evenly spaced points in $[0, 1]^2$.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (1.11 ± 0.22)×10⁻⁵ | 8.16×10⁻⁶ – 1.36×10⁻⁵ | 9.3×10⁻⁴ (3.7×10⁻⁴ – 9.6×10⁻³) |
| RBA | (1.63 ± 0.40)×10⁻⁴ | 1.21×10⁻⁴ – 2.07×10⁻⁴ | 5.9×10⁻⁴ (4.6×10⁻⁴ – 1.1×10⁻³) |
| BRDR | (1.66 ± 0.35)×10⁻⁴ | 1.09×10⁻⁴ – 2.00×10⁻⁴ | 5.6×10⁻⁴ (4.6×10⁻⁴ – 1.0×10⁻²) |

All 15 runs finished without problems.

- **NTK is the best by far.** Its worst seed ($1.36 \times 10^{-5}$) is about 8 times better than the best RBA or BRDR seed ($1.1 \times 10^{-4}$). The mean is about 15 times lower.
- **RBA and BRDR are within the seed spread** of each other.
- **After Adam only, the order is different.** RBA and BRDR have a lower median than NTK. Then L-BFGS cuts the median error by 82 times for NTK, but only by 4.0 times for RBA and 3.3 times for BRDR. This is the same story as in Problem 9.
- The varying coefficient did not make the problem hard. All three methods do better here than on Problem 9 (NTK $2.3 \times 10^{-5}$, RBA and BRDR about $6 \times 10^{-4}$ there). But the two exact solutions are different, so this is not a clean test of $k$.

## 4. Training

{{fig-training}}

- **NTK** is very fast at first. All seeds are below error 0.01 by step 100, and below 0.001 between steps 400 and 1,200. The smoothed median is lowest near step 3,700 ($2.8 \times 10^{-4}$). Then it goes back up, to about $2 \times 10^{-3}$ to $6 \times 10^{-3}$ from step 5,000, and comes down only to about $1 \times 10^{-3}$ to $2 \times 10^{-3}$ near the end of Adam. The raw error is very jumpy: between two logs (100 steps), it jumps up by more than 10 times 25 to 36 times per seed. Each seed reaches about $6 \times 10^{-5}$ at some step during Adam, but the error at the end of Adam is $3.7 \times 10^{-4}$ to $9.6 \times 10^{-3}$. We saw the same rise in [Problem 5](/blog/2026-11-16-pinn-05-heat/), [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/) and [Problem 12](/blog/2026-12-02-pinn-12-klein-gordon/).
- **RBA and BRDR** are slower at first (below 0.001 between steps 6,000 and 11,200), but they keep improving during Adam. From about step 5,700, both are below NTK (smoothed median). They end Adam near $6 \times 10^{-4}$.
- **L-BFGS** then changes the order. NTK falls to about $1.1 \times 10^{-5}$. RBA and BRDR fall only to about $1.5 \times 10^{-4}$ to $1.7 \times 10^{-4}$.

## 5. Where the error is

Here are the final RMS residuals of each term (range over 5 seeds):

| weighting | equation | walls | final error |
|---|---|---|---|
| NTK | 1.5×10⁻³ – 1.7×10⁻³ | 9.8×10⁻⁶ – 1.9×10⁻⁵ | 8.2×10⁻⁶ – 1.4×10⁻⁵ |
| RBA | 6.9×10⁻⁴ – 9.4×10⁻⁴ | 1.5×10⁻⁴ – 2.4×10⁻⁴ | 1.2×10⁻⁴ – 2.1×10⁻⁴ |
| BRDR | 5.1×10⁻⁴ – 8.6×10⁻⁴ | 1.0×10⁻⁴ – 2.1×10⁻⁴ | 1.1×10⁻⁴ – 2.0×10⁻⁴ |

Again, RBA and BRDR fit the equation **better** than NTK: their equation residual is 0.34 to 0.58 times that of NTK with the same seed. But their wall residual is 7 to 21 times larger. The final error follows the wall residual, not the equation residual.

The color maps show the error of seed 0 on the whole square.

{{fig-error}}

All three maps are darkest along the walls. The thin light lines are where the error changes sign. The next chart shows the RMS error against the distance to the nearest wall.

{{fig-wall}}

- On the walls (distance 0), the RMS error of seed 0 is $2.0 \times 10^{-5}$ for NTK, $2.4 \times 10^{-4}$ for RBA and $1.9 \times 10^{-4}$ for BRDR. On the wall the exact $u$ is 0, so this is the wall residual.
- Moving away from the walls, the error falls. At the center, it is $1.0 \times 10^{-6}$ for NTK, $4.6 \times 10^{-5}$ for RBA and $2.0 \times 10^{-5}$ for BRDR.
- The points within 0.1 of a wall are 37% of the test grid. They hold 87% (NTK), 83% (RBA) and 83% (BRDR) of the squared error.

So, as in Problem 9, the walls set the error. The weights explain it in the same way:

- **NTK** gives the wall term 580 to 1,010 times the equation weight at the end (370 to 770 times at step 1,000). This fills the gap between the sizes of the two terms.
- **RBA** gives the wall points only 1.8 to 2.1 times the mean equation weight, and **BRDR** 1.8 to 3.2 times.

## 6. Does the small $k$ matter?

The walls hide everything else for RBA and BRDR. So I look only at the points at least 0.1 from every wall, and group them by the value of $k$ at the point.

{{fig-k}}

- For **NTK**, the error is $7.5 \times 10^{-6}$ where $k$ is below 0.3, and $3.2 \times 10^{-6}$ where $k$ is between 0.3 and 0.5. Where $k$ is above 0.9, it is only $1.1 \times 10^{-6}$ to $1.7 \times 10^{-6}$. So the small-$k$ parts have about 5 times more error. This fits the idea from Section 1: the equation holds $u$ more weakly there.
- For **RBA and BRDR**, the error is between $2.9 \times 10^{-5}$ and $6.7 \times 10^{-5}$ for every value of $k$, with no clear trend. Here the error that comes in from the walls is much larger than the small-$k$ effect.

The point weights (seed 0) react to $k$ in different ways. BRDR gives larger equation weights where $k$ is small: 2.1 times the mean where $k < 0.3$, and 0.48 times where $k > 1.7$. RBA does a little of the opposite: 0.74 and 1.10. But the inside error of the two methods is about the same, and it does not follow these weights. So I do not show a weight chart. This is one seed only.

## 7. Summary

- On steady diffusion with $k$ from 0.1 to 1.9, NTK reaches $(1.11 \pm 0.22) \times 10^{-5}$. RBA reaches $(1.63 \pm 0.40) \times 10^{-4}$ and BRDR $(1.66 \pm 0.35) \times 10^{-4}$. NTK is about 15 times better, and the ranges do not overlap.
- After Adam alone, RBA and BRDR are a little better than NTK. L-BFGS cuts the NTK error by 82 times, but the others only by 3 to 4 times.
- As in Problem 9, the RBA and BRDR error comes from the walls. They fit the equation better than NTK, but the wall worse. NTK gives the wall term about 600 to 1,000 times the equation weight.
- The small-$k$ parts have about 5 times more error, but only NTK is accurate enough to show it.

**Problem 18** (on Wednesday) is the Euler–Bernoulli beam: a cantilever with a fourth derivative.

The code is in [scripts/posts/pinn/17-variable-diffusion](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/17-variable-diffusion): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
