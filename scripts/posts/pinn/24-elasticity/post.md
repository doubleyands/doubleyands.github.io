---
title: "PINNs, Problem 24: 2D Linear Elasticity"
description: "Problem 24 of 30 in my PINN series: a square plate with fixed edges that bends under a body force (the Navier–Cauchy equations). All 15 runs find the displacement. NTK reaches an error of 3.2e-5, BRDR 2.8e-4 and RBA 7.9e-4, and the three ranges do not overlap. The order follows the boundary residual."
pubDate: 2026-12-30
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, linear elasticity, Navier–Cauchy equations]
---

This is Problem 24 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

The last three problems were about flow. This one is about a solid: a thin square plate that moves a little when a force acts on it.

## 1. The problem

The plate is the unit square $0 \le x, y \le 1$. The network has two outputs: the displacement $\mathbf{u} = (u_1, u_2)$, so how far each point of the plate moves along $x$ and along $y$. For a small displacement, it follows the equations of linear elasticity (the Navier–Cauchy equations):

$$
\mu\, \Delta \mathbf{u} + (\lambda + \mu)\, \nabla (\nabla \cdot \mathbf{u}) + \mathbf{f} = 0 .
$$

Here $\lambda = 1$ and $\mu = 0.5$ are the two Lamé constants of the material, and $\mathbf{f}$ is a force on every point of the plate (a body force). Written out, the two equations are

$$
\begin{aligned}
\mu \left(u_{1,xx} + u_{1,yy}\right) + (\lambda + \mu)\left(u_{1,xx} + u_{2,xy}\right) + f_1 &= 0, \\
\mu \left(u_{2,xx} + u_{2,yy}\right) + (\lambda + \mu)\left(u_{1,xy} + u_{2,yy}\right) + f_2 &= 0 .
\end{aligned}
$$

All four edges are held fixed: $\mathbf{u} = 0$ on the boundary.

I chose the exact solution first and then computed the force $\mathbf{f}$ from the equations:

$$
u_1 = \sin(\pi x)\sin(\pi y), \qquad u_2 = \tfrac{1}{2}\sin(2\pi x)\sin(\pi y).
$$

{{fig-solution}}

Why can this be hard for a PINN?

- **The two outputs are coupled.** The term $\nabla(\nabla \cdot \mathbf{u})$ puts $u_{2,xy}$ into the first equation and $u_{1,xy}$ into the second one. So a wrong $u_2$ also makes the first equation wrong.
- **The loss terms have very different sizes.** At the first step, the mean squared residual of the two equations is 160 to 640. The boundary term is only 0.067 to 0.31, so in each run the equation terms are 500 to 4,600 times larger. The force is large (it has $\pi^2$ in it), and the network starts near 0, which is already close to the boundary condition.

What makes it easy: the solution is smooth, the domain is a square, and the boundary condition is simply 0.

## 2. What is different from Problem 1

- There are three loss terms: the two equations at 4,096 random points in the square (the same points for both), and the boundary condition at 512 points on the four edges. Each seed has its own points.
- NTK gives one weight to each of the three terms. RBA and BRDR give one weight to each point of each term.
- The test grid has $101 \times 101$ evenly spaced points (spacing 0.01).
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

Final error of $u_1$:

| weighting | final error of u₁, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (3.18 ± 0.92)×10⁻⁵ | 2.37×10⁻⁵ – 4.62×10⁻⁵ | 2.2×10⁻³ (4.5×10⁻⁴ – 8.4×10⁻³) |
| RBA | (7.94 ± 0.66)×10⁻⁴ | 7.20×10⁻⁴ – 8.93×10⁻⁴ | 4.3×10⁻³ (2.8×10⁻³ – 9.5×10⁻³) |
| BRDR | (2.81 ± 0.42)×10⁻⁴ | 2.36×10⁻⁴ – 3.23×10⁻⁴ | 1.7×10⁻³ (1.4×10⁻³ – 5.4×10⁻³) |

Final error of $u_2$:

| weighting | final error of u₂, mean ± std | min – max |
|---|---|---|
| NTK | (5.89 ± 0.97)×10⁻⁵ | 4.61×10⁻⁵ – 7.05×10⁻⁵ |
| RBA | (1.47 ± 0.42)×10⁻³ | 1.14×10⁻³ – 2.21×10⁻³ |
| BRDR | (5.43 ± 0.97)×10⁻⁴ | 4.04×10⁻⁴ – 6.56×10⁻⁴ |

All 15 runs finished without problems.

- **NTK is the most accurate, then BRDR, then RBA, and no two ranges overlap.** For $u_1$, the worst NTK seed ($4.6 \times 10^{-5}$) is better than the best BRDR seed ($2.4 \times 10^{-4}$), and the worst BRDR seed ($3.2 \times 10^{-4}$) is better than the best RBA seed ($7.2 \times 10^{-4}$). The same holds for $u_2$. NTK is about 9 times better than BRDR and 25 times better than RBA.
- **The relative error of $u_2$ is about twice that of $u_1$.** This is because $u_2$ is half as large (RMS size 0.25, against 0.50 for $u_1$). In seed 0, the RMS error of the two parts is about the same (for NTK $1.7 \times 10^{-5}$ and $1.6 \times 10^{-5}$).
- **L-BFGS helps NTK the most.** It cuts the median error of $u_1$ by 71 times for NTK, but only by 5.6 times for RBA and 6.0 times for BRDR. After Adam, the three are close and their ranges overlap.

## 4. Training

{{fig-training}}

- **NTK is very fast at first.** In all 5 seeds, the error of $u_1$ is below $10^{-3}$ by step 700 to 1,400. The smoothed median is lowest at step 2,600 ($6.3 \times 10^{-4}$).
- Then NTK goes **back up**, to about $10^{-2}$ near step 8,000, and it ends Adam at $4.5 \times 10^{-3}$ (smoothed median). Its raw error also jumps: in each run, the error grows more than 10 times from one log to the next 5 to 13 times during Adam. We saw an NTK rise in the middle of Adam in [Problem 11](/blog/2026-11-30-pinn-11-heat-2d/) and [Problem 21](/blog/2026-12-23-pinn-21-poiseuille/) too.
- **RBA and BRDR are slow at first.** They reach 0.01 only at step 2,300 to 4,000 (RBA) and 1,400 to 3,000 (BRDR). But they keep going down. BRDR is the lowest from about step 4,000 to the end of Adam ($1.6 \times 10^{-3}$).
- **L-BFGS flips the order.** In its first 100 iterations, NTK falls from $4.5 \times 10^{-3}$ to $8.5 \times 10^{-5}$. RBA and BRDR go down slowly, by about 6 times in all. The same flip happened in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/) and [Problem 22](/blog/2026-12-25-pinn-22-kovasznay/).

## 5. Where the error is

Here are the final RMS residuals of each term (range over 5 seeds), and the final weight of the boundary term divided by the weight of the first equation:

| weighting | first equation | second equation | boundary | boundary weight / first equation |
|---|---|---|---|---|
| NTK | 1.8×10⁻³ – 2.0×10⁻³ | 1.6×10⁻³ – 2.0×10⁻³ | 3.1×10⁻⁵ – 4.6×10⁻⁵ | 471 – 850 |
| RBA | 1.1×10⁻³ – 1.5×10⁻³ | 1.1×10⁻³ – 1.3×10⁻³ | 6.6×10⁻⁴ – 9.0×10⁻⁴ | 1.37 – 1.54 |
| BRDR | 1.2×10⁻³ – 1.3×10⁻³ | 1.1×10⁻³ – 1.3×10⁻³ | 2.5×10⁻⁴ – 3.5×10⁻⁴ | 12.3 – 18.5 |

(For RBA, the weight is the mean multiplier $\lambda$; the loss uses $\lambda^2$.)

RBA and BRDR meet the two equations a bit better than NTK. But the boundary is different. NTK gives the boundary term 470 to 850 times the weight of the first equation, and its boundary residual is about 8 times smaller than for BRDR and 20 times smaller than for RBA. BRDR also gives the boundary more weight (12 to 18 times), and RBA gives it only a little more weight than the equations. The final error has the same order as the boundary residual: NTK lowest, then BRDR, then RBA. This is the same story as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/) (2D Poisson) and [Problem 17](/blog/2026-12-14-pinn-17-variable-diffusion/).

{{fig-error}}

{{fig-wall}}

For seed 0:

| weighting | RMS error of u₁, on the boundary | farther than 0.1 from it | share of squared error of u₁ within 0.1 of the boundary |
|---|---|---|---|
| NTK | 3.4×10⁻⁵ | 9.2×10⁻⁶ | 81% |
| RBA | 6.0×10⁻⁴ | 3.4×10⁻⁴ | 54% |
| BRDR | 3.0×10⁻⁴ | 9.7×10⁻⁵ | 76% |

The strip within 0.1 of the boundary is 36% of the test grid. For all three, the error is largest on the edges and gets smaller toward the center. For $u_2$, the strip holds even more of the squared error (90%, 84% and 88%). So most of the error comes from the boundary: the network does not hit $\mathbf{u} = 0$ exactly on the edges, and that miss goes some way into the plate. For RBA, the error stays large farther inside too (only about 5 times smaller at the center than on the edges).

**Point weights.** For seed 0, the RBA equation weights are almost flat (0.9 to 1.1 times their mean at every distance from the edges). The BRDR weight of the first equation is 1.7 times its mean within 0.05 of an edge and 0.7 to 0.9 times farther inside. So the point weights move little weight toward the edges, and I do not show a chart.

## 6. Summary

- On 2D linear elasticity, all 15 runs find the displacement. The final error of $u_1$ is $(3.18 \pm 0.92) \times 10^{-5}$ for NTK, $(2.81 \pm 0.42) \times 10^{-4}$ for BRDR and $(7.94 \pm 0.66) \times 10^{-4}$ for RBA. No two ranges overlap.
- The equation terms start 500 to 4,600 times larger than the boundary term. NTK gives the boundary 470 to 850 times more weight and has the smallest boundary residual. The error order follows the boundary residual, as in the 2D Poisson problem.
- NTK is fast at first, goes back up during Adam, and L-BFGS cuts its error by 71 times. BRDR has the lowest median at the end of Adam, but not at the end.
- The coupling between $u_1$ and $u_2$ did not make this problem hard. The hard part, as in Problem 9, is to meet the boundary condition well.

**Problem 25** (on Friday) is the Lotka–Volterra equations: two animal populations, a predator and its prey.

The code is in [scripts/posts/pinn/24-elasticity](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/24-elasticity): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
