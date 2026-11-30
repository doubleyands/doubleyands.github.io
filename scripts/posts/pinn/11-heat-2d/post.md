---
title: "PINNs, Problem 11: The 2D Heat Equation"
description: "Problem 11 of 30 in my PINN series: the heat equation on the unit square, with time. NTK and RBA both reach about 2.9e-4, and their ranges overlap. BRDR is about 2.5 times worse, because it fits the start loosely. At the end, the error is mostly a thin band along the walls."
pubDate: 2026-11-30
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, heat equation]
---

This is Problem 11 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

[Problem 5](/blog/2026-11-16-pinn-05-heat/) was the heat equation on a line. This time it is the same equation on a square. So the network has three inputs: $x$, $y$ and $t$.

## 1. The problem

The heat equation on the unit square:

$$
u_t = a\,(u_{xx} + u_{yy}), \qquad a = 0.1,
$$

for $(x, y) \in (0, 1)^2$ and $t \in (0, 1]$. The four walls are held at zero, $u = 0$. The start is made of two modes:

$$
\begin{aligned}
u(x, y, 0) ={}& \sin(\pi x)\sin(\pi y) \\
&+ 0.5\,\sin(2\pi x)\sin(2\pi y).
\end{aligned}
$$

Each mode decays on its own, so the exact solution is

$$
\begin{aligned}
u ={}& e^{-2a\pi^2 t}\,\sin(\pi x)\sin(\pi y) \\
&+ 0.5\,e^{-8a\pi^2 t}\,\sin(2\pi x)\sin(2\pi y).
\end{aligned}
$$

By $t = 1$, the first mode is down to $e^{-2a\pi^2} \approx 0.14$ of its start, and the second mode is almost gone ($e^{-8a\pi^2} \approx 0.0004$).

{{fig-solution}}

Why is this easy or hard?

- **It is smooth.** The solution has no sharp parts, so it is a good problem for a smooth network.
- **The solution gets small.** The RMS of $u$ over the square falls from 0.55 at $t = 0$ to 0.068 at $t = 1$. An error of the same size counts 8 times more at the end, relative to $u$.
- **There are three loss terms.** The equation, the start ($t = 0$) and the walls. At the first step, the mean squared residuals are 1.7 to 3.1 for the equation, 0.37 to 1.5 for the start and 0.06 to 0.66 for the walls. So the sizes are not very far apart.

## 2. What is different from Problem 1

- The equation term uses 8,192 random points in the space–time box. The start uses 1,024 random points at $t = 0$, and the walls use 1,024 random points on the four side faces (256 on each). Each seed has its own points.
- The test points are a $41 \times 41$ grid in space at 11 times $t = 0, 0.1, \dots, 1$: 18,491 points.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (2.93 ± 0.28)×10⁻⁴ | 2.52×10⁻⁴ – 3.29×10⁻⁴ | 9.4×10⁻³ (3.0×10⁻³ – 2.1×10⁻²) |
| RBA | (2.81 ± 0.19)×10⁻⁴ | 2.53×10⁻⁴ – 3.02×10⁻⁴ | 6.4×10⁻⁴ (5.5×10⁻⁴ – 9.1×10⁻³) |
| BRDR | (7.2 ± 2.8)×10⁻⁴ | 4.02×10⁻⁴ – 1.06×10⁻³ | 1.09×10⁻³ (8.7×10⁻⁴ – 1.9×10⁻³) |

All 15 runs finished without problems.

- **NTK and RBA are the same.** Their ranges overlap, so the difference is within the seed spread. Both have a very small spread.
- **BRDR is worse.** Its best seed ($4.02 \times 10^{-4}$) is worse than the worst NTK seed ($3.29 \times 10^{-4}$) and the worst RBA seed ($3.02 \times 10^{-4}$). Its mean is about 2.5 times higher.
- **L-BFGS matters most for NTK.** It cuts the median error by 32 times for NTK, by 2.2 times for RBA and by 1.4 times for BRDR.
- This is the same order as in Problem 5 (NTK ≈ RBA, then BRDR), but all three are worse here. In 1D, NTK reached $3.0 \times 10^{-5}$, RBA $3.8 \times 10^{-5}$ and BRDR $1.9 \times 10^{-4}$. So in 2D, the errors are 7 to 10 times higher for NTK and RBA, and about 4 times higher for BRDR, with the same network and training.

## 4. Training

{{fig-training}}

- **NTK** is the fastest at first. All seeds are below error 0.01 by step 1,000. Its smoothed median reaches about $3 \times 10^{-3}$ near step 4,000. Then it goes back up, and it stays between about $3 \times 10^{-3}$ and $1.1 \times 10^{-2}$ until the end of Adam. The raw error jumps a lot. For each seed, the best error during Adam is $8.4 \times 10^{-4}$ to $1.2 \times 10^{-3}$, but the error at the last Adam step is $3.0 \times 10^{-3}$ to $2.1 \times 10^{-2}$. Then L-BFGS takes it down to about $2.9 \times 10^{-4}$. NTK did the same in Problem 5.
- **RBA** is slow at first, but it keeps falling during all of Adam. All seeds are below $10^{-3}$ by step 10,100. It ends Adam with the lowest median ($6.4 \times 10^{-4}$). One seed jumps up near the end of Adam ($9.1 \times 10^{-3}$ at the last Adam step), but L-BFGS fixes it.
- **BRDR** stays close to RBA during Adam and ends Adam near $10^{-3}$. L-BFGS helps only a little.

## 5. Where the error is

The first chart shows the RMS error of seed 0 over the square at each test time.

{{fig-time}}

- **NTK and RBA**: the error is about $10^{-4}$ at the start and at the end, and lower in the middle (about $4 \times 10^{-5}$). The absolute error does not grow with time. But $u$ gets smaller, so the relative error at $t = 1$ is about $2 \times 10^{-3}$, 9 to 13 times more than at $t = 0$.
- **BRDR** is higher at all times, and most of all at the start: $4.5 \times 10^{-4}$ at $t = 0$. For seed 0, 39% of the squared error is at $t = 0$.

The color maps show the error of seed 0 at the start and at the end. The thin light lines are where the error changes sign.

{{fig-error}}

- **At $t = 0$**, the BRDR map is darker over the whole square. Inside the square (more than 0.1 from a wall), its RMS error is $4.2 \times 10^{-4}$, against $5.4 \times 10^{-5}$ for NTK and $5.1 \times 10^{-5}$ for RBA. So BRDR does not fit the start well.
- **At $t = 1$**, the darkest parts of all three maps are thin bands along the walls. The band within 0.1 of a wall holds 39% of the test points, but 94% to 98% of the squared error. The largest values are on the walls, often at a corner. For NTK and RBA, the largest error ($1.4 \times 10^{-3}$ and $1.8 \times 10^{-3}$) is at the corner $(0, 1)$ at $t = 1$.

So late in time, the error is mostly a wall error. The solution there is almost zero, and the network does not hold it at exactly zero. The final RMS wall residual is $8.7 \times 10^{-5}$ to $1.1 \times 10^{-4}$ for NTK and $1.0 \times 10^{-4}$ to $1.2 \times 10^{-4}$ for RBA. This is about the size of the RMS error at $t = 1$.

## 6. Why BRDR is worse

The final RMS residuals of each term (range over 5 seeds):

| weighting | equation | start | walls |
|---|---|---|---|
| NTK | 7.5×10⁻⁴ – 8.8×10⁻⁴ | 6.3×10⁻⁵ – 7.6×10⁻⁵ | 8.7×10⁻⁵ – 1.1×10⁻⁴ |
| RBA | 4.6×10⁻⁴ – 5.1×10⁻⁴ | 6.1×10⁻⁵ – 8.4×10⁻⁵ | 1.0×10⁻⁴ – 1.2×10⁻⁴ |
| BRDR | 3.6×10⁻⁴ – 7.1×10⁻⁴ | 1.2×10⁻⁴ – 5.0×10⁻⁴ | 2.1×10⁻⁴ – 4.4×10⁻⁴ |

BRDR has the smallest equation residual, but its start and wall residuals are larger. For the same seed, its start residual is 1.4 to 7.4 times that of NTK or RBA, and its wall residual 2.0 to 4.2 times. The seeds show the same link. The two best BRDR seeds ($4.0 \times 10^{-4}$ and $4.6 \times 10^{-4}$) have start residuals of $1.2$ to $1.3 \times 10^{-4}$. The other three ($8.1 \times 10^{-4}$ to $1.06 \times 10^{-3}$) have $3.8$ to $5.0 \times 10^{-4}$.

The weights explain this:

- **NTK** gives the start and the walls 8 to 12 times the equation weight, both at step 1,000 and at the end.
- **RBA** gives the start points 1.8 to 1.9 times the mean equation weight at the end, and the wall points 1.5 to 1.7 times.
- **BRDR** gives them only 0.22 to 0.35 times the mean equation weight at the end. At step 1,000, the ratio was still 0.8 to 1.8, so it falls during training. This is the same as in Problem 5, where it was 0.17 to 0.38.

So BRDR puts most of its weight on the equation, and it fits the start and the walls loosely. For the heat equation, the start decides the whole solution. The rough part of an error at $t = 0$ decays fast. But its smooth part decays only as fast as the first mode of the solution. So part of the error stays.

For seed 0, the point weights also move in time, but in opposite ways. RBA gives the equation points with $t < 0.1$ about 1.7 times the mean, and those with $t > 0.6$ about 0.8 times. BRDR does the opposite: 0.6 times for $t < 0.1$ and 1.4 times for $t > 0.6$. I did not test whether this matters.

## 7. Summary

- On the 2D heat equation, NTK reaches $(2.93 \pm 0.28) \times 10^{-4}$ and RBA $(2.81 \pm 0.19) \times 10^{-4}$. The difference is within the seed spread. BRDR reaches $(7.2 \pm 2.8) \times 10^{-4}$, and every BRDR seed is worse than every NTK and RBA seed.
- NTK is unstable during Adam, as in Problem 5. Its error at the end of Adam is up to $2 \times 10^{-2}$. L-BFGS cuts it by 32 times (median).
- At the end, most of the error sits in a thin band along the walls, where the solution is close to zero. The relative error at $t = 1$ is about 10 times the one at $t = 0$, because $u$ itself gets small.
- BRDR gives the start and the walls only 0.22 to 0.35 times the equation weight. So it fits the start loosely, and that error stays in the solution.
- Going from 1D to 2D made NTK and RBA 7 to 10 times worse and BRDR about 4 times worse, with the same network and training.

**Problem 12** (on Wednesday) is the Klein–Gordon equation.

The code is in [scripts/posts/pinn/11-heat-2d](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/11-heat-2d): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
