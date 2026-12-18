---
title: "PINNs, Problem 19: Finding the Heat Diffusivity (an Inverse Problem)"
description: "Problem 19 of 30 in my PINN series, and the first inverse problem: learn the diffusivity κ of the heat equation from 512 values of u inside the domain, with no initial or boundary conditions. All 15 runs find κ = 0.1 within 0.05%. The error in u sits at the edges of the domain, where there is no data on one side."
pubDate: 2026-12-18
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, heat equation, inverse problem, parameter estimation]
---

This is Problem 19 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new.

This is the first **inverse problem** in the series. Until now, I knew the equation and asked for the solution. Now I know some values of the solution, and I ask for a number in the equation.

## 1. The problem

The equation is the heat equation from [Problem 5](/blog/2026-11-16-pinn-05-heat/):

$$
u_t = \kappa\,u_{xx}, \qquad x \in (0, 1),\; t \in (0, 1).
$$

But now the diffusivity $\kappa$ is unknown. The true value is $\kappa = 0.1$, and the data comes from the same exact solution as in Problem 5:

$$
\begin{aligned}
u(x, t) ={}& e^{-\kappa\pi^2 t}\,\sin(\pi x) \\
&+ 0.5\,e^{-9 \kappa\pi^2 t}\,\sin(3\pi x).
\end{aligned}
$$

What the network gets:

- **Data:** the exact value of $u$ at 512 random points inside the square $(0, 1) \times (0, 1)$. There is no noise.
- **The equation**, with $\kappa$ as one more trainable number.
- **No initial condition and no boundary condition.** The network is not told $u(x, 0)$, and it is not told that $u = 0$ on the walls.

So the loss has two terms: the equation residual $u_t - \kappa u_{xx}$ at 4,096 points, and the data misfit $u_\theta - u$ at the 512 data points. I write $\kappa = e^{s}$ and train $s$ together with the network weights. This keeps $\kappa$ positive, and a step in $s$ changes $\kappa$ by a fixed ratio. Training starts at $s = 0$, so $\kappa = 1$: ten times too large.

{{fig-solution}}

Is $\kappa$ well defined from this data? Yes. If we knew $u$ everywhere inside, then $\kappa = u_t / u_{xx}$ at every point where $u_{xx} \ne 0$, so one value fits. The PINN does not know $u$ everywhere, only at 512 points. The equation has to fill the gaps. And near the edges of the square, there is data on one side only. We will see this in Section 5.

## 2. What is different from Problem 1

- Two loss terms: the equation at 4,096 random points and the data at 512 random points, both in $(0, 1) \times (0, 1)$. Each seed has its own points, and the three weightings use the same points for the same seed.
- The unknown $s = \log \kappa$ is trained with the network, by Adam and then by L-BFGS, with the same settings.
- The test grid has $101 \times 101$ points in $[0, 1] \times [0, 1]$, as in Problem 5.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same.

## 3. Results

All 15 runs finished without problems. First, the error in $u$:

| weighting | final error of u, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (1.09 ± 0.29)×10⁻⁴ | 8.23×10⁻⁵ – 1.57×10⁻⁴ | 3.4×10⁻³ (1.8×10⁻³ – 2.3×10⁻²) |
| RBA | (1.84 ± 0.76)×10⁻⁴ | 1.18×10⁻⁴ – 2.82×10⁻⁴ | 6.8×10⁻⁴ (3.2×10⁻⁴ – 1.9×10⁻³) |
| BRDR | (3.10 ± 0.89)×10⁻⁴ | 1.60×10⁻⁴ – 3.84×10⁻⁴ | 7.1×10⁻⁴ (6.0×10⁻⁴ – 1.9×10⁻³) |

And the relative error of the learned $\kappa$, $|\kappa_\theta - 0.1| / 0.1$:

| weighting | final, mean ± std | min – max | after Adam only, min – max |
|---|---|---|---|
| NTK | (2.8 ± 2.6)×10⁻⁵ | 3.2×10⁻⁶ – 7.0×10⁻⁵ | 2.4×10⁻⁵ – 7.1×10⁻⁴ |
| RBA | (1.19 ± 0.71)×10⁻⁴ | 3.3×10⁻⁵ – 2.0×10⁻⁴ | 3.9×10⁻⁴ – 1.8×10⁻³ |
| BRDR | (2.0 ± 1.6)×10⁻⁴ | 2.0×10⁻⁶ – 4.2×10⁻⁴ | 4.8×10⁻⁴ – 2.7×10⁻³ |

**All 15 runs find $\kappa$.** The learned values are between 0.099993 and 0.100042, so the worst run is off by 0.042%. NTK has the smallest mean error in both $u$ and $\kappa$. But the spread is large:

- For $u$, NTK and RBA overlap, and RBA and BRDR overlap. NTK and BRDR just miss: the worst NTK seed ($1.57 \times 10^{-4}$) is a little better than the best BRDR seed ($1.60 \times 10^{-4}$).
- For $\kappa$, all three ranges overlap. The single best $\kappa$ is from BRDR seed 4 ($2.0 \times 10^{-6}$).

For comparison, the forward problem (Problem 5, with initial and boundary conditions) ended at $3.0 \times 10^{-5}$ (NTK), $3.8 \times 10^{-5}$ (RBA) and $1.9 \times 10^{-4}$ (BRDR). Here the errors in $u$ are 1.6 to 4.8 times larger. Section 5 shows where the extra error is.

## 4. Training: first find κ, then fit u

The next chart shows the learned $\kappa$ during training (median of 5 seeds).

{{fig-kappa}}

The three methods move $\kappa$ at very different speeds. Here is the step where $\kappa$ first comes within 10% of 0.1, and where the error of $u$ first falls below 0.01 (5 seeds each):

| weighting | κ within 10% | error of u below 0.01 |
|---|---|---|
| RBA | 2,700 – 3,300 | 3,000 – 3,700 |
| NTK | 5,200 – 6,700 | 5,200 – 6,500 |
| BRDR | 9,100 – 11,500 | 9,600 – 12,200 |

The two columns are close. The error of $u$ does not fall while $\kappa$ is wrong. At step 100, every run has an error of $u$ between 0.25 and 0.39, and it stays high until $\kappa$ is close. A network cannot fit the data and an equation with the wrong $\kappa$ at the same time.

{{fig-training}}

Some notes on the speed:

- **RBA is close to the speed limit of Adam.** Adam moves each parameter by about the learning rate per step, at most. With this learning rate and its decay, $s = \log\kappa$ can move by about 2.5 in the first 2,700 steps. Going from $\kappa = 1$ to $\kappa = 0.11$ needs a move of 2.2. So RBA moves $s$ almost every step in the same direction.
- **BRDR waits.** In the first 1,000 steps, the median $\kappa$ moves only from 1 to 0.976. Then it speeds up and reaches 0.1 near step 12,000. I did not find the reason in the saved logs. At step 100, the equation and data residuals of BRDR are about the same size as those of RBA, but RBA's $\kappa$ already moves much faster.
- **NTK** is in between. NTK gives the data term 104 to 247 times the weight of the equation term at the start, and 21 to 44 times at the end.

After Adam, all three are close to $\kappa = 0.1$ (within 0.27%). L-BFGS still makes the error in $\kappa$ smaller: the median falls 8.5 times for NTK, 14 times for RBA and 7.5 times for BRDR (one NTK seed gets slightly worse). For $u$, L-BFGS cuts the median error of NTK by 33 times, of RBA by 4.9 times and of BRDR by 2.2 times. As in earlier problems ([Problem 5](/blog/2026-11-16-pinn-05-heat/), [Problem 17](/blog/2026-12-14-pinn-17-variable-diffusion/)), NTK has the highest error at the end of Adam (it rises from about $5 \times 10^{-4}$ at step 13,700 to $2 \times 10^{-3}$) and gains the most from L-BFGS.

The weight of the data term also differs. At the end, the mean data weight divided by the mean equation weight is 21 to 44 for NTK, 1.6 to 2.2 for RBA, and 0.55 to 0.80 for BRDR. BRDR is the only one that gives the data less weight than the equation. It also has the largest final data residual (RMS $5.9 \times 10^{-5}$ to $1.3 \times 10^{-4}$, against $1.8$ to $4.0 \times 10^{-5}$ for NTK and $2.9$ to $7.8 \times 10^{-5}$ for RBA). This is the same pattern as in Problem 5, where BRDR gave the initial and boundary conditions a small weight and fitted them loosely.

## 5. The error is at the edges

Where is the error in $u$? Here is the error of seed 0 on the test grid.

{{fig-error}}

In all three maps, the darkest parts touch the edges of the square: the walls $x = 0$ and $x = 1$, the start $t = 0$, and the end $t = 1$. The next chart makes this clear. It groups the test points by their distance to the nearest edge.

{{fig-edge}}

For seed 0:

| weighting | RMS error on the edges | RMS error at distance ≥ 0.1 | share of squared error within 0.1 of an edge |
|---|---|---|---|
| NTK | 2.1×10⁻⁴ | 8.0×10⁻⁶ | 98% |
| RBA | 4.6×10⁻⁴ | 3.6×10⁻⁵ | 95% |
| BRDR | 4.6×10⁻⁴ | 5.3×10⁻⁵ | 92% |

The band within 0.1 of an edge holds 37% of the test points but 92% to 98% of the squared error. Away from the edges, the error is 9 (BRDR) to 26 (NTK) times smaller than on the edges.

Why the edges? Nothing ties the network down there. In Problem 5, the initial condition fixed $u$ on $t = 0$ and the boundary condition fixed $u = 0$ on the walls. Here there are only the data points, and they are inside. For seed 0, 106 of the 512 data points are within 0.05 of an edge, and only 20 have $t < 0.05$. At an edge point, all data lies on one side. So the network has to extrapolate, and the equation alone does not fix the values there. For example, the exact solution is 0 on the walls, but the predictions of seed 0 are off there by RMS $1.5 \times 10^{-4}$ (NTK) to $4.2 \times 10^{-4}$ (BRDR), and by up to $2.0 \times 10^{-3}$.

The error in $\kappa$ is much smaller than the error in $u$ on the edges. $\kappa$ is one number for the whole square, and the inside, where the fit is good, decides it.

## 6. Summary

- This is the first inverse problem: find $\kappa$ in $u_t = \kappa u_{xx}$ from 512 exact values of $u$, with no initial or boundary conditions. Training starts at $\kappa = 1$, ten times too large.
- All 15 runs find $\kappa$: the learned values are between 0.099993 and 0.100042. NTK has the smallest mean error ($2.8 \times 10^{-5}$), but the three ranges overlap.
- The final errors in $u$ are $1.1 \times 10^{-4}$ (NTK), $1.8 \times 10^{-4}$ (RBA) and $3.1 \times 10^{-4}$ (BRDR). NTK and BRDR do not overlap, but just barely.
- The error in $u$ falls only after $\kappa$ is close to 0.1. RBA gets there first (about 3,000 steps), then NTK (about 6,000), then BRDR (about 10,000).
- 92% to 98% of the squared error in $u$ is within 0.1 of an edge, where the network has data on one side only. Away from the edges, the error is 9 to 26 times smaller than on the edges (seed 0).

**Problem 20** (on Monday) is the second inverse problem: finding the damping and the stiffness of the oscillator from [Problem 3](/blog/2026-11-11-pinn-03-oscillator/).

The code is in [scripts/posts/pinn/19-inverse-heat](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/19-inverse-heat): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
