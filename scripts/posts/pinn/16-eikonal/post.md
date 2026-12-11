---
title: "PINNs, Problem 16: The Eikonal Equation"
description: "Problem 16 of 30 in my PINN series: the travel time of a wave from a point source. This is the first clear failure. All 15 runs push the equation residual down to about 1e-7, but the error stays between 0.5 and 1.6. The networks find a different, smooth solution of the same equation."
pubDate: 2026-12-11
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, eikonal equation, travel time, failure case]
---

This is Problem 16 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

Until now, every problem was solved in the end, at least by one method. This one is not. **All 15 runs fail.** But the loss says they all succeed. This post is about that gap.

## 1. The problem

A wave starts at a point $s$ at time 0. It spreads out with speed $c$. The first time it reaches the point $\mathbf{x}$ is the travel time $T(\mathbf{x})$. It solves the **eikonal equation**

$$
c(\mathbf{x})^2 \, |\nabla T|^2 = 1, \qquad T(s) = 0.
$$

The domain is the unit square $(0, 1)^2$. The speed grows with height, $c = 1 + y$, and the source is $s = (0.5, 0.25)$. For a speed that grows linearly like this, there is an exact formula:

$$
T(\mathbf{x}) = \operatorname{arccosh}\!\left(1 + \frac{|\mathbf{x} - s|^2}{2\, c(s)\, c(\mathbf{x})}\right).
$$

So $T$ is 0 at the source and grows in every direction. It grows more slowly upward, because the wave is faster there. Its largest value on the square is 0.56, at the two top corners.

Why is this hard?

- **The solution has a sharp tip.** Near the source, $T$ looks like a cone: $T \approx |\mathbf{x} - s| / c(s)$. The gradient jumps at the tip. A network with tanh is smooth, so it cannot make this tip exactly. I saw a similar issue at the corner of [Problem 10](/blog/2026-11-27-pinn-10-l-shape/).
- **The equation does not pick one answer.** This is the bigger problem. The only condition is one value, $T(s) = 0$. Many functions satisfy the equation and this value. A 1D example: $|T'| = 1$ with $T(0) = 0$ is solved by $T = |x|$, but also by $T = x$ and $T = -x$. The travel time is $|x|$, with a tip. The other two are smooth straight lines. In 2D it is the same: a smooth wave front that passes the source at time 0 also solves the equation. The travel time is a special solution. In math, an extra rule picks it (it is called the viscosity solution). The PINN loss does not know this rule.

I put this problem in the series as a case where I expected trouble.

## 2. What is different from Problem 1

- There are two loss terms: the equation at 4,096 random points in the square, and the source value at the one point $s$. Each seed has its own random points. The source point is the same for all seeds.
- The test grid has $101 \times 101$ evenly spaced points in $[0, 1]^2$ (spacing 0.01).
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

A note on the numbers. The error is the relative L2 error, as in all posts. The function $T = 0$ has an error of exactly 1. So an error near 1 means the network is no better than guessing zero everywhere.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | 1.14 ± 0.26 | 0.97 – 1.60 | 1.03 (0.97 – 1.61) |
| RBA | 0.83 ± 0.34 | 0.56 – 1.42 | 0.74 (0.56 – 1.41) |
| BRDR | 1.10 ± 0.37 | 0.50 – 1.46 | 1.15 (0.49 – 1.46) |

All 15 runs finished without problems. But **all of them fail**. The best run (BRDR, seed 1) has an error of 0.50, and the worst (NTK, seed 4) has 1.60. Ten of the 15 runs have an error of 0.96 or more, so they are no better than $T = 0$.

RBA has the lowest mean, but the three ranges overlap a lot. The differences between the methods are within the seed spread. And when every method fails, the ranking means little.

L-BFGS changes almost nothing. The error after Adam and the final error are almost the same in every run.

## 4. The loss goes down, the error does not

{{fig-training}}

The median error does not go down at all. It stays near 1 for NTK and BRDR and near 0.7 for RBA, from the start to the end.

{{fig-residual}}

But the equation residual goes down a lot. At step 0, its mean square is 9 to 62 (the rolling median in the chart hides this first value). At the end, it is $6.6 \times 10^{-8}$ to $4.0 \times 10^{-6}$ in all 15 runs. The source term is even smaller: below $10^{-10}$. So by the loss, every run is a success. RBA and BRDR push the residual down faster than NTK, but this does not help the error.

Two runs came close to the right answer for a while, and then left it:

- **NTK, seed 2.** From step 3,000 to step 12,400, its error stayed between 0.13 and 0.26. Then, within 200 steps, it jumped to 1.0 and stayed there. The final error is 0.97.
- **BRDR, seed 1.** Its lowest error was 0.16 at step 3,400. At that time, the equation residual (mean square) was still $5 \times 10^{-2}$. After that, the residual fell to $2 \times 10^{-7}$, and the error slowly rose to 0.50.

So, in this problem, **a smaller residual did not mean a better answer**. In BRDR seed 1, it even meant a worse one.

## 5. What the networks found

The test grid saves the predictions of seed 0 only, so this part uses seed 0.

{{fig-solution}}

The exact $T$ is gray at the source and red everywhere else. Each network is also 0 at the source, but it is red on one side and blue (negative) on the other side. A travel time can never be negative. The networks are negative on 45% (NTK), 25% (RBA), and 61% (BRDR) of the test grid.

{{fig-cut}}

The cut along $y = 0.25$ shows it clearly. The exact $T$ is a V with its tip at the source. The networks do not make a tip. They cross the source smoothly, like the straight line $T = x$ in the 1D example. NTK and BRDR follow the V on the left side and go negative on the right side. RBA does the opposite.

Do the networks really solve the equation? I checked $c\,|\nabla T|$ on the test grid with finite differences (central, spacing 0.01). It should be 1.

| field (seed 0) | RMS of $c\,\lvert\nabla T\rvert - 1$ | max | $c\,\lvert\nabla T\rvert$ at the source |
|---|---|---|---|
| exact $T$ | 1.0×10⁻² | 1.0 | 0.004 |
| NTK | 2.9×10⁻⁴ | 1.7×10⁻³ | 1.000 |
| RBA | 2.0×10⁻⁴ | 1.5×10⁻³ | 1.000 |
| BRDR | 1.5×10⁻⁴ | 1.2×10⁻³ | 1.000 |

The networks satisfy the equation **everywhere**, even at the source. The exact $T$ fails this check at its tip. There, the difference across the tip cancels out, so the computed gradient is almost 0. (Away from the tip, its largest deviation is $9.5 \times 10^{-3}$, which is just the finite-difference error.) So the networks found real, smooth solutions of the same equation. They are just not the travel time.

At the source, the gradient of each network points in one direction: 158° for NTK (to the left and a little up), 43° for RBA (to the upper right), and −157° for BRDR (to the left and a little down). The network grows in that direction and falls on the other side. Each seed picks its own direction. Nothing in the loss tells it which one, or that it should make a tip instead.

{{fig-error}}

The error maps show where the networks are right. Each map has one light band: a ray that starts at the source and goes in the direction where the network grows. Along this ray, the network and the exact $T$ agree. Away from it, the error grows, and it is largest on the other side of the source. Where the network is positive, the median error is 0.08 to 0.11. Where it is negative, the median error is 0.38 to 0.53.

## 6. Why the weighting does not help

The three weightings change how much each term counts. But here, no term is left behind. Both terms go to almost zero in every run. The problem is not the balance of the terms. The problem is that the loss has many minima with zero loss, and the travel time is only one of them. It is also the hardest one for a smooth network, because of the tip.

The weights do not point at the source either. NTK gives the source term 30 to 58 times the weight of the equation term at the end. For seed 0, the RBA equation weights within 0.1 of the source are about 1.0 to 1.1 times their mean, and the BRDR ones are 1.6 to 1.7 times. Neither changes the picture.

There are known ways to fix this. For example, one can write $T$ as the distance to the source times a smooth factor, so the tip is built in. Or one can add a small diffusion term to the equation, which picks the travel time. I did not test these here. This series keeps the same setup for all 30 problems, and this post only shows what that setup does.

## 7. Summary

- On the eikonal equation, **all three weightings fail**: final errors from 0.50 to 1.60, with means 1.14 (NTK), 0.83 (RBA) and 1.10 (BRDR). The ranges overlap. An error of 1 is what $T = 0$ gives.
- The loss does not show the failure. The equation residual falls to about $10^{-7}$ in every run.
- The networks found other, smooth solutions of the same equation. They pass through the source like a tilted plane and are negative on one side. By the finite-difference check, they satisfy the equation better than the exact travel time does, because the exact one has a tip.
- The equation with one point value does not pick a unique answer. A loss-weighting method cannot fix that, because no term is left behind.

**Problem 17** (on Monday) is a diffusion equation with a variable coefficient.

The code is in [scripts/posts/pinn/16-eikonal](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/16-eikonal): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
