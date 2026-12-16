---
title: "PINNs, Problem 18: The Euler–Bernoulli Cantilever Beam"
description: "Problem 18 of 30 in my PINN series: a cantilever beam, u'''' = 1, with conditions on u, u', u'' and u''' at the two ends. All 15 runs end between 1.8e-7 and 1.7e-4, and the three methods overlap. But with NTK weights, Adam does not solve the problem at all: the error is still 0.09 to 0.93 after 20,000 steps, and L-BFGS fixes it."
pubDate: 2026-12-16
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, Euler-Bernoulli beam, fourth-order ODE]
---

This is Problem 18 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new.

This is the first problem with a fourth derivative.

## 1. The problem

A beam of length 1 is fixed to a wall at $x = 0$ and free at $x = 1$. This is a cantilever, like a diving board. A uniform load pushes on it, and $u(x)$ is how far it bends. In the Euler–Bernoulli model, with the bending stiffness $EI = 1$ and the load $q = 1$:

$$
u''''(x) = 1, \qquad x \in (0, 1).
$$

There are four conditions, two at each end:

$$
\begin{aligned}
&u(0) = 0, \quad u'(0) = 0 &&\text{(clamped: no deflection, no slope)}, \\
&u''(1) = 0, \quad u'''(1) = 0 &&\text{(free: no bending moment, no shear force)}.
\end{aligned}
$$

The exact solution is a polynomial:

$$
u(x) = \frac{x^2\,(6 - 4x + x^2)}{24}, \qquad u(1) = \frac{1}{8}.
$$

{{fig-solution}}

Why can this be hard for a PINN?

- **A fourth derivative.** The network must give the right $u''''$. Each derivative of the network makes high frequencies larger. At the first step, the mean squared equation residual is $1.4 \times 10^4$ to $4.7 \times 10^5$, but the solution itself is at most $0.125$.
- **Conditions on derivatives.** The free end has no condition on $u$ at all. It only has conditions on $u''$ and $u'''$. The tip deflection comes from the whole equation and the clamped end.
- **Two points carry all four conditions.** The clamped term is one point ($x = 0$) with two residuals, and the free term is one point ($x = 1$) with two residuals.

The exact $u$ itself is very smooth: a polynomial of degree 4.

## 2. What is different from Problem 1

- There are three loss terms: the equation at 1,024 random points in $(0, 1)$ (a new set for each seed), the clamped end ($u$ and $u'$ at $x = 0$), and the free end ($u''$ and $u'''$ at $x = 1$).
- The test grid has 501 evenly spaced points in $[0, 1]$.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (9.7 ± 5.6)×10⁻⁵ | 2.18×10⁻⁵ – 1.65×10⁻⁴ | 0.68 (0.090 – 0.93) |
| RBA | (2.5 ± 2.1)×10⁻⁵ | 5.80×10⁻⁶ – 5.56×10⁻⁵ | 4.9×10⁻⁵ (5.5×10⁻⁶ – 8.1×10⁻²) |
| BRDR | (2.4 ± 2.9)×10⁻⁵ | 1.77×10⁻⁷ – 7.43×10⁻⁵ | 2.2×10⁻⁴ (8.7×10⁻⁵ – 3.1×10⁻²) |

All 15 runs finished without problems.

- **All three ranges overlap.** The NTK mean is about 4 times higher than RBA and BRDR. But the best NTK seed ($2.18 \times 10^{-5}$) is better than the worst RBA seed and the worst BRDR seed. So the difference is within the seed spread.
- **The best single run is BRDR seed 1**, at $1.77 \times 10^{-7}$. This is more than 30 times better than any other run.
- **After Adam only, the picture is very different.** RBA and BRDR have medians near $10^{-4}$. NTK has a median of 0.68: after 20,000 Adam steps, the NTK networks are still far from the answer. L-BFGS then cuts the NTK median by about 6,000 times.

## 4. Training: NTK does not get anywhere with Adam

{{fig-training}}

- **NTK.** The smoothed median stays between about 0.2 and 0.7 for the whole Adam phase. It is lowest near step 6,000 and then slowly goes back up. In 3 of 5 seeds, the error never goes below 0.1 during Adam. Seed 2 is the exception: it reaches $1.2 \times 10^{-3}$ at step 18,800, but it is back at 0.09 at the end of Adam.
- **L-BFGS fixes NTK fast.** All five NTK seeds go below 0.01 within the first 200 L-BFGS iterations. Then they stop changing: the error is flat after 300 to 1,900 iterations.
- **BRDR** is the fastest at first. All seeds are below 0.01 between steps 2,800 and 9,900. Then the error keeps going down slowly, to about $2.5 \times 10^{-4}$ (smoothed median) at the end of Adam. L-BFGS cuts the median by about 12 times.
- **RBA** is slow at first. The smoothed median stays near 0.8 until about step 7,000. Single seeds drop below 0.01 between steps 5,700 and 11,400. After that, the error is very jumpy: the smoothed median moves between about $3 \times 10^{-5}$ and $0.07$. L-BFGS cuts the median by only about 3 times. In two seeds, L-BFGS makes the error a little worse ($2.9 \times 10^{-5} \to 3.6 \times 10^{-5}$ and $5.5 \times 10^{-6} \to 1.0 \times 10^{-5}$).

Why does NTK fail with Adam? Here is what the logs show. At the end of Adam, the NTK runs fit the two ends very well: the mean squared residual is $3 \times 10^{-9}$ to $3 \times 10^{-6}$ at the clamped end and $8 \times 10^{-7}$ to $5 \times 10^{-6}$ at the free end. But the equation residual is still large: its mean square is 0.0075 to 0.55. The RBA and BRDR runs have equation residuals of $2 \times 10^{-7}$ to $5 \times 10^{-4}$ at the same point.

The NTK weights are very uneven here. NTK gives each term a weight from the size of its NTK, and the fourth derivative makes the equation term's NTK huge. At step 1,000, the clamped end gets $2.2 \times 10^5$ to $1.3 \times 10^6$ times the weight of the equation, and the free end gets 140 to 940 times. At the end of Adam, the clamped end still gets $4.7 \times 10^4$ to $3.5 \times 10^5$ times. For comparison, BRDR gives the clamped point 85 to 241 times the mean equation weight at step 1,000, and RBA about 1.5 times.

My guess: the clamped term has so much weight that Adam spends its fixed-size steps on two numbers, $u(0)$ and $u'(0)$, and the equation moves very slowly. L-BFGS uses the curvature of the loss, so it can handle a badly scaled loss much better. I did not test this guess. In [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/) and [Problem 17](/blog/2026-12-14-pinn-17-variable-diffusion/), NTK gave the walls 600 to 2,000 times the weight of the equation, and it was the best method there. Here the ratio is about 100 to 2,000 times larger.

## 5. The error: the right shape, a slightly wrong size

The next chart shows the error at each test point for seed 0.

{{fig-error}}

For all three methods, the error is near 0 at the clamped end and grows toward the free end. More than 93% of the squared error is in $x > 0.5$. The largest error is at or near the tip: $2.0 \times 10^{-5}$ for NTK, $7.7 \times 10^{-6}$ for RBA, and $1.4 \times 10^{-6}$ for BRDR. The predicted tip deflection is 0.125020 (NTK), 0.124993 (RBA) and 0.124999 (BRDR), against the exact 0.125.

The error has a simple form. It is close to a fixed fraction of $u$ itself. For seed 0, the ratio $(u_\theta - u)/u$ at $x = 0.1, 0.25, 0.5, 0.75, 0.9, 1$ is:

| weighting | $(u_\theta - u)/u$ |
|---|---|
| NTK | +1.6×10⁻⁴ to +2.1×10⁻⁴ |
| RBA | −4.5×10⁻⁵ to −6.0×10⁻⁵ |
| BRDR | −4.6×10⁻⁶ to −9.7×10⁻⁶ |

So each network has the right shape, but it is a little too large (NTK) or a little too small (RBA, BRDR). The function $(1 + c)\,u$ meets all four end conditions, and it solves $u'''' = 1 + c$. So this error looks like a beam with a slightly wrong load. The NTK beam bends about 0.02% too much.

## 6. Where RBA and BRDR put their weight

RBA and BRDR give each equation point its own weight. The next chart shows the weights at the end of training (seed 0), divided by their mean.

{{fig-weights}}

- **RBA** puts more weight near the clamped end. The mean weight is 2.1 for $x \le 0.05$ and goes down slowly along the beam, to 0.55 for $x \ge 0.95$.
- **BRDR** does the opposite. The mean weight is 0.25 for $x \le 0.05$ and 0.50 for $0.05 \le x \le 0.2$. For $x \ge 0.6$, it is 1.5 to 1.7, and single points near the tip reach 8.5.

The two methods put their weight in opposite places, but their final errors are about the same. So I cannot connect the weights to the error here.

## 7. Summary

- All three weightings solve the cantilever beam in the end. The final errors are between $1.8 \times 10^{-7}$ and $1.7 \times 10^{-4}$, and the three ranges overlap.
- With NTK weights, Adam does not solve the problem: after 20,000 steps the error is still 0.09 to 0.93. L-BFGS brings it below 0.01 within 200 iterations.
- The NTK weight of the clamped end is $10^5$ to $10^6$ times the equation weight, because of the fourth derivative. My guess is that this is too much for Adam.
- RBA and BRDR reach about $10^{-4}$ with Adam alone. BRDR is the fastest at the start. BRDR seed 1 gives the best run, $1.8 \times 10^{-7}$.
- The final error is close to a fixed fraction of $u$: the network has the right shape and a slightly wrong size.

**Problem 19** (on Friday) is the first inverse problem: finding the diffusivity in the heat equation from data.

The code is in [scripts/posts/pinn/18-beam](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/18-beam): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
