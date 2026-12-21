---
title: "PINNs, Problem 20: Finding the Damping and the Stiffness of an Oscillator (an Inverse Problem)"
description: "Problem 20 of 30 in my PINN series, and the second inverse problem: learn the damping μ and the stiffness k of the oscillator from Problem 3, from 64 values of u. NTK finds both in all 5 seeds. BRDR is stuck for all of Adam, and L-BFGS rescues it. RBA fails in all 5 seeds: the network stays near the zero solution."
pubDate: 2026-12-21
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, ODE, oscillator, inverse problem, parameter estimation]
---

This is Problem 20 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new.

This is the second **inverse problem**. In [Problem 19](/blog/2026-12-18-pinn-19-inverse-heat/), the network had to find one number in the heat equation, and all 15 runs found it. Now there are two unknown numbers, and the result is very different.

## 1. The problem

The equation is the damped oscillator from [Problem 3](/blog/2026-11-11-pinn-03-oscillator/):

$$
u''(t) + \mu\,u'(t) + k\,u(t) = 0, \qquad t \in (0, 1).
$$

Here $\mu$ is the damping (friction) and $k$ is the stiffness of the spring. Both are unknown. The true values are $\mu = 4$ and $k = 400$, as in Problem 3, and the data comes from the same exact solution:

$$
u(t) = e^{-2t}\left(\cos \omega t + \frac{2}{\omega}\sin \omega t\right), \qquad \omega = \sqrt{396} \approx 19.9.
$$

What the network gets:

- **Data:** the exact value of $u$ at 64 random times in $(0, 1)$. There is no noise.
- **The equation**, with $\mu$ and $k$ as two more trainable numbers.
- **No initial conditions.** The network is not told $u(0) = 1$ or $u'(0) = 0$.

So the loss has two terms: the equation residual $u'' + \mu u' + k u$ at 1,024 points, and the data misfit $u_\theta - u$ at the 64 data points. As in Problem 19, I write $\mu = e^{a}$ and $k = e^{b}$ and train $a$ and $b$ with the network weights. Training starts at $\mu = 1$ and $k = 100$. So the damping starts 4 times too small, and the spring starts 4 times too soft. With $k = 100$, the oscillation would be about half as fast as the true one.

{{fig-solution}}

The chart above already shows the final result for seed 0. NTK and BRDR lie on the exact solution. RBA does not. The rest of the post explains this.

Why is this problem hard? In [Problem 3](/blog/2026-11-11-pinn-03-oscillator/) I noted that **zero is almost a solution**: $u = 0$ solves the equation exactly. Here this is even worse:

- $u = 0$ solves the equation for **every** $\mu$ and $k$. Then the equation residual is zero, and it does not change when $\mu$ or $k$ change. So near $u = 0$, the two unknowns get almost no signal from the equation.
- Only the data says that $u$ is not zero. With $u = 0$, the data misfit is just the mean of $u^2$ at the data points. For seed 0 this is 0.156.

## 2. What is different from Problem 1

- Two loss terms: the equation at 1,024 random times and the data at 64 random times, both in $(0, 1)$. Each seed has its own points, and the three weightings use the same points for the same seed.
- The unknowns $\log\mu$ and $\log k$ are trained with the network, by Adam and then by L-BFGS, with the same settings.
- The test grid has 501 evenly spaced points in $[0, 1]$, as in Problem 3.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same.

## 3. Results

All 15 runs finished without numerical problems. But the results split into three very different groups. First, the error in $u$:

| weighting | final error of u, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (4.5 ± 1.8)×10⁻⁶ | 3.04×10⁻⁶ – 7.29×10⁻⁶ | 3.5×10⁻³ (3.0×10⁻³ – 7.2×10⁻³) |
| RBA | 0.67 ± 0.22 | 0.373 – 0.930 | 0.999 (0.995 – 1.01) |
| BRDR | (2.3 ± 3.2)×10⁻³ | 3.86×10⁻⁴ – 7.99×10⁻³ | 0.79 (0.77 – 0.99) |

And the learned numbers (true values $\mu = 4$, $k = 400$):

| weighting | μ, 5 seeds | k, 5 seeds |
|---|---|---|
| NTK | 4.00000 – 4.00021 | 399.998 – 400.001 |
| RBA | 8.0 – 38.8 | 0.24 – 347 |
| BRDR | 3.998 – 4.028 | 399.59 – 400.05 |

As relative errors, $|\mu_\theta - 4| / 4$ and $|k_\theta - 400| / 400$:

| weighting | μ, mean ± std | k, mean ± std |
|---|---|---|
| NTK | (1.1 ± 2.3)×10⁻⁵ | (3.5 ± 1.0)×10⁻⁶ |
| RBA | 3.4 ± 3.2 | 0.43 ± 0.34 |
| BRDR | (2.3 ± 2.7)×10⁻³ | (3.9 ± 3.7)×10⁻⁴ |

- **NTK finds both numbers in all 5 seeds**, to about 5 digits. The error in $u$ is about $4.5 \times 10^{-6}$. This is better than the forward problem in Problem 3 (NTK: $6.6 \times 10^{-5}$), where only one point fixed the size of the solution. Here 64 data points do that.
- **BRDR also finds both numbers in all 5 seeds**, but only after L-BFGS. At the end of Adam, its error is still 0.77 to 0.99.
- **RBA fails in all 5 seeds.** The error in $u$ is 0.37 to 0.93, and the learned $\mu$ and $k$ are far from the true values. One seed ends with $k = 0.24$.

The three ranges do not overlap. NTK is about 500 times better than BRDR (in the mean), and BRDR is about 300 times better than RBA.

## 4. Training: escaping the zero solution

Here is the error of $u$ during training.

{{fig-training}}

At step 100, the error is already about 1.0 for all RBA and BRDR seeds. An error of 1 is what $u_\theta = 0$ gives. The data misfit agrees: at step 100 its mean square is 0.11 to 0.16 for RBA and BRDR, close to what $u = 0$ gives (0.156 for seed 0). In the same 100 steps, the mean square of the equation residual falls from 660 – 8,500 at the start to 1.2 – 5.7 (RBA) and 0.11 – 0.31 (BRDR). So both methods first make the equation residual small, and the easy way to do that is to make $u$ small.

NTK does not do this. At step 100, its data misfit is 0.07 to 0.10, and its equation residual is still 85 to 180. Its error falls below 0.5 between step 2,100 and 5,100, and below 0.01 between step 3,300 and 6,600.

Now the two unknowns. First the stiffness $k$:

{{fig-k}}

And the damping $\mu$:

{{fig-mu}}

- **NTK** takes a detour. The median $\mu$ first rises to about 10 near step 2,000, while $k$ is still near 100 to 180. Then $k$ rises to 400 by step 3,000, and $\mu$ comes back down to 4. After step 4,000, both stay at the true values.
- **BRDR** starts on the same detour, but much more slowly. The median $k$ stays near 98.5 for about 8,000 steps. This fits Section 1: near $u = 0$, the equation gives $k$ almost no signal. Then $\mu$ rises to about 13 at the end of Adam, and $k$ only to 127. (Seed 1 is different: its $\mu$ stays near 1.) In L-BFGS, $k$ jumps to 400 and $\mu$ comes back to 4, the same turn that NTK makes near step 3,000. The error falls below 0.5 after 200 to 600 L-BFGS iterations, and below 0.01 after 1,400 to 1,900.
- **RBA** goes the other way. During Adam, the median $k$ falls from 100 to about 48, and $\mu$ rises slowly to about 2.9. The network stays near $u = 0$ the whole time (error 0.995 to 1.01 at the end of Adam). In L-BFGS, both numbers move a lot, but they do not reach the true values. Four seeds end with $k$ between 230 and 347 and $\mu$ between 8 and 20. Seed 1 ends with $k = 0.24$ and $\mu = 39$.

Look at the RBA line in the first chart again. With $\mu = 11$ and $k = 230$ (seed 0), the network starts at about the right size (1.14 at $t = 0$), but it crosses 0 too early (at $t = 0.044$, against 0.082) and then oscillates too slowly: it crosses 0 every 0.22 in $t$, against 0.16 for the exact solution. After $t = 0.5$, it is close to 0. The largest error is 0.70, near $t = 0.06$.

## 5. Why: the weight of the data

What makes the three methods different? The next chart shows the weight of the data term divided by the weight of the equation term.

{{fig-weights}}

| weighting | data weight / equation weight, step 100 | step 1,000 | end of Adam |
|---|---|---|---|
| NTK | 8,900 – 9,300 | 9,100 – 9,600 | 120,000 – 128,000 |
| RBA | 0.21 – 0.43 | 0.66 – 1.35 | 0.82 – 1.47 |
| BRDR | 2.0 – 2.1 | 28 | 120 – 210 |

(For RBA, the weight is squared in the loss, so I square the ratio.)

The order of this weight is the order of the results. NTK gives the data almost 10,000 times the weight of the equation from the first step. The equation term has the factor $k$ in it and two derivatives of an oscillation with $\omega \approx 20$, so it is much larger than the data term, and NTK makes up for this size gap. We saw the same kind of size gap in [Problem 7](/blog/2026-11-20-pinn-07-wave/) and [Problem 12](/blog/2026-12-02-pinn-12-klein-gordon/). With this weight, the network cannot ignore the data, and it does not fall to $u = 0$.

RBA and BRDR do not look at the size of a term. RBA scales each residual by its own maximum, and BRDR looks at how fast each residual decays. At the start, both give the data and the equation about the same weight (RBA even less to the data). So the large equation residual wins, and the network falls to $u = 0$ in the first 100 steps.

After that, BRDR raises the data weight to 28 by step 1,000 and to about 100 – 330 later. This was not enough to escape during Adam, but L-BFGS (with these weights frozen) escapes in all 5 seeds. RBA keeps the ratio near 1. With frozen weights near 1, L-BFGS moves the network away from $u = 0$, but it lands in wrong solutions.

I did not test why L-BFGS escapes for BRDR and Adam does not. I also did not rerun anything with other settings: this post only uses the saved results.

## 6. The error of the good runs

{{fig-error}}

For seed 0, the NTK error is about $10^{-6}$ everywhere (largest $4.1 \times 10^{-6}$). The BRDR error is about $10^{-4}$ (largest $3.6 \times 10^{-4}$, at $t = 0$). Unlike [Problem 19](/blog/2026-12-18-pinn-19-inverse-heat/), the error is not larger at the ends. The data points of seed 0 go from $t = 0.0024$ to $t = 0.9939$, so there is data close to both ends.

## 7. Summary

- The second inverse problem: find the damping $\mu$ and the stiffness $k$ in $u'' + \mu u' + k u = 0$ from 64 exact values of $u$, with no initial conditions. Training starts at $\mu = 1$ and $k = 100$ (true: 4 and 400).
- **NTK** finds both numbers in all 5 seeds, to about 5 digits ($\mu$ 4.00000 – 4.00021, $k$ 399.998 – 400.001). The error in $u$ is $4.5 \times 10^{-6}$.
- **BRDR** stays near $u = 0$ for all of Adam (error 0.77 – 0.99). L-BFGS rescues it in all 5 seeds: $\mu$ 3.998 – 4.028, $k$ 399.59 – 400.05, error in $u$ $2.3 \times 10^{-3}$.
- **RBA** fails in all 5 seeds. The network stays at $u = 0$ for all of Adam, and L-BFGS lands in wrong solutions ($k$ from 0.24 to 347, error 0.37 – 0.93).
- $u = 0$ solves the equation for every $\mu$ and $k$. Only the data rules it out. NTK gives the data about 10,000 times the weight of the equation from the start. RBA keeps the two weights about equal.

**Problem 21** (on Wednesday) is the first flow problem: Stokes flow in a channel (Poiseuille flow).

The code is in [scripts/posts/pinn/20-inverse-oscillator](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/20-inverse-oscillator): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
