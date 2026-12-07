---
title: "PINNs, Problem 14: The Nonlinear Schrödinger Equation"
description: "Problem 14 of 30 in my PINN series: a moving soliton of the nonlinear Schrödinger equation, with a complex solution. NTK reaches about 1.3e-3, RBA 2.1e-3, and BRDR is 6e-4 to 1.6e-3 on three seeds but 1.2e-2 on two. Most of the error is a small phase drift that grows with time."
pubDate: 2026-12-07
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, nonlinear Schrödinger equation, soliton]
---

This is Problem 14 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new. The color maps work as in [Problem 9](/blog/2026-11-25-pinn-09-poisson-2d/).

## 1. The problem

The nonlinear Schrödinger equation (NLS):

$$
i\, h_t + \tfrac{1}{2}\, h_{xx} + |h|^2 h = 0,
$$

for $x \in (-6, 6)$ and $t \in (0, 4]$. The unknown $h$ is a **complex** number at each point. This equation appears in optics and water waves. Like the KdV equation in [Problem 13](/blog/2026-12-04-pinn-13-kdv/), it has a soliton: a bump that moves and keeps its shape. I use this one:

$$
\begin{aligned}
h(x, t) &= a\, \mathrm{sech}\big(a\,(x - x_0 - v t)\big)\, e^{i \phi(x, t)}, \\
\phi(x, t) &= v x + \tfrac{1}{2}(a^2 - v^2)\, t,
\qquad a = 1.5,\; v = 1,\; x_0 = -2.
\end{aligned}
$$

So the size $|h|$ is a bump of height 1.5. It starts at $x = -2$ and moves right with speed 1, so it reaches $x = 2$ at $t = 4$. The **phase** $\phi$ is the angle of the complex number. It changes along $x$ and also turns with time.

A network gives real numbers, so it has two outputs: the real part $u$ and the imaginary part $w$, with $h = u + i w$. The equation then splits into two real equations:

$$
\begin{aligned}
-w_t + \tfrac{1}{2} u_{xx} + (u^2 + w^2)\, u &= 0, \\
u_t + \tfrac{1}{2} w_{xx} + (u^2 + w^2)\, w &= 0.
\end{aligned}
$$

The start values at $t = 0$ and the values at the two ends $x = \pm 6$ come from the exact solution. So I can measure the error on a grid without a numerical solver.

{{fig-solution}}

Each map shows a band: the bump moving to the right. Along the band, red and blue parts take turns. This comes from the phase: $u = |h| \cos \phi$ and $w = |h| \sin \phi$, and $\phi$ keeps turning as the bump moves.

Why can this be hard for a PINN?

- **Two coupled outputs.** $u$ and $w$ must fit together. Each one appears in the other's equation, and the term $(u^2 + w^2)$ couples them in a nonlinear way.
- **A turning phase.** Along the bump, $u$ and $w$ change sign again and again. The network must follow both the moving bump and the turning phase.
- **A long time.** The box goes to $t = 4$. A small error in the speed or in the phase speed grows over time.

## 2. What is different from Problem 1

- There are four loss terms: the real equation and the imaginary equation, both at the same 8,192 random points in $(-6, 6) \times (0, 4)$, the start values at 512 points on $t = 0$, and the two ends at 256 points (128 on each end). The start and end terms check both $u$ and $w$. Each seed has its own points.
- The test grid has $241 \times 101$ evenly spaced points in $[-6, 6] \times [0, 4]$.
- The error is the relative L2 error of each output, $u$ and $w$. I show the one of $u$. The one of $w$ is 1.01 to 1.21 times larger in every run, so it tells the same story.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same. I did not change anything for this problem.

## 3. Results

Relative L2 error of $u$:

| weighting | final error, mean ± std | min – max | after Adam only, median (min – max) |
|---|---|---|---|
| NTK | (1.30 ± 0.67)×10⁻³ | 6.67×10⁻⁴ – 2.32×10⁻³ | 8.0×10⁻² (7.0×10⁻² – 9.1×10⁻²) |
| RBA | (2.05 ± 0.53)×10⁻³ | 1.48×10⁻³ – 2.90×10⁻³ | 4.4×10⁻² (1.6×10⁻² – 6.8×10⁻²) |
| BRDR | (5.4 ± 5.8)×10⁻³ | 5.95×10⁻⁴ – 1.17×10⁻² | 4.9×10⁻² (1.3×10⁻² – 8.5×10⁻²) |

The means for $w$ are $1.34 \times 10^{-3}$ (NTK), $2.34 \times 10^{-3}$ (RBA) and $5.63 \times 10^{-3}$ (BRDR). All 15 runs finished without problems.

**All three ranges overlap.** NTK has the lowest mean. The worst NTK seed ($2.32 \times 10^{-3}$) is worse than the best RBA seed ($1.48 \times 10^{-3}$), so the gap between NTK and RBA is within the seed spread.

**BRDR splits into two groups.** Three seeds reach $5.95 \times 10^{-4}$, $1.28 \times 10^{-3}$ and $1.58 \times 10^{-3}$. The first one is the best run of all 15. The other two seeds both stop at $1.17 \times 10^{-2}$, about 10 times worse. So the BRDR mean and std mostly show this split. The BRDR median ($1.58 \times 10^{-3}$) is between the NTK and RBA means.

**L-BFGS does most of the work.** At the end of Adam, all medians are still between 0.04 and 0.08. L-BFGS cuts the median error by 62 times for NTK, 23 times for RBA and 31 times for BRDR.

## 4. Training

{{fig-training}}

- **Adam is slow here.** The error of $u$ falls below 0.1 only between steps 14,600 and 18,200 for NTK, between 6,900 and 9,300 for RBA, and between 7,800 and 9,700 for BRDR. No NTK run gets below 0.01 during Adam.
- **A small residual does not mean a small error.** At step 1,000, the mean squared residual of each equation is already only $1.7 \times 10^{-4}$ to $1.2 \times 10^{-3}$. But the error is still 0.55 to 1.03. The network fits the equation at the points much sooner than it finds the right solution.
- **RBA** is the lowest for the first 10,000 steps. After about step 11,000, **BRDR** is lower most of the time, and it reaches about 0.014 at step 19,000. **NTK** is the slowest all the way.
- NTK and RBA go down smoothly. BRDR jumps up by more than 10 times from one log to the next 2 to 4 times per run. These jumps are fewer than in Problem 13.
- In the **L-BFGS** part, all three fall fast in the first few hundred iterations.

**The two stuck BRDR seeds.** Seeds 3 and 4 have the lowest errors of all 15 runs at the end of Adam: $1.28 \times 10^{-2}$ and $1.40 \times 10^{-2}$. But then L-BFGS almost does not move them. Over 2,000 iterations, their loss drops by only 7% and 9%, and the error ends at $1.17 \times 10^{-2}$. For the other three BRDR seeds, L-BFGS cuts the loss by 10 to 28 times. The two stuck seeds also have larger residuals in the conditions: the RMS residual is $2.2 \times 10^{-4}$ to $2.9 \times 10^{-4}$ for the start and end values, compared with $0.7 \times 10^{-4}$ to $1.5 \times 10^{-4}$ for the other BRDR seeds. BRDR gives the condition points only 0.09 to 0.25 times the mean weight of the equation points, so the loss hardly sees this. I only have the full prediction for seed 0, so I cannot show where the error of seeds 3 and 4 is. I did not test why L-BFGS stalls.

**NTK weights.** As in Problem 13, the loss terms start with similar sizes. At the end, NTK gives the conditions only 1.1 to 2.0 times the weight of the equation terms.

## 5. Where the error is

The maps below use the size of the complex error $|h_\theta - h|$, so they count $u$ and $w$ together. For seed 0, the complex relative error is $2.4 \times 10^{-3}$ (NTK), $1.9 \times 10^{-3}$ (RBA) and $6.0 \times 10^{-4}$ (BRDR). Note that seed 0 is the worst NTK seed and the best BRDR seed; only seed 0 saves the full prediction.

{{fig-error}}

{{fig-time}}

- **The error sits on the soliton and grows with time.** Within distance 2 of the bump center are 97% of the squared error for NTK, 82% for RBA and 80% for BRDR. The largest errors are at $t = 4$, at the bump: $6.2 \times 10^{-3}$ (NTK), $5.6 \times 10^{-3}$ (RBA) and $1.3 \times 10^{-3}$ (BRDR).
- From $t = 0$ to $t = 4$, the RMS error grows 26 times for NTK and 25 times for RBA, both to $2.1 \times 10^{-3}$. BRDR grows only 3.4 times, to $4.4 \times 10^{-4}$.

**Is it the bump or the phase?** I split the error into two parts. If I compare only the size $|h|$, the relative error of seed 0 is $5.1 \times 10^{-4}$ for NTK. With the phase, it is $2.4 \times 10^{-3}$, almost 5 times more. For RBA, it is $9.0 \times 10^{-4}$ against $1.9 \times 10^{-3}$, and for BRDR $2.7 \times 10^{-4}$ against $6.0 \times 10^{-4}$. So the bump itself is right, and most of the error is in the phase.

I tracked the top of $|h_\theta|$ in each time row. The position is within $1.0 \times 10^{-3}$ of the exact one, and the height is within $1.8 \times 10^{-3}$ of 1.5, for all three. The phase at the top is a different story:

{{fig-phase}}

- **The phase drifts at a steady rate.** For NTK, the phase error goes down almost in a straight line, to $-4.1 \times 10^{-3}$ radians at $t = 4$. So the phase of the network turns a little too slowly. The fitted slope is $-1.1 \times 10^{-3}$ per unit time, about 0.2% of the exact rate $\tfrac{1}{2}(a^2 - v^2) = 0.625$.
- **RBA drifts the other way.** Its phase turns a little too fast, to $+3.6 \times 10^{-3}$ at $t = 4$. Its slope is $+9.5 \times 10^{-4}$, about 0.15% of the exact rate.
- **BRDR drifts much less**, only $-8.3 \times 10^{-4}$ at $t = 4$.

A phase error $\delta$ at the top of the bump makes an error of about $1.5\, |\delta|$, because the height is 1.5. At $t = 4$, this gives $6.2 \times 10^{-3}$ (NTK), $5.4 \times 10^{-3}$ (RBA) and $1.2 \times 10^{-3}$ (BRDR). These are almost the same as the largest errors in the maps. So the largest error of each run is this phase drift.

This is like the soliton delay in [Problem 13](/blog/2026-12-04-pinn-13-kdv/), but now the clock is wrong, not the position. A small error in a rate adds up over time.

**Point weights.** The weights of the equation points show the same pattern as in Problem 13:

{{fig-weights}}

RBA gives the points within distance 1 of the bump center 1.8 times the mean weight, and the points at distance 4 or more 0.6 times. BRDR does the opposite: 0.35 times near the bump and 1.3 times far away. In Problem 13, the BRDR error sat near the bump, and I wrote that the small weights there might be the reason. Here, BRDR seed 0 has the same small weights near the bump, but it is the best run of all. So a small weight near the bump does not always give a large error there.

## 6. Summary

- On a moving NLS soliton, NTK reaches $(1.30 \pm 0.67) \times 10^{-3}$ and RBA $(2.05 \pm 0.53) \times 10^{-3}$. The ranges overlap.
- BRDR is the best on three seeds (down to $5.95 \times 10^{-4}$), but two seeds stop at $1.17 \times 10^{-2}$. On those two, L-BFGS cuts the loss by less than 10%.
- Adam is slow: the residuals are small after 1,000 steps, but the error stays above 0.1 for thousands of steps. L-BFGS gives most of the final accuracy.
- The networks get the bump right (position and height within about $10^{-3}$). Most of the error is a phase drift that grows steadily with time. The phase rate is off by 0.15% to 0.2% for NTK and RBA, in opposite directions.

**Problem 15** (on Wednesday) is the sine-Gordon equation and a breather.

The code is in [scripts/posts/pinn/14-schrodinger](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/14-schrodinger): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The color maps come from `heatmap.py`, and the shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
