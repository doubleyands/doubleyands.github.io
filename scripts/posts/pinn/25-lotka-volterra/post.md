---
title: "PINNs, Problem 25: The Lotka–Volterra Predator–Prey Model"
description: "Problem 25 of 30 in my PINN series: two coupled nonlinear ODEs for prey and predators over 12 time units. RBA and BRDR find the solution in all 10 runs (BRDR 3.5e-5). NTK finds it in 3 of 5 seeds, and the other 2 fall onto a wrong exact solution: no predators, and the prey grows without limit."
pubDate: 2027-01-01
project: PINN
tags: [PINN, physics-informed neural networks, loss weighting, NTK, RBA, BRDR, ODE, Lotka–Volterra, predator–prey, failure case]
---

This is Problem 25 of my PINN series. The setup is the same as in [Problem 1](/blog/2026-11-06-pinn-01-decay/): Fourier features, an MLP, Adam and then L-BFGS, and three ways to weight the loss (NTK, RBA, BRDR), each with 5 seeds. That post explains all of it. Here I only write what is new.

After many PDEs, this is an ODE again, like Problems 1 and 3. But it has two outputs, the equations are nonlinear, and the time interval is long.

## 1. The problem

The Lotka–Volterra equations are a simple model of two animal populations: prey $x(t)$ (for example rabbits) and predators $y(t)$ (for example foxes).

$$
\begin{aligned}
x'(t) &= a\,x - b\,x\,y, \\
y'(t) &= d\,x\,y - c\,y,
\end{aligned}
\qquad t \in (0, 12),
$$

with $a = 2/3$, $b = 4/3$, $c = d = 1$, and $x(0) = y(0) = 1$.

- Without predators, the prey grows: $x' = a x$.
- The predators eat the prey (the term $b x y$), and this feeds the predators (the term $d x y$).
- Without prey, the predators die out: $y' = -c y$.

There is no closed form for the solution. The reference is the classical RK4 method with step $10^{-3}$. Halving the step changes the values by less than $10^{-10}$. The solution is periodic: the two populations go around a closed loop, with a period of about 8. On $[0, 12]$ we see about one and a half cycles. The prey goes between 0.49 and 1.78, and the predators between 0.20 and 1.

The network has one input $t$ and two outputs $(x_\theta, y_\theta)$. The loss has three terms: the two equation residuals at 2,048 random times in $(0, 12)$, and the initial condition at $t = 0$.

Why can this be hard for a PINN?

- The interval is long (12 time units, one and a half cycles), and the only condition is at $t = 0$. The network must carry the information from $t = 0$ to $t = 12$ through the equations alone.
- **There is a wrong solution.** If $y = 0$, then the second equation holds exactly ($0 = 0$), and the first one becomes $x' = a x$. So

$$
x(t) = C\,e^{2t/3}, \qquad y(t) = 0
$$

solves both equations exactly, for every $C$. Only the initial condition $y(0) = 1$ rules it out. This is like [Problem 20](/blog/2026-12-21-pinn-20-inverse-oscillator/), where $u = 0$ solved the equation for every parameter.

## 2. What is different from Problem 1

- Two outputs, two equation terms at the same 2,048 random times, and one initial-condition point. Each seed has its own points, and the three weightings use the same points for the same seed.
- The test grid has 601 evenly spaced times in $[0, 12]$. The error is the relative L2 error of each output on this grid.
- Everything else (network, Adam 20,000 steps, L-BFGS 2,000 iterations, float64, seeds 0 to 4) is the same.

## 3. Results

All 15 runs finished without numerical problems. Here are the final errors.

| weighting | error of x, mean ± std | min – max | error of y, mean ± std | min – max |
|---|---|---|---|---|
| NTK | 9.1 ± 12.5 | 3.82×10⁻⁵ – 23.8 | 0.32 ± 0.43 | 2.91×10⁻⁵ – 0.792 |
| NTK, seeds 1–3 only | (6.0 ± 1.9)×10⁻⁵ | 3.82×10⁻⁵ – 7.24×10⁻⁵ | (5.6 ± 2.4)×10⁻⁵ | 2.91×10⁻⁵ – 7.54×10⁻⁵ |
| RBA | (2.1 ± 2.2)×10⁻⁴ | 3.20×10⁻⁵ – 5.93×10⁻⁴ | (2.1 ± 2.2)×10⁻⁴ | 3.49×10⁻⁵ – 5.95×10⁻⁴ |
| BRDR | (3.5 ± 1.8)×10⁻⁵ | 1.37×10⁻⁵ – 5.91×10⁻⁵ | (3.8 ± 1.6)×10⁻⁵ | 1.77×10⁻⁵ – 5.66×10⁻⁵ |

And the error of $x$ at the end of Adam (before L-BFGS):

| weighting | after Adam only, median (min – max) | L-BFGS gain (medians) |
|---|---|---|
| NTK | 3.7×10⁻³ (3.2×10⁻⁴ – 1.35) | 51× |
| RBA | 1.4×10⁻³ (7.7×10⁻⁵ – 7.0×10⁻³) | 11× |
| BRDR | 7.4×10⁻⁵ (1.6×10⁻⁵ – 8.9×10⁻⁴) | 2.0× |

- **RBA and BRDR find the solution in all 10 runs.** BRDR has the lowest mean and the smallest spread. All its seeds are below $6 \times 10^{-5}$.
- **NTK fails in 2 of 5 seeds** (seeds 0 and 4). Their error of $x$ is 21.7 and 23.8: the error in the prey is more than 20 times the size of the prey itself. The other three NTK seeds are as good as BRDR.
- Among the 13 good runs, the ranges of the three methods overlap. So the differences between them are within the seed spread.

## 4. What the failed runs predict

Only seed 0 saves the full prediction, so the charts below show seed 0. For NTK, seed 0 is one of the two failed seeds. First the prey. The y axis is on a log scale.

{{fig-prey}}

And the predators:

{{fig-predator}}

RBA and BRDR lie on the reference for the whole interval. The largest gaps are $4.6 \times 10^{-4}$ (RBA) and $1.1 \times 10^{-4}$ (BRDR) in $x$.

NTK seed 0 starts well: $x_\theta(0) = 1.0023$ and $y_\theta(0) = 1.0070$. But its predators do not come back. The reference $y$ is smallest (0.20) at $t = 4.56$ and then rises again. The NTK $y$ keeps falling: it is below 0.1 from $t = 5.1$ and below 0.01 from $t = 7.0$. After $t = 8$, $|y_\theta|$ is at most 0.0019.

With no predators, the prey grows. On $[8, 12]$, the NTK $x$ grows like $e^{r t}$ with $r = 0.6662$. The true growth rate without predators is $a = 2/3 \approx 0.6667$. So after $t = 8$, the network follows the wrong solution $x = C e^{2t/3}$, $y = 0$ from Section 1, almost exactly. At $t = 12$, $x_\theta = 85$, while the reference is 0.80.

We can check this with the equation residuals. I computed them from the saved prediction with central differences on the test grid. (Their mean squares, $3.6 \times 10^{-4}$ for $x$ and $1.4 \times 10^{-3}$ for $y$, match the training loss terms at the end.) 97% of the squared residual is in $t < 8$, and 45% is in $4 \le t < 6$. After $t = 8$ the residual is small, because the wrong solution is an exact solution there. So the network pays for its mistake only in the part where it moves from the true loop to $y = 0$. This is close to where the true $y$ is smallest. My guess is that this is the cheapest place to leave, because the terms with $y$ in them are small there. I did not test this.

{{fig-error}}

For the good runs, the error is about $10^{-4}$ (RBA) and $3 \times 10^{-5}$ (BRDR) in $x$. It is a little larger after $t = 6$: the median for $t \ge 6$ is 3 times the median for $t < 6$ for RBA, and 2 times for BRDR. The NTK seed 0 error grows from about $10^{-3}$ near $t = 0$ to about 0.3 near $t = 5$. After $t = 6$, it grows with the prey, to 84 at $t = 12$.

## 5. Training

Here is the median error of $x$ over 5 seeds during training.

{{fig-training}}

The median hides the failed NTK seeds: with 3 good seeds out of 5, the NTK median is a good seed. In the median, RBA and BRDR are faster than NTK. Both are near 0.1 at step 1,000, and NTK is at 0.17. BRDR is the lowest from about step 7,600 to the end of Adam. At the end of Adam, its median is already $7.4 \times 10^{-5}$, and L-BFGS only gains a factor of 2. NTK gains a factor of 51 in L-BFGS.

Now the NTK seeds one by one, with no smoothing:

{{fig-ntk}}

The two failed seeds fail in two different ways.

- **Seed 0 never finds the loop.** Its error of $x$ is between 0.87 and 0.93 from step 100 to the end of Adam.
- **Seed 4 finds the loop and then loses it.** At step 9,100, its error is $1.4 \times 10^{-4}$ and its loss is $1.2 \times 10^{-6}$. At step 9,400, the loss jumps to 0.13 and the error to 0.69. This is one of the jumps that Adam makes in many of our problems. After it, seed 4 never comes back: its error stays between 0.69 and 1.35 for the rest of Adam.

Then **L-BFGS makes both failed seeds worse.** It lowers the loss (seed 0: from 0.030 to 0.0055, seed 4: from 0.019 to 0.0051), but the error of $x$ grows from 0.89 to 21.7 and from 1.35 to 23.8. So near these networks, a lower loss means going further along the wrong solution: fewer predators, more prey.

Why only NTK? I do not know. Some facts:

- The two equation terms and the initial condition have about the same size here, so the NTK weights are small: 1.8 to 5.2 for each term at the end of Adam.
- RBA and BRDR jump more often during Adam than NTK (20 to 43 jumps of more than 10 times in the error, against 0 to 9 for NTK), but none of their 10 runs falls onto the wrong solution.
- Their point weights for seed 0 do not focus on one time window. The mean weight in each window of 2 time units is between 0.5 and 1.8 times the overall mean.

With only 5 seeds, 2 failures out of 5 is also not a precise rate. I cannot say that RBA and BRDR never fail on this problem, only that they did not fail in these 10 runs. I did not rerun anything: this post only uses the saved results.

## 6. Summary

- The Lotka–Volterra predator–prey model: two coupled nonlinear ODEs on $t \in (0, 12)$, about one and a half cycles, with a condition only at $t = 0$.
- **RBA and BRDR** find the solution in all 10 runs. BRDR: $(3.5 \pm 1.8) \times 10^{-5}$ in $x$. RBA: $(2.1 \pm 2.2) \times 10^{-4}$.
- **NTK** finds it in 3 of 5 seeds, $(6.0 \pm 1.9) \times 10^{-5}$, within the seed spread of the other two.
- The other 2 NTK seeds fall onto a wrong exact solution of the equations: $y = 0$ and $x = C e^{2t/3}$. The predators die out and the prey grows to 85 by $t = 12$. One seed never finds the loop. The other finds it (error $1.4 \times 10^{-4}$) and loses it after one jump in Adam.
- The equations themselves allow this wrong solution, and only the initial condition rules it out. L-BFGS lowers the loss and pushes the failed runs further along it.

**Problem 26** (on Monday) is the Black–Scholes equation for an option price.

The code is in [scripts/posts/pinn/25-lotka-volterra](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn/25-lotka-volterra): `problem.py` defines this problem, and `figure.py` makes the numbers and charts from the saved results. The shared code is [`pinn.py`](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/pinn).
