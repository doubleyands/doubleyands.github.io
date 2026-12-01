---
title: "Numerical PDEs, Lecture 17: Shocks, Fans, and a Fourier View of Diffusion"
description: "My notes on the seventeenth lecture: characteristics of Burgers' equation, shocks and rarefaction fans, weak solutions and the Rankine–Hugoniot condition, the entropy condition, Fourier modes for advection and diffusion, and a first look at the weak form."
pubDate: 2026-12-01
project: numerical-pde
tags: [numerical PDEs, finite volume, Burgers' equation, shock, rarefaction, Fourier analysis, weak form, notes]
---

This is my summary of the seventeenth lecture in my numerical PDE course. I write the ideas in my own words and check them with a small experiment.

[Lecture 16](/blog/2026-11-26-numerical-pde-lecture-16/) ended with the first nonlinear equation, Burgers' equation, and showed that its characteristics can cross. This lecture asks what happens then. The answer brings three new ideas: shocks and fans, a weaker meaning of "solution", and a rule to pick the right one. After that the lecture closes the hyperbolic part with a Fourier view of advection and diffusion. It explains why low-order schemes flatten everything in long runs. At the very end it starts the next topic, elliptic problems, with the weak form.

## 1. Burgers' equation: the speed is the solution

Burgers' equation has two forms:

$$
u_t + \Big(\frac{u^2}{2}\Big)_x = 0 \quad\text{(conservative form)}, \qquad u_t + u\,u_x = 0 \quad\text{(non-conservative form)}.
$$

For a smooth solution they are the same, because $(u^2/2)_x = u\,u_x$. The flux is $f(u) = u^2/2$, so the speed is $f'(u) = u$.

For linear advection the speed was a constant. The shape just moved, and nothing else happened. Now the speed is the solution itself. This is bad news, because we do not know $u$, so we do not know the flow. But there is good news too. On a characteristic $\dot X = f'(u)$, the value $u$ is constant ([Lecture 16, section 9](/blog/2026-11-26-numerical-pde-lecture-16/)). So the speed is also constant there, and each characteristic is a straight line:

$$
X(t) = x_0 + u_0(x_0)\,t.
$$

In the $(x, t)$ plane this line has slope $1/u_0(x_0)$. If we know the initial data, we can draw all the lines. Different points move with different speeds, so for a nonlinear equation the behavior depends strongly on the initial data.

## 2. Fans and shocks

There are two basic cases.

**Increasing data: a fan.** If $u_0$ grows with $x$, points on the right move faster. The characteristics spread apart like a hand fan, and the solution stays smooth. Even a jump up, from a low value $u_L$ on the left to a high value $u_R$ on the right, does not stay a jump. Between the vertical-ish lines on the left and the leaning lines on the right there is an empty wedge. Lines from the jump point fill it, one for each speed between $u_L$ and $u_R$:

$$
u(x, t) = \frac{x - x_0}{t} \quad \text{for } u_L \le \frac{x - x_0}{t} \le u_R.
$$

The jump becomes a straight ramp. This is a **rarefaction wave** (or fan). A discontinuous start gives a continuous solution.

**Decreasing data: a shock.** If $u_0$ falls somewhere, points behind move faster than points in front. The back catches up with the front, the lines cross, and $u$ would need two values at one point. The solution develops a jump, a **shock**. A smooth start gives a discontinuous solution.

So in hyperbolic problems both directions happen: smooth data can make jumps, and jumps can become smooth. This is one reason why people who simulate air flow (for example, the Euler equations of gas dynamics) work so hard on these equations.

**When does the first shock form?** (My own addition.) The lines $x = x_0 + u_0(x_0)\,t$ start to cross when $x$ stops growing with $x_0$, that is when $\partial x/\partial x_0 = 1 + u_0'(x_0)\,t = 0$. The first time this happens is the **breaking time**

$$
t_b = -\frac{1}{\min_{x_0} u_0'(x_0)}.
$$

If $u_0' \ge 0$ everywhere, the lines never cross. If $u_0$ falls anywhere, a shock forms in finite time. Before $t_b$ the solution is smooth, and its slope at the steepest point is $u_x = u_0'/(1 + u_0' t)$, which blows up at $t_b$. Part 4 of the experiment checks this.

## 3. Weak solutions and the Rankine–Hugoniot condition

A function with a jump has no derivative at the jump. So it cannot satisfy $u_t + f(u)_x = 0$ in the usual sense. We need a weaker meaning. A **weak solution** is a function that satisfies the integral form of the conservation law ([Lecture 13](/blog/2026-11-17-numerical-pde-lecture-13/)), even if it is not differentiable at some points. This is a deep subject, so here is only the main idea.

The integral form fixes how fast a shock must move. Let $u_-$ and $u_+$ be the values just left and right of the shock, and $s$ its speed. Then

$$
s = \frac{f(u_-) - f(u_+)}{u_- - u_+} = \frac{[\![ f ]\!]}{[\![ u ]\!]}.
$$

This is the **Rankine–Hugoniot condition**. People who work on hyperbolic problems use it all the time, as people who work on time stepping use the CFL condition. For a smooth wave the speed is $f'(u)$. The shock speed is the difference quotient that imitates $f'(u)$: the jump of $f$ over the jump of $u$.

Here is a short reason (my own working). Take an interval $[x_1, x_2]$ that contains the shock. The amount inside changes only by the fluxes at the two ends: $\frac{d}{dt}\int_{x_1}^{x_2} u\,dx = f(u_-) - f(u_+)$. On the other hand, the shock moves right by $s\,dt$, and it replaces a piece of $u_+$ of length $s\,dt$ by $u_-$. So the amount changes by $s\,(u_- - u_+)$ per unit time. The two must be equal.

For Burgers,

$$
s = \frac{u_-^2/2 - u_+^2/2}{u_- - u_+} = \frac{u_- + u_+}{2},
$$

the average of the two sides. Note that the shock is slower than the characteristics on its left ($u_-$) and faster than those on its right ($u_+$). The lines from both sides run **into** the shock.

## 4. Too many weak solutions: vanishing viscosity and entropy

A weaker definition lets more functions in. Weak solutions are **not unique** in general, so we must pick the physical one.

**Vanishing viscosity.** Add a small diffusion term:

$$
u^{(\epsilon)}_t + f\big(u^{(\epsilon)}\big)_x = \epsilon\,u^{(\epsilon)}_{xx}.
$$

This problem has a smooth and unique solution. The physical weak solution is the limit as $\epsilon \to 0$. This is the same idea as the artificial diffusion in upwind and Lax–Friedrichs ([Lecture 13, section 1](/blog/2026-11-17-numerical-pde-lecture-13/)): diffusion smooths jumps. But too much of it ruins the solution. The idea is simple, but proving that the limit exists is hard mathematics.

**Entropy condition.** A condition that selects the physical weak solution is called an entropy condition. One way to read the name: we choose the solution in which entropy does not decrease, as in the second law of thermodynamics. For one equation with a convex flux like Burgers, a common form is

$$
f'(u_+) < s < f'(u_-).
$$

This is the observation from section 3: characteristics must go into the shock, not come out of it.

**An example (my own).** Take $u = -1$ for $x < 0$ and $u = 1$ for $x > 0$. The function that keeps this jump fixed forever is a weak solution: $s = (-1 + 1)/2 = 0$, so Rankine–Hugoniot holds. But here $f'(u_-) = -1 < 0 < 1 = f'(u_+)$, so the characteristics come **out of** the jump. It breaks the entropy condition. The physical solution is the fan $u = x/t$ for $-1 \le x/t \le 1$. Part 3 of the experiment shows a scheme that picks the wrong one.

## 5. How do we measure the error of a shock scheme?

After comparing many limiters in Lectures 15 and 16, a natural question is how to score them. The usual answers:

1. First run a test with a **smooth** solution and draw a convergence plot. It shows whether the scheme is first or second order.
2. With a discontinuity, the parts away from the jump can still converge at the full order.
3. Near the jump, run standard **benchmark problems** and compare the pictures. People half-jokingly call this the "eyeball norm": which scheme resolves the jump better?
4. In applications, measure a quantity of interest instead, such as drag.

One more point (my own addition). For solutions with jumps, the **$L^1$ error** $\sum_i |Q_i - q_i|\,\Delta x$ is the usual choice. A few cells near the jump have a large error, but each one is multiplied by $\Delta x$. So the $L^1$ error still goes to zero, while the max error near the jump does not. The tables in the earlier posts and in part 1 below use it.

A message from the lecture's demo fits here too: without limiting, the schemes do not give good solutions near jumps. Low-order schemes are too diffusive and die out in long runs, and linear high-order schemes wiggle. ([Lecture 15](/blog/2026-11-24-numerical-pde-lecture-15/) and [Lecture 16](/blog/2026-11-26-numerical-pde-lecture-16/) show this with numbers.)

Burgers' equation sits in a nice middle place. Linear advection is too simple, and real systems are very hard. That is why Burgers is a standard test, including for machine learning methods, which very often show 1D Burgers.

## 6. A Fourier view of advection

Now the lecture closes the hyperbolic part with a different tool. To understand stability we needed the relation between $\Delta t$ and $\Delta x$, and the eigenvalues told us that. For advection they were purely imaginary ([Lecture 12](/blog/2026-11-12-numerical-pde-lecture-12/)). Fourier analysis shows the same thing directly from the PDE.

The model is $u_t + a\,u_x = D\,u_{xx}$. Divide and conquer: first drop the diffusion and look at $u_t + a\,u_x = 0$.

**How many boundary conditions?** One, because there is one $x$-derivative. It goes at the **inflow** boundary ([Lecture 12, section 2](/blog/2026-11-12-numerical-pde-lecture-12/)). The inflow decides the future inside. Boundaries are always a nuisance, so here we use **periodic** conditions, $u(0, t) = u(L, t)$. Then Fourier series work.

**Fourier series.** A periodic function (for example, a $C^1$ function, or more generally one in $L^2$) can be written as

$$
f(x) = \sum_\omega \hat f(\omega)\,e^{i\omega x},
$$

with wave numbers $\omega$ and Fourier coefficients $\hat f(\omega)$. Each $e^{i\omega x}$ is an eigenfunction of $\partial_x$ with eigenvalue $i\omega$ ([Lecture 11, section 2](/blog/2026-11-10-numerical-pde-lecture-11/)).

**One mode.** Start with a single mode, $u_0(x) = \hat f(\omega)\,e^{i\omega x}$, and look for a solution of the same shape,

$$
u(x, t) = \hat u(\omega, t)\,e^{i\omega x}.
$$

The shape $e^{i\omega x}$ is fixed; only the coefficient $\hat u$ is unknown. A guess of this kind is called an **ansatz** (a German word). Put it into the PDE:

$$
\frac{d\hat u}{dt}\,e^{i\omega x} + a\,(i\omega)\,\hat u\,e^{i\omega x} = 0
\quad\Longrightarrow\quad
\frac{d\hat u}{dt} = -i\omega a\,\hat u, \qquad \hat u(\omega, 0) = \hat f(\omega).
$$

The space derivative is gone. Only an ODE is left. The method of lines gave an $n \times n$ system; Fourier turns each space derivative into a single factor $i\omega$. The ODE is $\hat u' = \lambda \hat u$ with $\lambda = -i\omega a$, purely imaginary. Its solution is

$$
\hat u(\omega, t) = e^{-i\omega a t}\,\hat f(\omega), \qquad u(x, t) = \hat f(\omega)\,e^{i\omega(x - at)} = u_0(x - at).
$$

The mode moves to the right with speed $a$ and keeps its height. (The lecture used $u_t - c\,u_x = 0$, which moves left. Only the sign changes.)

**Many modes.** A general $u_0$ is a sum of modes. The problem is linear, so the solution is the sum of the single-mode solutions, and again $u(x, t) = u_0(x - at)$. Physically this is natural. Whether the infinite sums converge is a question for analysis, which we skip here.

## 7. Add diffusion: the eigenvalue moves left, the height decays

Use the same ansatz for $u_t + a\,u_x = D\,u_{xx}$. Two space derivatives give $(i\omega)^2 = -\omega^2$:

$$
\frac{d\hat u}{dt} = \big(-i\omega a - D\omega^2\big)\,\hat u
\quad\Longrightarrow\quad
u(x, t) = \hat f(\omega)\;\underbrace{e^{-D\omega^2 t}}_{\text{height decays}}\;\underbrace{e^{i\omega(x - at)}}_{\text{moves with speed } a}.
$$

- **The eigenvalue** $\lambda = -i\omega a - D\omega^2$ now has a negative real part. It moves from the imaginary axis into the left half-plane. Forward Euler's stability region, the disk with center $-1$ and radius $1$, touches the imaginary axis only at $0$. So pure advection with forward Euler fails, but diffusion pushes $\Delta t\,\lambda$ into the disk. This is the ellipse of [Lecture 12, section 8](/blog/2026-11-12-numerical-pde-lecture-12/). Too much $D$ pushes it out on the left side again.
- **The height** of each mode decays like $e^{-D\omega^2 t}$. The decay is faster for large $\omega$, short waves. Sharp corners are made of short waves, so they are rounded off first. Over time the whole profile becomes **flat**.

This is the beauty of the Fourier view: we see stability and damping without computing all the eigenvalues of a matrix. Applying the same idea to the scheme instead of the PDE gives von Neumann analysis ([Lecture 11](/blog/2026-11-10-numerical-pde-lecture-11/), [Lecture 13](/blog/2026-11-17-numerical-pde-lecture-13/)).

**Good guy, bad guy.** Earlier, diffusion was the good guy that made schemes stable. For hyperbolic problems it is also a bad guy. If the scheme adds artificial diffusion $D$, then even a small $D$ makes every mode decay exponentially. After a long run nothing is left. For a short run the damage is small, and high-order schemes keep the details. This is why low-order schemes fail in long simulations.

**How much diffusion does upwind add?** (My own working.) [Lecture 12](/blog/2026-11-12-numerical-pde-lecture-12/) found $\epsilon = a\Delta x/2$ by looking at the space difference only. If we also expand the time step of forward Euler and use $u_{tt} = a^2 u_{xx}$, the upwind scheme matches

$$
u_t + a\,u_x = D\,u_{xx}, \qquad D = \frac{a\Delta x}{2}\,(1 - \nu), \qquad \nu = \frac{a\Delta t}{\Delta x},
$$

up to higher-order terms. So the Fourier formula predicts that a mode with wave number $\omega$ keeps the fraction $e^{-D\omega^2 t}$ of its height. Part 5 tests this.

## 8. Next: elliptic problems and the weak form

The hyperbolic part ends here. The next topic is the finite volume method for elliptic problems: can we also split the domain into cells and connect cell averages for a diffusion problem? The main reason to use finite volumes is **flux conservation**. It is not always needed, but when mass conservation matters, it is important. Otherwise classical finite differences are often enough.

The lecture started with a tool that we will need: the **weak form**. Take

$$
-\Delta u = f \ \text{in } \Omega, \qquad u = 0 \ \text{on } \partial\Omega
$$

(in 1D, $-u'' = f$). Multiply by a **test function** $v$ that is also zero on the boundary, and integrate. Integration by parts (the divergence theorem with $F = \nabla u$) moves one derivative from $u$ to $v$, and the boundary term vanishes because $v = 0$ there:

$$
\int_\Omega \nabla u \cdot \nabla v\,dx = \int_\Omega f\,v\,dx \qquad \text{for all } v \in H^1_0(\Omega).
$$

Here $H^1_0(\Omega)$ is the space of functions $v$ with $v$ and $\nabla v$ square-integrable and $v = 0$ on the boundary (a Sobolev space).

- Two derivatives on $u$ are a heavy load. In the weak form, $v$ carries half of it: one derivative each.
- A **hat function** (a tent: linear up, linear down) has corners, so it has no classical derivative there. But it is differentiable in the weak sense. This is the starting point of the finite element method.
- Why does testing work? If $\int_\Omega f\,v\,dx = 0$ for all $v$, then $f = 0$: if we may take $v = f$, we get $\int f^2\,dx = 0$. The real question is which class of $v$ is allowed. It is enough to use a dense set of test functions, like the rationals inside the reals. This way of thinking is also called the **method of weighted residuals**.

## 9. Experiment

I tested the main claims with small finite volume codes. Everything uses only the Python standard library. Parts 1–3 use Burgers' equation on $[0, 1]$ with the end values copied outward (outflow), and the time step at CFL number $0.5$ for the largest speed.

**Part 1: why the conservative form matters.** For data with $u \ge 0$, the upwind side is always the left, and two schemes look natural:

- **conservative**: $Q^{n+1}_i = Q^n_i - \frac{\Delta t}{\Delta x}\big(f(Q^n_i) - f(Q^n_{i-1})\big)$, the finite volume form with $f(u) = u^2/2$;
- **non-conservative**: $Q^{n+1}_i = Q^n_i - \frac{\Delta t}{\Delta x}\,Q^n_i\big(Q^n_i - Q^n_{i-1}\big)$, a direct discretization of $u_t + u\,u_x = 0$.

For smooth solutions both are consistent first-order schemes. I started with a jump at $x = 0.2$ and ran to $t = 0.6$. Case A goes from $1.5$ to $0$, so Rankine–Hugoniot gives $s = 0.75$ and the shock should be at $0.65$. Case B goes from $1.5$ to $0.5$, so $s = 1$ and the shock should be at $0.8$. The shock position is where $Q$ crosses the middle value.

| cells | A: conservative position | A: conservative $L^1$ error | A: non-conservative position | B: conservative position | B: conservative $L^1$ error | B: non-conservative position | B: non-conservative $L^1$ error |
|---|---|---|---|---|---|---|---|
| $100$ | $0.6502$ | $7.09 \times 10^{-3}$ | $0.2000$ | $0.8002$ | $8.97 \times 10^{-3}$ | $0.7195$ | $8.01 \times 10^{-2}$ |
| $200$ | $0.6501$ | $3.55 \times 10^{-3}$ | $0.2000$ | $0.8001$ | $4.48 \times 10^{-3}$ | $0.7220$ | $7.77 \times 10^{-2}$ |
| $400$ | $0.6500$ | $1.77 \times 10^{-3}$ | $0.2000$ | $0.8001$ | $2.24 \times 10^{-3}$ | $0.7233$ | $7.65 \times 10^{-2}$ |
| $800$ | $0.6500$ | $8.86 \times 10^{-4}$ | $0.2000$ | $0.8000$ | $1.12 \times 10^{-3}$ | $0.7240$ | $7.59 \times 10^{-2}$ |
| $1600$ | $0.6500$ | $4.43 \times 10^{-4}$ | $0.2000$ | $0.8000$ | $5.61 \times 10^{-4}$ | $0.7244$ | $7.56 \times 10^{-2}$ |

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>conservative</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>non-conservative</span><span class="viz-key"><span class="viz-swatch" style="background:#8e8e93"></span>exact</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Burgers&#x27; equation at time 0.6, starting from a jump from 1.5 to 0 at x = 0.2. The exact shock has moved to x = 0.65. The conservative scheme puts the jump at 0.65, spread over a few cells. The non-conservative scheme keeps the jump at 0.2: it never moves." class="viz-plot"><line x1="64" x2="560" y1="70.8" y2="70.8" class="viz-grid"/><text x="54" y="74.8" text-anchor="end" class="viz-tick">1.5</text><line x1="64" x2="560" y1="152.4" y2="152.4" class="viz-grid"/><text x="54" y="156.4" text-anchor="end" class="viz-tick">1</text><line x1="64" x2="560" y1="233.9" y2="233.9" class="viz-grid"/><text x="54" y="237.9" text-anchor="end" class="viz-tick">0.5</text><line x1="64" x2="560" y1="315.5" y2="315.5" class="viz-grid"/><text x="54" y="319.5" text-anchor="end" class="viz-tick">0</text><text x="64.0" y="362" text-anchor="middle" class="viz-tick">0</text><text x="163.2" y="362" text-anchor="middle" class="viz-tick">0.2</text><text x="262.4" y="362" text-anchor="middle" class="viz-tick">0.4</text><text x="361.6" y="362" text-anchor="middle" class="viz-tick">0.6</text><text x="460.8" y="362" text-anchor="middle" class="viz-tick">0.8</text><text x="560.0" y="362" text-anchor="middle" class="viz-tick">1</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">x</text><text x="64" y="14" class="viz-axis-title">u at time 0.6, 200 cells (start: 1.5 for x &lt; 0.2, 0 after)</text><path d="M65.2,70.8 L67.7,70.8 L70.2,70.8 L72.7,70.8 L75.2,70.8 L77.6,70.8 L80.1,70.8 L82.6,70.8 L85.1,70.8 L87.6,70.8 L90.0,70.8 L92.5,70.8 L95.0,70.8 L97.5,70.8 L100.0,70.8 L102.4,70.8 L104.9,70.8 L107.4,70.8 L109.9,70.8 L112.4,70.8 L114.8,70.8 L117.3,70.8 L119.8,70.8 L122.3,70.8 L124.8,70.8 L127.2,70.8 L129.7,70.8 L132.2,70.8 L134.7,70.8 L137.2,70.8 L139.6,70.8 L142.1,70.8 L144.6,70.8 L147.1,70.8 L149.6,70.8 L152.0,70.8 L154.5,70.8 L157.0,70.8 L159.5,70.8 L162.0,70.8 L164.4,70.8 L166.9,70.8 L169.4,70.8 L171.9,70.8 L174.4,70.8 L176.8,70.8 L179.3,70.8 L181.8,70.8 L184.3,70.8 L186.8,70.8 L189.2,70.8 L191.7,70.8 L194.2,70.8 L196.7,70.8 L199.2,70.8 L201.6,70.8 L204.1,70.8 L206.6,70.8 L209.1,70.8 L211.6,70.8 L214.0,70.8 L216.5,70.8 L219.0,70.8 L221.5,70.8 L224.0,70.8 L226.4,70.8 L228.9,70.8 L231.4,70.8 L233.9,70.8 L236.4,70.8 L238.8,70.8 L241.3,70.8 L243.8,70.8 L246.3,70.8 L248.8,70.8 L251.2,70.8 L253.7,70.8 L256.2,70.8 L258.7,70.8 L261.2,70.8 L263.6,70.8 L266.1,70.8 L268.6,70.8 L271.1,70.8 L273.6,70.8 L276.0,70.8 L278.5,70.8 L281.0,70.8 L283.5,70.8 L286.0,70.8 L288.4,70.8 L290.9,70.8 L293.4,70.8 L295.9,70.8 L298.4,70.8 L300.8,70.8 L303.3,70.8 L305.8,70.8 L308.3,70.8 L310.8,70.8 L313.2,70.8 L315.7,70.8 L318.2,70.8 L320.7,70.8 L323.2,70.8 L325.6,70.8 L328.1,70.8 L330.6,70.8 L333.1,70.8 L335.6,70.8 L338.0,70.8 L340.5,70.8 L343.0,70.8 L345.5,70.8 L348.0,70.8 L350.4,70.8 L352.9,70.8 L355.4,70.8 L357.9,70.8 L360.4,70.8 L362.8,70.8 L365.3,70.8 L367.8,70.8 L370.3,70.8 L372.8,70.8 L375.2,70.8 L377.7,70.8 L380.2,71.3 L382.7,76.5 L385.2,122.3 L387.6,258.8 L390.1,314.4 L392.6,315.5 L395.1,315.5 L397.6,315.5 L400.0,315.5 L402.5,315.5 L405.0,315.5 L407.5,315.5 L410.0,315.5 L412.4,315.5 L414.9,315.5 L417.4,315.5 L419.9,315.5 L422.4,315.5 L424.8,315.5 L427.3,315.5 L429.8,315.5 L432.3,315.5 L434.8,315.5 L437.2,315.5 L439.7,315.5 L442.2,315.5 L444.7,315.5 L447.2,315.5 L449.6,315.5 L452.1,315.5 L454.6,315.5 L457.1,315.5 L459.6,315.5 L462.0,315.5 L464.5,315.5 L467.0,315.5 L469.5,315.5 L472.0,315.5 L474.4,315.5 L476.9,315.5 L479.4,315.5 L481.9,315.5 L484.4,315.5 L486.8,315.5 L489.3,315.5 L491.8,315.5 L494.3,315.5 L496.8,315.5 L499.2,315.5 L501.7,315.5 L504.2,315.5 L506.7,315.5 L509.2,315.5 L511.6,315.5 L514.1,315.5 L516.6,315.5 L519.1,315.5 L521.6,315.5 L524.0,315.5 L526.5,315.5 L529.0,315.5 L531.5,315.5 L534.0,315.5 L536.4,315.5 L538.9,315.5 L541.4,315.5 L543.9,315.5 L546.4,315.5 L548.8,315.5 L551.3,315.5 L553.8,315.5 L556.3,315.5 L558.8,315.5" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><path d="M65.2,70.8 L67.7,70.8 L70.2,70.8 L72.7,70.8 L75.2,70.8 L77.6,70.8 L80.1,70.8 L82.6,70.8 L85.1,70.8 L87.6,70.8 L90.0,70.8 L92.5,70.8 L95.0,70.8 L97.5,70.8 L100.0,70.8 L102.4,70.8 L104.9,70.8 L107.4,70.8 L109.9,70.8 L112.4,70.8 L114.8,70.8 L117.3,70.8 L119.8,70.8 L122.3,70.8 L124.8,70.8 L127.2,70.8 L129.7,70.8 L132.2,70.8 L134.7,70.8 L137.2,70.8 L139.6,70.8 L142.1,70.8 L144.6,70.8 L147.1,70.8 L149.6,70.8 L152.0,70.8 L154.5,70.8 L157.0,70.8 L159.5,70.8 L162.0,70.8 L164.4,315.5 L166.9,315.5 L169.4,315.5 L171.9,315.5 L174.4,315.5 L176.8,315.5 L179.3,315.5 L181.8,315.5 L184.3,315.5 L186.8,315.5 L189.2,315.5 L191.7,315.5 L194.2,315.5 L196.7,315.5 L199.2,315.5 L201.6,315.5 L204.1,315.5 L206.6,315.5 L209.1,315.5 L211.6,315.5 L214.0,315.5 L216.5,315.5 L219.0,315.5 L221.5,315.5 L224.0,315.5 L226.4,315.5 L228.9,315.5 L231.4,315.5 L233.9,315.5 L236.4,315.5 L238.8,315.5 L241.3,315.5 L243.8,315.5 L246.3,315.5 L248.8,315.5 L251.2,315.5 L253.7,315.5 L256.2,315.5 L258.7,315.5 L261.2,315.5 L263.6,315.5 L266.1,315.5 L268.6,315.5 L271.1,315.5 L273.6,315.5 L276.0,315.5 L278.5,315.5 L281.0,315.5 L283.5,315.5 L286.0,315.5 L288.4,315.5 L290.9,315.5 L293.4,315.5 L295.9,315.5 L298.4,315.5 L300.8,315.5 L303.3,315.5 L305.8,315.5 L308.3,315.5 L310.8,315.5 L313.2,315.5 L315.7,315.5 L318.2,315.5 L320.7,315.5 L323.2,315.5 L325.6,315.5 L328.1,315.5 L330.6,315.5 L333.1,315.5 L335.6,315.5 L338.0,315.5 L340.5,315.5 L343.0,315.5 L345.5,315.5 L348.0,315.5 L350.4,315.5 L352.9,315.5 L355.4,315.5 L357.9,315.5 L360.4,315.5 L362.8,315.5 L365.3,315.5 L367.8,315.5 L370.3,315.5 L372.8,315.5 L375.2,315.5 L377.7,315.5 L380.2,315.5 L382.7,315.5 L385.2,315.5 L387.6,315.5 L390.1,315.5 L392.6,315.5 L395.1,315.5 L397.6,315.5 L400.0,315.5 L402.5,315.5 L405.0,315.5 L407.5,315.5 L410.0,315.5 L412.4,315.5 L414.9,315.5 L417.4,315.5 L419.9,315.5 L422.4,315.5 L424.8,315.5 L427.3,315.5 L429.8,315.5 L432.3,315.5 L434.8,315.5 L437.2,315.5 L439.7,315.5 L442.2,315.5 L444.7,315.5 L447.2,315.5 L449.6,315.5 L452.1,315.5 L454.6,315.5 L457.1,315.5 L459.6,315.5 L462.0,315.5 L464.5,315.5 L467.0,315.5 L469.5,315.5 L472.0,315.5 L474.4,315.5 L476.9,315.5 L479.4,315.5 L481.9,315.5 L484.4,315.5 L486.8,315.5 L489.3,315.5 L491.8,315.5 L494.3,315.5 L496.8,315.5 L499.2,315.5 L501.7,315.5 L504.2,315.5 L506.7,315.5 L509.2,315.5 L511.6,315.5 L514.1,315.5 L516.6,315.5 L519.1,315.5 L521.6,315.5 L524.0,315.5 L526.5,315.5 L529.0,315.5 L531.5,315.5 L534.0,315.5 L536.4,315.5 L538.9,315.5 L541.4,315.5 L543.9,315.5 L546.4,315.5 L548.8,315.5 L551.3,315.5 L553.8,315.5 L556.3,315.5 L558.8,315.5" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><path d="M65.2,70.8 L67.7,70.8 L70.2,70.8 L72.7,70.8 L75.2,70.8 L77.6,70.8 L80.1,70.8 L82.6,70.8 L85.1,70.8 L87.6,70.8 L90.0,70.8 L92.5,70.8 L95.0,70.8 L97.5,70.8 L100.0,70.8 L102.4,70.8 L104.9,70.8 L107.4,70.8 L109.9,70.8 L112.4,70.8 L114.8,70.8 L117.3,70.8 L119.8,70.8 L122.3,70.8 L124.8,70.8 L127.2,70.8 L129.7,70.8 L132.2,70.8 L134.7,70.8 L137.2,70.8 L139.6,70.8 L142.1,70.8 L144.6,70.8 L147.1,70.8 L149.6,70.8 L152.0,70.8 L154.5,70.8 L157.0,70.8 L159.5,70.8 L162.0,70.8 L164.4,70.8 L166.9,70.8 L169.4,70.8 L171.9,70.8 L174.4,70.8 L176.8,70.8 L179.3,70.8 L181.8,70.8 L184.3,70.8 L186.8,70.8 L189.2,70.8 L191.7,70.8 L194.2,70.8 L196.7,70.8 L199.2,70.8 L201.6,70.8 L204.1,70.8 L206.6,70.8 L209.1,70.8 L211.6,70.8 L214.0,70.8 L216.5,70.8 L219.0,70.8 L221.5,70.8 L224.0,70.8 L226.4,70.8 L228.9,70.8 L231.4,70.8 L233.9,70.8 L236.4,70.8 L238.8,70.8 L241.3,70.8 L243.8,70.8 L246.3,70.8 L248.8,70.8 L251.2,70.8 L253.7,70.8 L256.2,70.8 L258.7,70.8 L261.2,70.8 L263.6,70.8 L266.1,70.8 L268.6,70.8 L271.1,70.8 L273.6,70.8 L276.0,70.8 L278.5,70.8 L281.0,70.8 L283.5,70.8 L286.0,70.8 L288.4,70.8 L290.9,70.8 L293.4,70.8 L295.9,70.8 L298.4,70.8 L300.8,70.8 L303.3,70.8 L305.8,70.8 L308.3,70.8 L310.8,70.8 L313.2,70.8 L315.7,70.8 L318.2,70.8 L320.7,70.8 L323.2,70.8 L325.6,70.8 L328.1,70.8 L330.6,70.8 L333.1,70.8 L335.6,70.8 L338.0,70.8 L340.5,70.8 L343.0,70.8 L345.5,70.8 L348.0,70.8 L350.4,70.8 L352.9,70.8 L355.4,70.8 L357.9,70.8 L360.4,70.8 L362.8,70.8 L365.3,70.8 L367.8,70.8 L370.3,70.8 L372.8,70.8 L375.2,70.8 L377.7,70.8 L380.2,70.8 L382.7,70.8 L385.2,70.8 L387.6,315.5 L390.1,315.5 L392.6,315.5 L395.1,315.5 L397.6,315.5 L400.0,315.5 L402.5,315.5 L405.0,315.5 L407.5,315.5 L410.0,315.5 L412.4,315.5 L414.9,315.5 L417.4,315.5 L419.9,315.5 L422.4,315.5 L424.8,315.5 L427.3,315.5 L429.8,315.5 L432.3,315.5 L434.8,315.5 L437.2,315.5 L439.7,315.5 L442.2,315.5 L444.7,315.5 L447.2,315.5 L449.6,315.5 L452.1,315.5 L454.6,315.5 L457.1,315.5 L459.6,315.5 L462.0,315.5 L464.5,315.5 L467.0,315.5 L469.5,315.5 L472.0,315.5 L474.4,315.5 L476.9,315.5 L479.4,315.5 L481.9,315.5 L484.4,315.5 L486.8,315.5 L489.3,315.5 L491.8,315.5 L494.3,315.5 L496.8,315.5 L499.2,315.5 L501.7,315.5 L504.2,315.5 L506.7,315.5 L509.2,315.5 L511.6,315.5 L514.1,315.5 L516.6,315.5 L519.1,315.5 L521.6,315.5 L524.0,315.5 L526.5,315.5 L529.0,315.5 L531.5,315.5 L534.0,315.5 L536.4,315.5 L538.9,315.5 L541.4,315.5 L543.9,315.5 L546.4,315.5 L548.8,315.5 L551.3,315.5 L553.8,315.5 L556.3,315.5 L558.8,315.5" fill="none" stroke="#8e8e93" stroke-width="1.5" stroke-dasharray="4 4"/><text x="391.4" y="57.7" text-anchor="start" class="viz-label">conservative</text><text x="173.1" y="193.2" text-anchor="start" class="viz-label">non-conservative</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>Burgers' equation u_t + (u²/2)_x = 0 with a jump from 1.5 to 0 at x = 0.2, at time 0.6 (200 cells, time step at CFL number 0.5). The dashed gray line is the exact solution: a shock with speed 0.75. The table shows every fifth cell. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>x</th><th>conservative</th><th>non-conservative</th><th>exact</th></tr></thead><tbody><tr><td>0.0025</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.0275</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.0525</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.0775</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.1025</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.1275</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.1525</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.1775</td><td>1.5000</td><td>1.5000</td><td>1.5000</td></tr><tr><td>0.2025</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.2275</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.2525</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.2775</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.3025</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.3275</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.3525</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.3775</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.4025</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.4275</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.4525</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.4775</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.5025</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.5275</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.5525</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.5775</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.6025</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.6275</td><td>1.5000</td><td>0.0000</td><td>1.5000</td></tr><tr><td>0.6525</td><td>0.3478</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.6775</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.7025</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.7275</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.7525</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.7775</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.8025</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.8275</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.8525</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.8775</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.9025</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.9275</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.9525</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr><tr><td>0.9775</td><td>0.0000</td><td>0.0000</td><td>0.0000</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["conservative", "non-conservative", "exact"]; const colors = ["#2a78d6", "#eb6834", "#8e8e93"];const rows = [["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "1.5000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.5000", "0.0000", "1.5000"], ["1.4997", "0.0000", "1.5000"], ["1.4968", "0.0000", "1.5000"], ["1.4648", "0.0000", "1.5000"], ["1.1841", "0.0000", "1.5000"], ["0.3478", "0.0000", "0.0000"], ["0.0068", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"], ["0.0000", "0.0000", "0.0000"]]; const heads = ["x = 0.0025", "x = 0.0075", "x = 0.0125", "x = 0.0175", "x = 0.0225", "x = 0.0275", "x = 0.0325", "x = 0.0375", "x = 0.0425", "x = 0.0475", "x = 0.0525", "x = 0.0575", "x = 0.0625", "x = 0.0675", "x = 0.0725", "x = 0.0775", "x = 0.0825", "x = 0.0875", "x = 0.0925", "x = 0.0975", "x = 0.1025", "x = 0.1075", "x = 0.1125", "x = 0.1175", "x = 0.1225", "x = 0.1275", "x = 0.1325", "x = 0.1375", "x = 0.1425", "x = 0.1475", "x = 0.1525", "x = 0.1575", "x = 0.1625", "x = 0.1675", "x = 0.1725", "x = 0.1775", "x = 0.1825", "x = 0.1875", "x = 0.1925", "x = 0.1975", "x = 0.2025", "x = 0.2075", "x = 0.2125", "x = 0.2175", "x = 0.2225", "x = 0.2275", "x = 0.2325", "x = 0.2375", "x = 0.2425", "x = 0.2475", "x = 0.2525", "x = 0.2575", "x = 0.2625", "x = 0.2675", "x = 0.2725", "x = 0.2775", "x = 0.2825", "x = 0.2875", "x = 0.2925", "x = 0.2975", "x = 0.3025", "x = 0.3075", "x = 0.3125", "x = 0.3175", "x = 0.3225", "x = 0.3275", "x = 0.3325", "x = 0.3375", "x = 0.3425", "x = 0.3475", "x = 0.3525", "x = 0.3575", "x = 0.3625", "x = 0.3675", "x = 0.3725", "x = 0.3775", "x = 0.3825", "x = 0.3875", "x = 0.3925", "x = 0.3975", "x = 0.4025", "x = 0.4075", "x = 0.4125", "x = 0.4175", "x = 0.4225", "x = 0.4275", "x = 0.4325", "x = 0.4375", "x = 0.4425", "x = 0.4475", "x = 0.4525", "x = 0.4575", "x = 0.4625", "x = 0.4675", "x = 0.4725", "x = 0.4775", "x = 0.4825", "x = 0.4875", "x = 0.4925", "x = 0.4975", "x = 0.5025", "x = 0.5075", "x = 0.5125", "x = 0.5175", "x = 0.5225", "x = 0.5275", "x = 0.5325", "x = 0.5375", "x = 0.5425", "x = 0.5475", "x = 0.5525", "x = 0.5575", "x = 0.5625", "x = 0.5675", "x = 0.5725", "x = 0.5775", "x = 0.5825", "x = 0.5875", "x = 0.5925", "x = 0.5975", "x = 0.6025", "x = 0.6075", "x = 0.6125", "x = 0.6175", "x = 0.6225", "x = 0.6275", "x = 0.6325", "x = 0.6375", "x = 0.6425", "x = 0.6475", "x = 0.6525", "x = 0.6575", "x = 0.6625", "x = 0.6675", "x = 0.6725", "x = 0.6775", "x = 0.6825", "x = 0.6875", "x = 0.6925", "x = 0.6975", "x = 0.7025", "x = 0.7075", "x = 0.7125", "x = 0.7175", "x = 0.7225", "x = 0.7275", "x = 0.7325", "x = 0.7375", "x = 0.7425", "x = 0.7475", "x = 0.7525", "x = 0.7575", "x = 0.7625", "x = 0.7675", "x = 0.7725", "x = 0.7775", "x = 0.7825", "x = 0.7875", "x = 0.7925", "x = 0.7975", "x = 0.8025", "x = 0.8075", "x = 0.8125", "x = 0.8175", "x = 0.8225", "x = 0.8275", "x = 0.8325", "x = 0.8375", "x = 0.8425", "x = 0.8475", "x = 0.8525", "x = 0.8575", "x = 0.8625", "x = 0.8675", "x = 0.8725", "x = 0.8775", "x = 0.8825", "x = 0.8875", "x = 0.8925", "x = 0.8975", "x = 0.9025", "x = 0.9075", "x = 0.9125", "x = 0.9175", "x = 0.9225", "x = 0.9275", "x = 0.9325", "x = 0.9375", "x = 0.9425", "x = 0.9475", "x = 0.9525", "x = 0.9575", "x = 0.9625", "x = 0.9675", "x = 0.9725", "x = 0.9775", "x = 0.9825", "x = 0.9875", "x = 0.9925", "x = 0.9975"];const xs = [65.2, 67.7, 70.2, 72.7, 75.2, 77.6, 80.1, 82.6, 85.1, 87.6, 90.0, 92.5, 95.0, 97.5, 100.0, 102.4, 104.9, 107.4, 109.9, 112.4, 114.8, 117.3, 119.8, 122.3, 124.8, 127.2, 129.7, 132.2, 134.7, 137.2, 139.6, 142.1, 144.6, 147.1, 149.6, 152.0, 154.5, 157.0, 159.5, 162.0, 164.4, 166.9, 169.4, 171.9, 174.4, 176.8, 179.3, 181.8, 184.3, 186.8, 189.2, 191.7, 194.2, 196.7, 199.2, 201.6, 204.1, 206.6, 209.1, 211.6, 214.0, 216.5, 219.0, 221.5, 224.0, 226.4, 228.9, 231.4, 233.9, 236.4, 238.8, 241.3, 243.8, 246.3, 248.8, 251.2, 253.7, 256.2, 258.7, 261.2, 263.6, 266.1, 268.6, 271.1, 273.6, 276.0, 278.5, 281.0, 283.5, 286.0, 288.4, 290.9, 293.4, 295.9, 298.4, 300.8, 303.3, 305.8, 308.3, 310.8, 313.2, 315.7, 318.2, 320.7, 323.2, 325.6, 328.1, 330.6, 333.1, 335.6, 338.0, 340.5, 343.0, 345.5, 348.0, 350.4, 352.9, 355.4, 357.9, 360.4, 362.8, 365.3, 367.8, 370.3, 372.8, 375.2, 377.7, 380.2, 382.7, 385.2, 387.6, 390.1, 392.6, 395.1, 397.6, 400.0, 402.5, 405.0, 407.5, 410.0, 412.4, 414.9, 417.4, 419.9, 422.4, 424.8, 427.3, 429.8, 432.3, 434.8, 437.2, 439.7, 442.2, 444.7, 447.2, 449.6, 452.1, 454.6, 457.1, 459.6, 462.0, 464.5, 467.0, 469.5, 472.0, 474.4, 476.9, 479.4, 481.9, 484.4, 486.8, 489.3, 491.8, 494.3, 496.8, 499.2, 501.7, 504.2, 506.7, 509.2, 511.6, 514.1, 516.6, 519.1, 521.6, 524.0, 526.5, 529.0, 531.5, 534.0, 536.4, 538.9, 541.4, 543.9, 546.4, 548.8, 551.3, 553.8, 556.3, 558.8]; const steps = 199, width = 680;let current = -1;const show = (n) => { n = Math.max(0, Math.min(steps, n)); current = n; const x = xs[n]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[n][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

- The **conservative** scheme puts the shock at the right place, and its $L^1$ error halves with every refinement (order $1.00$). The total amount in $[0, 1]$ is also exactly right: $0.975$ in case A and $1.3$ in case B (start value plus inflow minus outflow).
- In case A the **non-conservative** scheme never moves the shock. The cell right of the jump has $Q_i = 0$, so the factor $Q_i$ kills the update in every step. The total amount stays at $0.3$ instead of $0.975$.
- In case B it moves, but with speed about $0.874$ instead of $1$. Refining the grid does not help: the speed converges, but to the wrong value, and the $L^1$ error stays near $0.076$. The total amount is about $1.224$ instead of $1.3$.

This is the practical meaning of section 3. The shock speed comes from the conservation law in integral form. A scheme in conservation form keeps the amount exactly, so its shocks move with the right speed. A scheme built on $u\,u_x$ does not know the integral form, and it can converge to a wrong "solution".

**Part 2: a fan.** Jump up from $0.5$ to $1.5$ at $x = 0.2$, conservative scheme, $t = 0.4$. The exact solution is the ramp $u = (x - 0.2)/t$ between $x = 0.4$ and $x = 0.8$.

| cells | $100$ | $200$ | $400$ | $800$ | $1600$ |
|---|---|---|---|---|---|
| $L^1$ error | $2.13 \times 10^{-2}$ | $1.28 \times 10^{-2}$ | $7.54 \times 10^{-3}$ | $4.35 \times 10^{-3}$ | $2.47 \times 10^{-3}$ |
| order | | $0.73$ | $0.77$ | $0.79$ | $0.82$ |
| max error | $8.92 \times 10^{-2}$ | $6.72 \times 10^{-2}$ | $4.96 \times 10^{-2}$ | $3.61 \times 10^{-2}$ | $2.61 \times 10^{-2}$ |

The jump opens into the fan, as section 2 says. The order is a bit below $1$, and the max error is the largest at the two corners of the ramp, where the exact solution has a kink.

**Part 3: the entropy condition in a scheme.** The data are $-1$ for $x < 0.5$ and $1$ for $x > 0.5$, the example of section 4. I compared two numerical fluxes at each wall:

- **Godunov flux**: solve the Riemann problem at the wall exactly and use the flux of the value there. In particular, if $Q_{i-1} < 0 < Q_i$, a fan crosses the wall, the value there is $0$, and the flux is $f(0) = 0$.
- **Sign flux**: take the upwind side from the sign of the Rankine–Hugoniot speed $(Q_{i-1} + Q_i)/2$ only. This looks reasonable, but it treats every jump as a shock.

At $t = 0.25$:

| cells | $100$ | $200$ | $400$ | $800$ | $1600$ |
|---|---|---|---|---|---|
| Godunov: $L^1$ error | $2.37 \times 10^{-2}$ | $1.46 \times 10^{-2}$ | $8.70 \times 10^{-3}$ | $5.09 \times 10^{-3}$ | $2.93 \times 10^{-3}$ |
| sign flux: $L^1$ error | $0.250$ | $0.250$ | $0.250$ | $0.250$ | $0.250$ |

With the sign flux, the jump never moves: both fluxes at the jump are $f(\pm 1) = 1/2$, so nothing changes, and the two middle cells stay exactly $-1$ and $1$. The scheme has found the weak solution that breaks the entropy condition. Its error $0.25$ is exactly the area between the jump and the fan, and refining does not reduce it. The Godunov flux opens the fan (at $1600$ cells, $828$ cells lie strictly between $-0.99$ and $0.99$), and its error goes to zero.

**Part 4: breaking time.** Periodic data $u_0(x) = 1 + 0.5\sin 2\pi x$ on $[0, 1)$, Godunov flux. Here $\min u_0' = -\pi$, so $t_b = 1/\pi \approx 0.318$. Before $t_b$ the steepest slope should be $\pi/(1 - \pi t)$. I measured the largest slope between neighbor cells, $\max_i |Q_{i+1} - Q_i|/\Delta x$, and the largest drop over six cells.

| cells | slope, $t = 0.1$ | slope, $t = 0.2$ | slope, $t = 0.3$ | drop over 6 cells, $t = 0.2$ | drop over 6 cells, $t = 0.5$ |
|---|---|---|---|---|---|
| $100$ | $4.43$ | $7.10$ | $13.2$ | $0.402$ | $0.905$ |
| $400$ | $4.54$ | $8.03$ | $24.0$ | $0.120$ | $0.959$ |
| $1600$ | $4.57$ | $8.34$ | $36.9$ | $0.031$ | $0.971$ |
| $3200$ | $4.58$ | $8.40$ | $42.6$ | $0.016$ | $0.973$ |
| exact | $4.58$ | $8.45$ | $54.6$ | $\to 0$ | $1$ |

At $t = 0.1$ and $0.2$ the measured slope converges to the formula. At $t = 0.3$, just before the break, the exact slope is $54.6$, and the grids need many more cells to see it. Before $t_b$ the drop over a fixed number of cells goes to zero (smooth solution); at $t = 0.5$ it goes toward $1$ instead, so there is a real jump. The exact jump at $t = 0.5$ is $1$ (my own calculation: the characteristic from the top of the sine wave reaches the shock exactly at this time). The total amount stays $1$ to all printed digits.

**Part 5: Fourier modes and upwind.** Now linear advection $q_t + q_x = 0$, periodic, $100$ cells, $\nu = 0.5$. I started with one mode $\sin 2\pi k x$, ran the upwind scheme once around ($200$ steps), and measured the height of the same mode at the end. Section 7 predicts $e^{-D\omega^2 t}$ with $\omega = 2\pi k$, $t = 1$, and $D = \Delta x(1 - \nu)/2 = 0.0025$. The exact answer for the scheme is $|g|^n$, the amplification factor of von Neumann analysis to the power of the number of steps.

| $k$ | $1$ | $2$ | $4$ | $8$ | $12$ |
|---|---|---|---|---|---|
| measured | $0.9060$ | $0.6737$ | $0.2053$ | $1.69 \times 10^{-3}$ | $4.74 \times 10^{-7}$ |
| $\lvert g\rvert^n$ | $0.9060$ | $0.6737$ | $0.2053$ | $1.69 \times 10^{-3}$ | $4.74 \times 10^{-7}$ |
| $e^{-D\omega^2 t}$ | $0.9060$ | $0.6738$ | $0.2062$ | $1.81 \times 10^{-3}$ | $6.73 \times 10^{-7}$ |

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>measured (upwind)</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>exp(−Dω²t)</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Amplitude of the mode sin 2 pi k x after one period with upwind, 100 cells, nu 0.5. It falls from 0.91 at k = 1 to 0.21 at k = 4 and 0.0017 at k = 8. The prediction exp(-D omega squared t) with D = 0.0025 lies on top for small k and is slightly too large for large k." class="viz-plot"><line x1="64" x2="560" y1="39.5" y2="39.5" class="viz-grid"/><text x="54" y="43.5" text-anchor="end" class="viz-tick">1</text><line x1="64" x2="560" y1="102.8" y2="102.8" class="viz-grid"/><text x="54" y="106.8" text-anchor="end" class="viz-tick">10⁻²</text><line x1="64" x2="560" y1="166.0" y2="166.0" class="viz-grid"/><text x="54" y="170.0" text-anchor="end" class="viz-tick">10⁻⁴</text><line x1="64" x2="560" y1="229.3" y2="229.3" class="viz-grid"/><text x="54" y="233.3" text-anchor="end" class="viz-tick">10⁻⁶</text><line x1="64" x2="560" y1="292.6" y2="292.6" class="viz-grid"/><text x="54" y="296.6" text-anchor="end" class="viz-tick">10⁻⁸</text><text x="81.7" y="362" text-anchor="middle" class="viz-tick">1</text><text x="117.1" y="362" text-anchor="middle" class="viz-tick">2</text><text x="188.0" y="362" text-anchor="middle" class="viz-tick">4</text><text x="258.9" y="362" text-anchor="middle" class="viz-tick">6</text><text x="329.7" y="362" text-anchor="middle" class="viz-tick">8</text><text x="400.6" y="362" text-anchor="middle" class="viz-tick">10</text><text x="471.4" y="362" text-anchor="middle" class="viz-tick">12</text><text x="542.3" y="362" text-anchor="middle" class="viz-tick">14</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">k (mode sin 2πkx)</text><text x="64" y="14" class="viz-axis-title">amplitude after one period (start: 1), log scale</text><path d="M81.7,40.8 L117.1,44.9 L152.6,51.7 L188.0,61.2 L223.4,73.5 L258.9,88.6 L294.3,106.5 L329.7,127.2 L365.1,150.8 L400.6,177.4 L436.0,206.9 L471.4,239.5 L506.9,275.3 L542.3,314.3" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="81.7" cy="40.8" r="3" fill="#2a78d6"/><circle cx="117.1" cy="44.9" r="3" fill="#2a78d6"/><circle cx="152.6" cy="51.7" r="3" fill="#2a78d6"/><circle cx="188.0" cy="61.2" r="3" fill="#2a78d6"/><circle cx="223.4" cy="73.5" r="3" fill="#2a78d6"/><circle cx="258.9" cy="88.6" r="3" fill="#2a78d6"/><circle cx="294.3" cy="106.5" r="3" fill="#2a78d6"/><circle cx="329.7" cy="127.2" r="3" fill="#2a78d6"/><circle cx="365.1" cy="150.8" r="3" fill="#2a78d6"/><circle cx="400.6" cy="177.4" r="3" fill="#2a78d6"/><circle cx="436.0" cy="206.9" r="3" fill="#2a78d6"/><circle cx="471.4" cy="239.5" r="3" fill="#2a78d6"/><circle cx="506.9" cy="275.3" r="3" fill="#2a78d6"/><circle cx="542.3" cy="314.3" r="3" fill="#2a78d6"/><path d="M81.7,40.8 L117.1,44.9 L152.6,51.7 L188.0,61.2 L223.4,73.4 L258.9,88.3 L294.3,105.9 L329.7,126.3 L365.1,149.3 L400.6,175.1 L436.0,203.6 L471.4,234.7 L506.9,268.6 L542.3,305.2" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="81.7" cy="40.8" r="3" fill="#eb6834"/><circle cx="117.1" cy="44.9" r="3" fill="#eb6834"/><circle cx="152.6" cy="51.7" r="3" fill="#eb6834"/><circle cx="188.0" cy="61.2" r="3" fill="#eb6834"/><circle cx="223.4" cy="73.4" r="3" fill="#eb6834"/><circle cx="258.9" cy="88.3" r="3" fill="#eb6834"/><circle cx="294.3" cy="105.9" r="3" fill="#eb6834"/><circle cx="329.7" cy="126.3" r="3" fill="#eb6834"/><circle cx="365.1" cy="149.3" r="3" fill="#eb6834"/><circle cx="400.6" cy="175.1" r="3" fill="#eb6834"/><circle cx="436.0" cy="203.6" r="3" fill="#eb6834"/><circle cx="471.4" cy="234.7" r="3" fill="#eb6834"/><circle cx="506.9" cy="268.6" r="3" fill="#eb6834"/><circle cx="542.3" cy="305.2" r="3" fill="#eb6834"/><text x="432.5" y="229.3" text-anchor="end" class="viz-label">measured (upwind)</text><text x="443.1" y="185.0" text-anchor="start" class="viz-label">exp(−Dω²t)</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>Upwind for q_t + q_x = 0 on a periodic grid with 100 cells and ν = 0.5. Each run starts with one mode sin 2πkx and goes once around (200 steps). The blue line is the measured amplitude. The orange line is exp(−Dω²t) with ω = 2πk, t = 1 and D = Δx(1 − ν)/2 = 0.0025. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>k (mode sin 2πkx)</th><th>measured (upwind)</th><th>exp(−Dω²t)</th></tr></thead><tbody><tr><td>1</td><td>9.060e-01</td><td>9.060e-01</td></tr><tr><td>2</td><td>6.737e-01</td><td>6.738e-01</td></tr><tr><td>3</td><td>4.108e-01</td><td>4.114e-01</td></tr><tr><td>4</td><td>2.053e-01</td><td>2.062e-01</td></tr><tr><td>5</td><td>8.394e-02</td><td>8.480e-02</td></tr><tr><td>6</td><td>2.804e-02</td><td>2.864e-02</td></tr><tr><td>7</td><td>7.631e-03</td><td>7.938e-03</td></tr><tr><td>8</td><td>1.688e-03</td><td>1.806e-03</td></tr><tr><td>9</td><td>3.026e-04</td><td>3.374e-04</td></tr><tr><td>10</td><td>4.378e-05</td><td>5.172e-05</td></tr><tr><td>11</td><td>5.092e-06</td><td>6.510e-06</td></tr><tr><td>12</td><td>4.739e-07</td><td>6.725e-07</td></tr><tr><td>13</td><td>3.510e-08</td><td>5.703e-08</td></tr><tr><td>14</td><td>2.056e-09</td><td>3.970e-09</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["measured (upwind)", "exp(\u2212D\u03c9\u00b2t)"]; const colors = ["#2a78d6", "#eb6834"];const rows = [["9.060e-01", "9.060e-01"], ["6.737e-01", "6.738e-01"], ["4.108e-01", "4.114e-01"], ["2.053e-01", "2.062e-01"], ["8.394e-02", "8.480e-02"], ["2.804e-02", "2.864e-02"], ["7.631e-03", "7.938e-03"], ["1.688e-03", "1.806e-03"], ["3.026e-04", "3.374e-04"], ["4.378e-05", "5.172e-05"], ["5.092e-06", "6.510e-06"], ["4.739e-07", "6.725e-07"], ["3.510e-08", "5.703e-08"], ["2.056e-09", "3.970e-09"]]; const heads = ["k = 1", "k = 2", "k = 3", "k = 4", "k = 5", "k = 6", "k = 7", "k = 8", "k = 9", "k = 10", "k = 11", "k = 12", "k = 13", "k = 14"];const xs = [81.7, 117.1, 152.6, 188.0, 223.4, 258.9, 294.3, 329.7, 365.1, 400.6, 436.0, 471.4, 506.9, 542.3]; const steps = 13, width = 680;let current = -1;const show = (n) => { n = Math.max(0, Math.min(steps, n)); current = n; const x = xs[n]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[n][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

- Each mode keeps its shape and only loses height, so a single Fourier mode is an exact eigenvector of the scheme. The measured value equals $|g|^n$ to all printed digits.
- The Fourier formula for the modified equation is very accurate for long waves and slightly too large for short waves, where the higher-order terms that I dropped start to matter. The main message holds: short waves die first, and very fast.
- **Long runs.** For the longest wave $k = 1$, the height after $1$, $5$, $10$ and $20$ periods is $0.906$, $0.610$, $0.373$ and $0.139$. The formula gives the same values to three digits. After twenty periods only $14\%$ of even the smoothest wave is left. This is the "nothing is left" of section 7.

The full scripts and the chart code are in [this site's repository](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/numerical-pde/lecture-17).

## Summary

1. For Burgers' equation the speed is $u$ itself. Characteristics are still straight lines, $X = x_0 + u_0(x_0)\,t$, but each one has its own speed.
2. Where $u_0$ increases, the lines spread into a **fan** (rarefaction), and even a jump becomes a ramp. Where $u_0$ decreases, the lines cross and a **shock** forms, at the breaking time $t_b = -1/\min u_0'$.
3. A **weak solution** satisfies the integral form. Its shocks move with the **Rankine–Hugoniot** speed $s = [\![f]\!]/[\![u]\!]$, which is $(u_- + u_+)/2$ for Burgers.
4. Weak solutions are not unique. The physical one is the limit of **vanishing viscosity**, and the **entropy condition** $f'(u_+) < s < f'(u_-)$ selects it: characteristics go into a shock, never out of it.
5. Schemes must be in **conservation form** to get the right shock speed, and the numerical flux must respect the entropy condition, or the scheme can converge to a wrong solution.
6. A Fourier mode turns $u_t + a u_x = D u_{xx}$ into the ODE $\hat u' = (-i\omega a - D\omega^2)\hat u$. Advection only shifts the mode. Diffusion multiplies its height by $e^{-D\omega^2 t}$, so short waves vanish first and long runs with a diffusive scheme go flat.
7. The next topic is elliptic problems. The **weak form** $\int \nabla u \cdot \nabla v = \int f v$ moves one derivative from $u$ to a test function $v$.
