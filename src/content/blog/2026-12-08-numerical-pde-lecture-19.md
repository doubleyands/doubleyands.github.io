---
title: "Numerical PDEs, Lecture 19: A First Look at Finite Elements"
description: "My notes on the nineteenth lecture: three forms of one problem (differential, minimization, variational), weak derivatives, H¹, the weak formulation, the Galerkin method with hat functions, the stiffness matrix, and why finite differences, finite volumes and finite elements all end with the same tridiagonal matrix in 1D."
pubDate: 2026-12-08
project: numerical-pde
tags: [numerical PDEs, finite element, Galerkin method, weak formulation, Sobolev space, stiffness matrix, notes]
---

This is my summary of the nineteenth lecture in my numerical PDE course. I write the ideas in my own words and check them with a small experiment.

So far we discretized the diffusion problem in two ways. Finite differences write the equation at nodes ([Lecture 2](/blog/2026-10-08-numerical-pde-lecture-2/)). Finite volumes balance fluxes on cells ([Lecture 18](/blog/2026-12-03-numerical-pde-lecture-18/)). This lecture adds the third classic way, the **finite element method**, in 1D. The ideas are the same in 2D and 3D, but 1D is much easier to see.

The model problem is the one we know well:

$$
\text{(D)}\qquad -u''(x) = f(x) \ \text{ in } (0,1), \qquad u(0) = u(1) = 0 .
$$

## 1. Three forms of one problem

We need three tools.

- The **inner product** of two functions, $(v, w) = \int_0^1 v(x)\,w(x)\,dx$. It is one number. It generalizes the dot product in $\mathbb R^n$: multiply entry by entry, then add (here: integrate).
- A **function space** $V$: functions that are continuous on $[0,1]$, have a piecewise continuous and bounded derivative, and satisfy $v(0) = v(1) = 0$. The point is that $V$ contains piecewise linear functions, which have corners.
- The **energy functional** $F(v) = \tfrac12 (v', v') - (f, v)$. You put in a function and get one number. It is often called the Dirichlet energy. In structural mechanics it is the total potential energy. (It is quadratic in $v$, not linear.)

With these tools the problem can be written in three ways:

- **(D) differential form:** the equation above.
- **(M) minimization form:** find $u \in V$ with $F(u) \le F(v)$ for all $v \in V$.
- **(V) variational form:** find $u \in V$ with $(u', v') = (f, v)$ for all $v \in V$.

These three forms are equivalent. This is the backbone of the theory. (V) is the weak form from [Lecture 17, section 8](/blog/2026-12-01-numerical-pde-lecture-17/). (M) says: among all candidate functions, the solution has the smallest energy. This is the same idea as minimizing a loss function in machine learning. Here the problem is convex, so there is only one minimum. Why a solution exists and is unique is beyond this lecture.

## 2. The finite element space and hat functions

$V$ is infinite dimensional, so a computer cannot work with it. We replace it by a finite dimensional space. Split $[0,1]$ into intervals with nodes $0 = x_0 < x_1 < \dots < x_N = 1$, the same kind of partition as before. The **mesh size** $h$ is the length of the longest interval. Here we only use a uniform mesh, $x_j = jh$ with $h = 1/N$.

$$
V_h = \{ v \in C([0,1]) : v \text{ is linear on each } [x_{j-1}, x_j],\ v(0) = v(1) = 0 \}.
$$

A function in $V_h$ is a broken line: straight inside each interval, continuous everywhere, and zero at both ends. (With parabolas on each interval we would get piecewise quadratics, and so on.) The solution we look for lives in this space, and so do the test functions.

A finite dimensional space has a basis, and the number of basis functions is its dimension. For $V_h$ the natural basis is the **hat functions** $\phi_1, \dots, \phi_{N-1}$. Each $\phi_j$ is in $V_h$ and has the **Kronecker delta property**

$$
\phi_j(x_k) = \begin{cases} 1 & j = k, \\ 0 & j \ne k. \end{cases}
$$

So $\phi_j$ is $1$ at its own node and $0$ at every other node. A straight line is fixed by two points, so these node values fix the whole function. The graph looks like a hat. The end nodes $x_0$ and $x_N$ get no hat, because every function in $V_h$ is zero there. So $N$ intervals give $N-1$ basis functions. The dimension is finite because there are finitely many intervals.

On a uniform mesh the formula is

$$
\phi_j(x) = \begin{cases} \dfrac{x - x_{j-1}}{h} & x_{j-1} \le x \le x_j, \\[2mm] \dfrac{x_{j+1} - x}{h} & x_j \le x \le x_{j+1}, \\[2mm] 0 & \text{otherwise.} \end{cases}
$$

To build it, ask two questions on each side: where is it $0$, and where is it $1$? For example, on the left piece the line is $0$ at $x_{j-1}$, so it has the form $(x - x_{j-1})/(\text{something})$. It is $1$ at $x_j$, so the something is $h$. The derivative is constant on each piece: $\phi_j' = 1/h$ on the left, $-1/h$ on the right, and $0$ elsewhere.

Every $v \in V_h$ is a linear combination of the hats, and the coefficients are just the node values:

$$
v(x) = \sum_{j=1}^{N-1} \alpha_j\,\phi_j(x), \qquad \alpha_j = v(x_j).
$$

Why? Put $x = x_k$. By the Kronecker delta property only the term $j = k$ survives, so $v(x_k) = \alpha_k$.

A small example of my own. Take $N = 5$ and $v = \phi_1 + 4\phi_2 + 2\phi_3 + 3\phi_4$. To draw it, mark the heights $0, 1, 4, 2, 3, 0$ at the nodes and connect them with straight lines. Halfway between $x_2$ and $x_3$, both $\phi_2$ and $\phi_3$ are $\tfrac12$ and the others are $0$, so $v = 4\cdot\tfrac12 + 2\cdot\tfrac12 = 3$, the midpoint of the line from $4$ to $2$. It also works the other way. A broken line with node values $-1, 0, 5, 1$ is $-\phi_1 + 5\phi_3 + \phi_4$. You just read off the numbers.

## 3. Weak derivatives: corners are fine, jumps are not

A hat function has no classical derivative at its top or at its feet. To use such functions as solutions, we need a wider idea of "derivative". Also, $-u''$ asks for two classical derivatives, which is too much. In the end one derivative is enough, in a weak sense.

**The classical starting point.** Let $u$ be differentiable and let $\phi$ be smooth with $\phi(a) = \phi(b) = 0$. We call $\phi$ a **test function**. Integrate the product rule $(u\phi)' = u'\phi + u\phi'$ from $a$ to $b$. The left side gives $u(b)\phi(b) - u(a)\phi(a) = 0$. So

$$
\int_a^b u\,\phi'\,dx = -\int_a^b u'\,\phi\,dx .
$$

The derivative moves from $u$ to its neighbor $\phi$. The boundary term disappears because the test function is zero at the ends.

**Definition (weak derivative in 1D).** A function $g \in L^1_{loc}(a,b)$ is the weak derivative of $u$ if

$$
\int_a^b u\,\phi'\,dx = -\int_a^b g\,\phi\,dx \qquad \text{for every } \phi \in C_c^\infty(a,b).
$$

Then we write $u' = g$ in the weak sense.

- $C_c^\infty(a,b)$ is the set of smooth functions that are zero near both ends ("compact support").
- $L^1_{loc}$ means: the integral over any bounded piece is finite. The constant $1$ on all of $\mathbb R$ is an example. Its integral over $\mathbb R$ is infinite, but over any bounded interval it is finite.
- In words: if some $g$ can play the role of $u'$ in the classical formula, we call $g$ the derivative.
- Why the minus sign? It comes from integration by parts. A generalization must give the old answer in the old case. If $u$ is differentiable, $g$ is just the usual $u'$.

**A corner.** (My own example; the lecture used a different one.) Take the ramp $r(x) = \max(x, 0)$ on $(-1, 1)$. It has a corner at $0$. Split the integral at the corner. On $(-1,0)$ the ramp is $0$, so that part is $0$. On $(0,1)$ integrate by parts:

$$
\int_{-1}^{1} r\,\phi'\,dx = \int_0^1 x\,\phi'\,dx = \big[x\phi\big]_0^1 - \int_0^1 1\cdot\phi\,dx = -\int_{-1}^{1} H\,\phi\,dx ,
$$

where $H(x) = 0$ for $x < 0$ and $H(x) = 1$ for $x > 0$. The boundary term is $1\cdot\phi(1) - 0\cdot\phi(0) = 0$. So the weak derivative of the ramp is the step $H$: just the slope on each side. There is no magic. Split at the corner and integrate by parts. The one point $x = 0$ does not matter, because a single point has no area. The key is that the term at $x = 0$ vanished. This happens because $r$ is **continuous** there: the value seen from the left equals the value seen from the right.

**A jump.** Now try the step $H$ itself:

$$
\int_{-1}^{1} H\,\phi'\,dx = \int_0^1 \phi'\,dx = \phi(1) - \phi(0) = -\phi(0).
$$

We would need a $g$ with $\int g\,\phi\,dx = \phi(0)$ for every test function. No ordinary function does this. The object that picks out the value at $0$ is the **Dirac delta** $\delta_0$, a point source. It is not a function but a distribution, and that goes beyond this course. Compared with the ramp, the term at $x = 0$ now does not cancel, because the values on the two sides are different.

So: **corners are allowed, jumps are not.** That is why $V_h$ uses *continuous* piecewise linear functions. The weak derivative of a broken line is the piecewise constant function of its slopes.

## 4. The spaces $H^1$ and $H^1_0$

$$
H^1(a,b) = \{ u \in L^2(a,b) : u' \in L^2(a,b) \}, \qquad \|u\|_{H^1}^2 = \int_a^b \big(|u|^2 + |u'|^2\big)\,dx,
$$

$$
H^1_0(a,b) = \{ u \in H^1(a,b) : u(a) = u(b) = 0 \}.
$$

$L^2$ is the set of square-integrable functions, and $u'$ is the weak derivative. So $H^1$ holds the functions whose value and slope both have finite energy. $H^1_0$ adds the zero boundary values. Every function in $V_h$ is in $H^1_0$.

## 5. The weak formulation

Start from $-u'' = f$ on $(a,b)$ with $u(a) = u(b) = 0$.

**Step 1.** Multiply by a test function $v$ with $v(a) = v(b) = 0$ and integrate:

$$
\int_a^b -u''\,v\,dx = \int_a^b f\,v\,dx .
$$

**Step 2.** Integrate by parts. The boundary term $[u'v]_a^b$ is zero because $v$ is zero at both ends:

$$
\int_a^b -u''\,v\,dx = \int_a^b u'\,v'\,dx - \big[u'v\big]_a^b = \int_a^b u'\,v'\,dx .
$$

**Weak formulation.** Find $u \in H^1_0(a,b)$ such that

$$
\int_a^b u'\,v'\,dx = \int_a^b f\,v\,dx \qquad \text{for every } v \in H^1_0(a,b).
$$

One derivative moved to the test function, the sign flipped, and the boundary term vanished. This is form (V) of section 1. The word "variational" comes from the calculus of variations, which links it to energy minimization.

The same steps work with a variable diffusion coefficient $k(x)$ and a reaction coefficient $c(x)$. For $-(k u')' + c u = f$ we get $\int k\,u'v' + \int c\,u\,v = \int f\,v$. The left side is called a bilinear form $a(u, v)$. The **Lax–Milgram theorem** gives existence and uniqueness, but that is beyond this lecture.

## 6. The Galerkin method

Now restrict both the solution and the test functions to $V_h$. In practice this means: put a subscript $h$ on everything.

**Galerkin method.** Find $u_h \in V_h$ such that

$$
\int_0^1 u_h'\,v_h'\,dx = \int_0^1 f\,v_h\,dx \qquad \text{for every } v_h \in V_h .
$$

It is the same weak equation, but tested only on a finite dimensional space. The unknown $u_h$ is fixed by finitely many node values. If we restrict form (M) instead, we get the **Ritz method**: minimize $F$ over $V_h$. For our problem both give the same $u_h$.

**Why (M) and (V) agree.** (A side note.) Put $w = u + \varepsilon v$ into $F$. With $(A+B)^2 = A^2 + 2AB + B^2$:

$$
F(u + \varepsilon v) = F(u) + \varepsilon\Big(\int_0^1 u'v'\,dx - \int_0^1 f\,v\,dx\Big) + \frac{\varepsilon^2}{2}\int_0^1 |v'|^2\,dx .
$$

This is a quadratic in $\varepsilon$. If $u$ is the minimizer, the linear coefficient must be zero for every $v$, and that is exactly the weak formulation. Conversely, if the weak formulation holds, then $F(u + v) - F(u) = \tfrac12 \int |v'|^2 \ge 0$, so $u$ is the minimizer. It is just calculus in $\varepsilon$.

## 7. From the Galerkin method to $A\mathbf x = \mathbf b$

**Step 1. Test only with the basis.** Testing with every $v_h$ sounds like infinitely many equations. But every $v_h$ is a combination $\sum_k \beta_k\phi_k$, and the integrals are linear. So if the equation holds for each $\phi_k$, multiply the $k$-th equation by $\beta_k$ and add: it holds for every $v_h$. We only need

$$
(u_h', \phi_k') = (f, \phi_k), \qquad k = 1, \dots, N-1 .
$$

**Step 2. Write $u_h$ in the basis.** Put $u_h = \sum_j \alpha_j\,\phi_j$, where the constants $\alpha_j$ are still unknown. Then $u_h' = \sum_j \alpha_j\,\phi_j'$.

**Step 3. Pull out the sum and the constants.** The inner product is an integral, so it is linear:

$$
\sum_{j=1}^{N-1} \alpha_j\,(\phi_j', \phi_k') = (f, \phi_k), \qquad k = 1, \dots, N-1 .
$$

**Step 4. Name the numbers.** Each $(\phi_j', \phi_k')$ is an integral, so it is one number. Write

$$
a_{kj} = \int_0^1 \phi_j'\,\phi_k'\,dx, \qquad b_k = \int_0^1 f\,\phi_k\,dx .
$$

**Step 5. Read it as a matrix.** Equation $k$ is row $k$. There are $N-1$ equations and $N-1$ unknowns:

$$
A\mathbf x = \mathbf b, \qquad \mathbf x = (\alpha_1, \dots, \alpha_{N-1})^T .
$$

$A$ is called the **stiffness matrix** (the name comes from structural mechanics) and $\mathbf b$ the **load vector**. Because $\alpha_j = u_h(x_j)$, the solution vector is the list of node values.

## 8. Properties of the stiffness matrix

1. **Symmetric.** $a_{ij} = \int \phi_i'\phi_j' = \int \phi_j'\phi_i' = a_{ji}$, because real numbers commute.
2. **Sparse.** The **support** of a function is where it is not zero. The support of $\phi_i$ is $[x_{i-1}, x_{i+1}]$. If two supports do not overlap, the product is zero everywhere and so is the integral: the two hats do not talk to each other. If $|i - j| = 2$, the supports touch at one node only, and one point adds nothing to an integral. Taking a derivative does not make the support larger. So $a_{ij} = 0$ when $|i - j| > 1$, and $A$ is **tridiagonal**.
3. **Positive definite.** For any vector $\mathbf x$,

$$
\mathbf x^T A\,\mathbf x = \sum_{i,j} \alpha_i\,(\phi_i', \phi_j')\,\alpha_j = \Big(\sum_i \alpha_i\phi_i',\ \sum_j \alpha_j\phi_j'\Big) = \int_0^1 |u_h'|^2\,dx \ \ge 0 .
$$

If it is zero, then $u_h' = 0$, so $u_h$ is constant. It is zero at both ends, so $u_h = 0$ and every $\alpha_j = 0$. So $\mathbf x^T A\mathbf x > 0$ for every nonzero $\mathbf x$. Then $A$ is invertible and the discrete solution is unique.

**Computing the entries.** On a uniform mesh, $\phi_j' = \pm 1/h$ on its two pieces. Split each integral at the nodes. The integral of a constant over a piece is the constant times $h$.

$$
a_{jj} = \int_{x_{j-1}}^{x_j} \frac{1}{h^2}\,dx + \int_{x_j}^{x_{j+1}} \frac{1}{h^2}\,dx = \frac1h + \frac1h = \frac2h .
$$

$\phi_j$ and $\phi_{j+1}$ are both nonzero only on $[x_j, x_{j+1}]$. There $\phi_j' = -1/h$ and $\phi_{j+1}' = 1/h$, so

$$
a_{j,j+1} = \Big(-\frac1h\Big)\Big(\frac1h\Big)\,h = -\frac1h .
$$

Everything else is $0$. Taking out the common factor,

$$
A = \frac1h \begin{pmatrix} 2 & -1 & & \\ -1 & 2 & -1 & \\ & \ddots & \ddots & \ddots \\ & & -1 & 2 \end{pmatrix}.
$$

This is our old friend: $2$ on the diagonal and $-1$ beside it. The finite difference matrix has $1/h^2$ in front, so the finite element matrix is $h$ times the finite difference matrix. It is worth doing this once by hand with a small $N$. You see the mechanism much better.

## 9. Three roads, one matrix

In 1D, for $-u'' = f$:

- **Finite differences** write the equation at each node and get the tridiagonal matrix.
- **Finite volumes** start from a flux balance on each cell, a very different idea, and get the same tridiagonal matrix ([Lecture 18, section 8](/blog/2026-12-03-numerical-pde-lecture-18/)).
- **Finite elements** start from the weak form and also get the same matrix, up to the factor $h$.

In special cases the three methods are identical. In general they differ, but they meet somewhere. Whatever the PDE and whatever the discretization, an infinite dimensional problem becomes a finite dimensional matrix equation $A\mathbf x = \mathbf b$. All roads lead to Rome.

**The right side is where they differ.** The source term is handled differently:

- finite differences: the point value $f(x_j)$;
- finite volumes: the average of $f$ over the cell around $x_j$;
- finite elements: the weighted integral $b_j = \int_0^1 f\,\phi_j\,dx$.

Let me check the constant case. (My own check.) If $f = c$ is constant, then $b_j = c\int \phi_j\,dx = c\,h$, the area of a triangle with base $2h$ and height $1$, times $c$. Divide the finite element row $\frac1h(-u_{j-1} + 2u_j - u_{j+1}) = c\,h$ by $h$ and you get exactly the finite difference row $\frac{1}{h^2}(-u_{j-1} + 2u_j - u_{j+1}) = c$. So for constant $f$ all three methods give the same equations. More generally, if $f$ is constant on each element with value $f_e$, then each element adds $f_e\,h/2$ to the load of each of its two nodes.

## 10. A look at 2D

The 2D problem is $-\Delta u = f$ in $\Omega$, $u = 0$ on $\partial\Omega$. Multiply by $v$ and use Green's formula (integration by parts in several dimensions). The boundary term vanishes because $v = 0$ there, and we get

$$
\int_\Omega \nabla u\cdot\nabla v\,dx = \int_\Omega f\,v\,dx .
$$

The derivative $u'$ simply became the gradient. We cover $\Omega$ with triangles (a triangulation), with no overlaps and no gaps, like the tiling for finite volumes. A 2D hat function looks like a tent: a pole at one node and flat triangles sloping down to the neighbor nodes. With $u_h = \sum_i u_i\phi_i$,

$$
A_{ji} = \int_\Omega \nabla\phi_i\cdot\nabla\phi_j\,dx, \qquad b_j = \int_\Omega f\,\phi_j\,dx .
$$

On paper it is the same formula, but the code is much more complex. A reaction term adds integrals of $\phi_i\phi_j$ (the mass matrix).

For a general $f$ we cannot compute $b_j$ by hand, so we use **quadrature** (numerical integration): the midpoint rule, the trapezoidal rule, Simpson's rule, or two-point Gauss quadrature. A rule that is a little more accurate than needed is a safe choice. There is no need to overdo it. The experiment shows why the choice matters.

## 11. Experiment

I solve $-u'' = f$ on $(0,1)$ with $u(0) = u(1) = 0$ and the exact solution $u(x) = e^{2x}\sin(\pi x)$, so

$$
f(x) = e^{2x}\big((\pi^2 - 4)\sin(\pi x) - 4\pi\cos(\pi x)\big).
$$

The mesh is uniform with $N$ elements. The script is plain Python with numpy (for Gauss points, one eigenvalue check and random numbers). All numbers below come from the script.

**Part 1: assembling the stiffness matrix.** I build $A$ the way finite element codes do: loop over the elements and add the small element matrix $\frac1h\begin{pmatrix}1 & -1\\ -1 & 1\end{pmatrix}$ into the rows and columns of the element's two nodes (skipping the boundary nodes). For $N = 4, 8, 16, 64$ the result equals $\frac1h\,\mathrm{tridiag}(-1, 2, -1)$ exactly (largest difference $0$). It is symmetric, and the number of nonzeros is $7, 19, 43, 187$, which is $3(N-1) - 2$: tridiagonal. The smallest eigenvalue is $2.343$ at $N = 4$ and $0.1542$ at $N = 64$, always positive. It matches the formula $\frac4h\sin^2(\pi h/2)$ to about $13$ digits (this formula is my addition; it comes from the eigenvectors $\sin(\pi x_j)$).

**Part 2: same matrix, four right sides.** I keep $A$ fixed and change only $b_j$:

- **FE load, exact:** $b_j = \int f\,\phi_j\,dx$, computed with $10$-point Gauss quadrature on each element (exact to round-off here);
- **point value (FD):** $b_j = h\,f(x_j)$, which is the finite difference scheme multiplied by $h$;
- **cell average (FV):** $b_j = \int_{x_j - h/2}^{x_j + h/2} f\,dx$, the vertex-centered finite volume scheme multiplied by $h$;
- **FE load, Simpson:** $b_j = \int f\,\phi_j\,dx$ with Simpson's rule on each element.

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>point value (FD)</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>cell average (FV)</span><span class="viz-key"><span class="viz-swatch" style="background:#1baf7a"></span>FE load, Simpson</span><span class="viz-key"><span class="viz-swatch" style="background:#eda100"></span>FE load, exact integral</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Largest nodal error for -u&#x27;&#x27; = f with u = e^(2x) sin(pi x), same tridiagonal matrix, four right sides. Point value and cell average fall like 1/N squared, from 1.4e-1 and 6.7e-2 at N = 4 to 3.3e-5 and 1.6e-5 at N = 256. The finite element load with Simpson&#x27;s rule falls like 1/N to the fourth, from 3.3e-3 to 2.0e-10. With the exact finite element load the nodal error is at round-off level, 1e-15 to 1e-13." class="viz-plot"><line x1="64" x2="560" y1="340.0" y2="340.0" class="viz-grid"/><text x="54" y="344.0" text-anchor="end" class="viz-tick">10⁻¹⁶</text><line x1="64" x2="560" y1="301.2" y2="301.2" class="viz-grid"/><text x="54" y="305.2" text-anchor="end" class="viz-tick">10⁻¹⁴</text><line x1="64" x2="560" y1="262.5" y2="262.5" class="viz-grid"/><text x="54" y="266.5" text-anchor="end" class="viz-tick">10⁻¹²</text><line x1="64" x2="560" y1="223.8" y2="223.8" class="viz-grid"/><text x="54" y="227.8" text-anchor="end" class="viz-tick">10⁻¹⁰</text><line x1="64" x2="560" y1="185.0" y2="185.0" class="viz-grid"/><text x="54" y="189.0" text-anchor="end" class="viz-tick">10⁻⁸</text><line x1="64" x2="560" y1="146.2" y2="146.2" class="viz-grid"/><text x="54" y="150.2" text-anchor="end" class="viz-tick">10⁻⁶</text><line x1="64" x2="560" y1="107.5" y2="107.5" class="viz-grid"/><text x="54" y="111.5" text-anchor="end" class="viz-tick">10⁻⁴</text><line x1="64" x2="560" y1="68.8" y2="68.8" class="viz-grid"/><text x="54" y="72.8" text-anchor="end" class="viz-tick">10⁻²</text><line x1="64" x2="560" y1="30.0" y2="30.0" class="viz-grid"/><text x="54" y="34.0" text-anchor="end" class="viz-tick">1</text><text x="82.0" y="362" text-anchor="middle" class="viz-tick">4</text><text x="158.7" y="362" text-anchor="middle" class="viz-tick">8</text><text x="235.5" y="362" text-anchor="middle" class="viz-tick">16</text><text x="312.2" y="362" text-anchor="middle" class="viz-tick">32</text><text x="389.0" y="362" text-anchor="middle" class="viz-tick">64</text><text x="465.7" y="362" text-anchor="middle" class="viz-tick">128</text><text x="542.4" y="362" text-anchor="middle" class="viz-tick">256</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">N (number of elements)</text><text x="64" y="14" class="viz-axis-title">largest error at the nodes, log scale</text><path d="M82.0,46.6 L158.7,58.4 L235.5,70.2 L312.2,81.9 L389.0,93.5 L465.7,105.2 L542.4,116.9" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="82.0" cy="46.6" r="3" fill="#2a78d6"/><circle cx="158.7" cy="58.4" r="3" fill="#2a78d6"/><circle cx="235.5" cy="70.2" r="3" fill="#2a78d6"/><circle cx="312.2" cy="81.9" r="3" fill="#2a78d6"/><circle cx="389.0" cy="93.5" r="3" fill="#2a78d6"/><circle cx="465.7" cy="105.2" r="3" fill="#2a78d6"/><circle cx="542.4" cy="116.9" r="3" fill="#2a78d6"/><path d="M82.0,52.8 L158.7,64.3 L235.5,76.1 L312.2,87.7 L389.0,99.4 L465.7,111.0 L542.4,122.7" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="82.0" cy="52.8" r="3" fill="#eb6834"/><circle cx="158.7" cy="64.3" r="3" fill="#eb6834"/><circle cx="235.5" cy="76.1" r="3" fill="#eb6834"/><circle cx="312.2" cy="87.7" r="3" fill="#eb6834"/><circle cx="389.0" cy="99.4" r="3" fill="#eb6834"/><circle cx="465.7" cy="111.0" r="3" fill="#eb6834"/><circle cx="542.4" cy="122.7" r="3" fill="#eb6834"/><path d="M82.0,78.0 L158.7,101.2 L235.5,124.5 L312.2,147.8 L389.0,171.2 L465.7,194.5 L542.4,217.8" fill="none" stroke="#1baf7a" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="82.0" cy="78.0" r="3" fill="#1baf7a"/><circle cx="158.7" cy="101.2" r="3" fill="#1baf7a"/><circle cx="235.5" cy="124.5" r="3" fill="#1baf7a"/><circle cx="312.2" cy="147.8" r="3" fill="#1baf7a"/><circle cx="389.0" cy="171.2" r="3" fill="#1baf7a"/><circle cx="465.7" cy="194.5" r="3" fill="#1baf7a"/><circle cx="542.4" cy="217.8" r="3" fill="#1baf7a"/><path d="M82.0,318.2 L158.7,318.2 L235.5,313.9 L312.2,300.0 L389.0,294.9 L465.7,291.6 L542.4,279.2" fill="none" stroke="#eda100" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="82.0" cy="318.2" r="3" fill="#eda100"/><circle cx="158.7" cy="318.2" r="3" fill="#eda100"/><circle cx="235.5" cy="313.9" r="3" fill="#eda100"/><circle cx="312.2" cy="300.0" r="3" fill="#eda100"/><circle cx="389.0" cy="294.9" r="3" fill="#eda100"/><circle cx="465.7" cy="291.6" r="3" fill="#eda100"/><circle cx="542.4" cy="279.2" r="3" fill="#eda100"/><text x="389.0" y="76.5" text-anchor="start" class="viz-label">point value (FD)</text><text x="312.2" y="109.4" text-anchor="end" class="viz-label">cell average (FV)</text><text x="312.2" y="173.4" text-anchor="end" class="viz-label">FE load, Simpson</text><text x="235.5" y="262.5" text-anchor="start" class="viz-label">FE load, exact integral</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>−u″ = f on (0, 1), u = 0 at both ends, exact solution u = e<sup>2x</sup> sin(πx). All four runs use the same matrix (1/h)·tridiag(−1, 2, −1). Only the right side b<sub>j</sub> differs. With the exact finite element load the nodal values are exact up to round-off. Log scale on both axes. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>N (number of elements)</th><th>point value (FD)</th><th>cell average (FV)</th><th>FE load, Simpson</th><th>FE load, exact integral</th></tr></thead><tbody><tr><td>4</td><td>1.393e-01</td><td>6.686e-02</td><td>3.341e-03</td><td>1.332e-15</td></tr><tr><td>8</td><td>3.411e-02</td><td>1.691e-02</td><td>2.116e-04</td><td>1.332e-15</td></tr><tr><td>16</td><td>8.398e-03</td><td>4.190e-03</td><td>1.326e-05</td><td>2.220e-15</td></tr><tr><td>32</td><td>2.104e-03</td><td>1.052e-03</td><td>8.290e-07</td><td>1.155e-14</td></tr><tr><td>64</td><td>5.256e-04</td><td>2.627e-04</td><td>5.182e-08</td><td>2.132e-14</td></tr><tr><td>128</td><td>1.314e-04</td><td>6.568e-05</td><td>3.239e-09</td><td>3.153e-14</td></tr><tr><td>256</td><td>3.284e-05</td><td>1.642e-05</td><td>2.026e-10</td><td>1.368e-13</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["point value (FD)", "cell average (FV)", "FE load, Simpson", "FE load, exact integral"]; const colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"];const rows = [["1.393e-01", "6.686e-02", "3.341e-03", "1.332e-15"], ["3.411e-02", "1.691e-02", "2.116e-04", "1.332e-15"], ["8.398e-03", "4.190e-03", "1.326e-05", "2.220e-15"], ["2.104e-03", "1.052e-03", "8.290e-07", "1.155e-14"], ["5.256e-04", "2.627e-04", "5.182e-08", "2.132e-14"], ["1.314e-04", "6.568e-05", "3.239e-09", "3.153e-14"], ["3.284e-05", "1.642e-05", "2.026e-10", "1.368e-13"]]; const heads = ["N = 4", "N = 8", "N = 16", "N = 32", "N = 64", "N = 128", "N = 256"];const xs = [82.0, 158.7, 235.5, 312.2, 389.0, 465.7, 542.4]; const steps = 6, width = 680;let current = -1;const show = (n) => { n = Math.max(0, Math.min(steps, n)); current = n; const x = xs[n]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[n][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

| $N$ | $4$ | $8$ | $16$ | $32$ | $64$ | $128$ | $256$ |
|---|---|---|---|---|---|---|---|
| point value (FD) | $1.39\times10^{-1}$ | $3.41\times10^{-2}$ | $8.40\times10^{-3}$ | $2.10\times10^{-3}$ | $5.26\times10^{-4}$ | $1.31\times10^{-4}$ | $3.28\times10^{-5}$ |
| cell average (FV) | $6.69\times10^{-2}$ | $1.69\times10^{-2}$ | $4.19\times10^{-3}$ | $1.05\times10^{-3}$ | $2.63\times10^{-4}$ | $6.57\times10^{-5}$ | $1.64\times10^{-5}$ |
| FE load, Simpson | $3.34\times10^{-3}$ | $2.12\times10^{-4}$ | $1.33\times10^{-5}$ | $8.29\times10^{-7}$ | $5.18\times10^{-8}$ | $3.24\times10^{-9}$ | $2.03\times10^{-10}$ |
| FE load, exact | $1.3\times10^{-15}$ | $1.3\times10^{-15}$ | $2.2\times10^{-15}$ | $1.2\times10^{-14}$ | $2.1\times10^{-14}$ | $3.2\times10^{-14}$ | $1.4\times10^{-13}$ |

(Largest error at the nodes, $\max_j |u_h(x_j) - u(x_j)|$.)

- **Point value and cell average are second order** (orders $1.98$ to $2.03$). This is the familiar result from [Lecture 2](/blog/2026-10-08-numerical-pde-lecture-2/).
- **The cell average is exactly twice as accurate** as the point value for large $N$ (ratio $0.500$ at $N = 256$). My explanation: a Taylor expansion gives $\int f\,\phi_j = h f(x_j) + \frac{h^3}{12} f''(x_j) + \dots$ and $\int_{x_j - h/2}^{x_j + h/2} f = h f(x_j) + \frac{h^3}{24} f''(x_j) + \dots$. The cell average sits halfway between the point value and the exact finite element load.
- **With Simpson's rule the error is fourth order** (orders $3.98$ to $4.00$).
- **With the exact load the node values are exact**, up to round-off ($10^{-15}$ to $10^{-13}$; the slow growth is round-off in the solve). This is special to 1D linear elements. The reason is below the list.
- **Finite differences are finite elements with a cheap quadrature.** The trapezoidal rule for $\int f\,\phi_j$ on each element uses only the end values, $f(x_j)\cdot 1$ and $f(x_{j\pm1})\cdot 0$, and gives exactly $h\,f(x_j)$. So the finite difference scheme is the finite element scheme with the trapezoidal rule. All the difference in the table comes from the right side.

**Why are the nodes exact?** (My addition.) Let $e = u - u_h$. Subtract the Galerkin equation from the weak formulation: $\int e'\,v_h' = 0$ for every $v_h \in V_h$. Choose $v_h = G_j$, the broken line with $G_j(x) = x(1 - x_j)$ for $x \le x_j$ and $G_j(x) = x_j(1 - x)$ for $x \ge x_j$. It has one corner, at the node $x_j$, so it is in $V_h$. Its slope is $1 - x_j$ on the left and $-x_j$ on the right, and $e(0) = e(1) = 0$, so

$$
0 = \int_0^1 e'\,G_j'\,dx = (1 - x_j)\,e(x_j) + x_j\,e(x_j) = e(x_j).
$$

In 2D this trick does not work, because the matching function is not piecewise linear. There the node values are not exact in general.

**Part 3: errors between the nodes.** The nodes are exact, but $u_h$ is still a broken line, so it is not exact between the nodes. With the exact load, $u_h$ is the piecewise linear interpolant of $u$ (same node values). I measure the $L^2$ error and the $H^1$ seminorm error $\big(\int |u' - u_h'|^2\big)^{1/2}$ with Gauss quadrature:

| $N$ | $4$ | $16$ | $64$ | $256$ |
|---|---|---|---|---|
| $L^2$ error | $2.50\times10^{-1}$ | $1.58\times10^{-2}$ | $9.90\times10^{-4}$ | $6.19\times10^{-5}$ |
| $H^1$ seminorm error | $3.17$ | $0.801$ | $0.200$ | $0.0501$ |

The $L^2$ error is second order (order $2.000$ at the end) and the slope error is first order (order $1.000$). These numbers are the same, to every printed digit, as the errors of the interpolant. A broken line cannot follow a curve between the nodes better than this.

**Part 4: energy.** With $N = 16$ the discrete energy is $F(u_h) = -32.7410$, and the energy of the exact solution is $F(u) = -33.0620$. The exact solution has the lower energy, as (M) says. The gap is $0.32105$, which equals $\tfrac12\int |u' - u_h'|^2 = 0.32105$. Then I added random perturbations $\varepsilon v$ with $v \in V_h$ and $\varepsilon = 0.1$ or $1$. In five trials, $F(u_h + \varepsilon v) - F(u_h)$ matched $\frac{\varepsilon^2}{2}\int |v'|^2$ to $13$ or more digits (for example $253.593719160463$ in both). The linear term in $\varepsilon$ is zero, exactly as in section 6. So $u_h$ is the minimizer of $F$ over $V_h$: Galerkin and Ritz give the same answer.

The full scripts and the chart code are in [this site's repository](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/numerical-pde/lecture-19).

## Summary

1. One problem has three forms: the differential equation (D), the energy minimization (M), and the variational (weak) form (V). They are equivalent.
2. A **weak derivative** moves the derivative to a test function by integration by parts. Continuous functions with corners have one; functions with jumps do not (the derivative of a jump is a Dirac delta). So finite elements use continuous broken lines.
3. $H^1_0$ holds the functions whose value and slope have finite energy and which vanish at the ends. The weak formulation asks $\int u'v' = \int f v$ for all $v$ in this space.
4. The **Galerkin method** asks the same thing only on the finite element space $V_h$. The basis is the **hat functions**, with $\phi_j(x_k) = \delta_{jk}$, so the coefficients are the node values.
5. Testing with each hat gives $A\mathbf x = \mathbf b$ with the **stiffness matrix** $a_{ij} = \int \phi_i'\phi_j'$ and the **load vector** $b_j = \int f\,\phi_j$. $A$ is symmetric, tridiagonal and positive definite.
6. On a uniform mesh $A = \frac1h\,\mathrm{tridiag}(-1, 2, -1)$: the same matrix as finite differences and finite volumes. The three methods differ only in the right side: point value, cell average, or weighted integral.
7. In the experiment the exact finite element load makes the node values exact in 1D, Simpson's rule gives fourth order, and the point value and cell average give second order. Between the nodes the error is that of the interpolant: second order in $L^2$, first order for the slope.
