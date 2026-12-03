---
title: "Numerical PDEs, Lecture 18: Finite Volumes for Diffusion and the Two-Point Flux"
description: "My notes on the eighteenth lecture: finite volumes for the Poisson equation, admissible orthogonal meshes, the flux balance on a cell, the two-point flux approximation (TPFA), why it gives the 5-point scheme on squares, a discrete integration by parts, and how 1D finite volumes differ from finite differences."
pubDate: 2026-12-03
project: numerical-pde
tags: [numerical PDEs, finite volume, elliptic, Poisson equation, TPFA, mesh, conservation, notes]
---

This is my summary of the eighteenth lecture in my numerical PDE course. I write the ideas in my own words and check them with a small experiment.

The course started with elliptic problems and finite differences, then moved to the heat equation, advection–diffusion, and hyperbolic conservation laws. For the hyperbolic part we learned finite volumes: we track the average over each cell and connect cells by fluxes ([Lecture 13](/blog/2026-11-17-numerical-pde-lecture-13/), [Lecture 14](/blog/2026-11-19-numerical-pde-lecture-14/)). The big advantage of finite volumes is **mass conservation**. This lecture brings the same idea back to the diffusion problem

$$
-\Delta u = f \ \text{in } \Omega, \qquad u = 0 \ \text{on } \partial\Omega .
$$

The weak form of this problem was in [Lecture 17, section 8](/blog/2026-12-01-numerical-pde-lecture-17/). One extra remark: if we put $v = u$ into the weak form, the left side becomes $\int_\Omega |\nabla u|^2\,dx$. This is the energy of the problem, and it must be finite. That is why the solution lives in $H^1$: both $u$ and $\nabla u$ are square-integrable. The subscript $0$ in $H^1_0$ is the boundary condition.

## 1. Cells, edges, and names

In 1D a cell is an interval $I_i = [x_{i-1/2}, x_{i+1/2}]$ with center $x_i$. "Cell", "interval" and "control volume" all mean the same thing here. Finite differences look for values at nodes. Finite volumes look for the **average** over each cell.

In 2D we cover the domain with tiles, like the tiles on a ceiling. The tiles must not overlap, and together they must cover the whole domain. This is a **partition** (or mesh). The tiles can be rectangles, triangles or general polygons. Triangles are the most common, because they fit any polygon.

The finite volume community uses these names:

- $K$ and $L$ are two neighbor cells.
- $\sigma = K|L$ is the edge they share. (Finite element people often write $e$ for an edge.)
- $|\sigma|$ (also written $m(\sigma)$) is the measure of the edge: its length in 2D, its area in 3D.
- $\partial K$ is the boundary of a cell: two end points for an interval, three edges for a triangle, four faces for a tetrahedron.
- $\nu_{K\sigma}$ is the unit normal on $\sigma$ that points out of $K$.

Each community has its own tradition, so the symbols change from book to book. That is the hard part. The ideas are not hard.

## 2. Admissible orthogonal meshes

The classical finite volume theory asks for a mesh with three properties. A mesh $\mathcal T$ of a polygon $\Omega$ is an **admissible orthogonal mesh** if:

1. Each cell $K$ is a convex polygon. Different cells do not overlap (their interiors are disjoint), and together they cover $\overline\Omega$.
2. Each cell has a **center** $x_K$ inside it.
3. If two cells share an edge $\sigma = K|L$, the segment $[x_K, x_L]$ is **perpendicular** to $\sigma$.

The size of the mesh is the largest cell diameter, $\operatorname{size}(\mathcal T) = \max_K \operatorname{diam}(K)$. For a rectangle the diameter is the diagonal.

The word "center" is a bit misleading. $x_K$ does not have to be the middle of the cell. It can be any point inside, but not just any point: the line between two neighbor centers must cross their shared edge at a right angle. Section 4 shows why this helps so much.

How do we find such centers? (My own notes.)

- **Rectangles:** take the middle point. The line between two middles is parallel to an axis and crosses the shared edge at a right angle.
- **Triangles:** take the **circumcenter**, the point where the three perpendicular bisectors of the sides meet. Two neighbor triangles share an edge, and both circumcenters lie on the perpendicular bisector of that edge. So the segment between them is automatically perpendicular to the edge.
- But the circumcenter is inside the triangle only if all angles are smaller than $90°$ (an acute triangle). For an obtuse triangle it falls outside, and the mesh is not admissible.
- **Voronoi cells** with their generating points also satisfy the condition by construction. In practice people build good meshes with Delaunay and Voronoi tools.
- The **centroid** (the average of the three corners) is usually *not* a good choice: the segment between two centroids is tilted. The experiment shows what this costs.

Can a center be outside its cell? No. The theory assumes an admissible mesh, so the mesh must have a good shape: convex cells and no very flat triangles. This is a question of mesh design and mesh quality. Modern methods relax some of these rules (for example, non-convex cells), but the classical method keeps them.

## 3. The flux balance on one cell

Integrate $-\Delta u = f$ over a single cell $K$ and use the divergence theorem. The integral of $-\Delta u = -\operatorname{div}(\nabla u)$ over $K$ becomes the outward flux through the edges of $K$:

$$
\int_K f\,dx = \sum_{\sigma \in \mathcal E_K} \underbrace{\left(-\int_\sigma \nabla u \cdot \nu_{K\sigma}\,ds\right)}_{\overline F_{K,\sigma}(u)} .
$$

Here $\mathcal E_K$ is the set of edges of $K$. We write the left side as $|K|\,f_K$, where $f_K = \frac{1}{|K|}\int_K f\,dx$ is the average of $f$ over the cell. (If $f$ is a constant, the average is that constant. That is what "average" means.)

Some remarks:

- The divergence theorem counts what flows **out**. So we must always know which cell is our reference. Here it is $K$.
- $\overline F_{K,\sigma}(u)$ with a bar is the **exact** flux through one edge. No approximation yet. Note that it is an integral over one edge, so it already contains the edge length. The sum over the edges is outside.
- In 1D the interfaces were points, left and right. In 2D they are edges. It is the same story as the numerical fluxes for hyperbolic problems.
- The balance says: what the source produces inside $K$ equals what flows out through its edges. This is mass conservation, on each cell. This **local conservation** is the heart of the finite volume method.

**Local conservativity.** The edge $\sigma = K|L$ is straight, so the outward normal of $K$ and the outward normal of $L$ point in opposite directions: $\nu_{K\sigma} + \nu_{L\sigma} = 0$. So

$$
\overline F_{K,\sigma}(u) = -\overline F_{L,\sigma}(u).
$$

What leaves $K$ enters $L$. The flux is continuous across the edge, and only the sign changes.

## 4. Unknowns and the two-point flux

How many unknowns and how many equations? We want a square system. A finite volume scheme has **one unknown per cell**, $u_K \approx u(x_K)$. In finite differences an unknown is a point value. Here $u_K$ is a representative value of the cell, and it comes from an integral, so it is linked to mass. A mesh with $18$ triangles has $u^{\mathcal T} = (u_K)_K \in \mathbb R^{18}$.

Now we replace each exact flux $\overline F_{K,\sigma}(u)$ by a **numerical flux** $F_{K,\sigma}(u^{\mathcal T})$ that only uses the cell values. Then the balance gives one equation per cell:

$$
\sum_{\sigma\in\mathcal E_K} F_{K,\sigma}(u^{\mathcal T}) = |K|\,f_K \qquad \text{for every cell } K.
$$

That is $18$ equations for $18$ unknowns. So the whole method is decided by one choice. People who work with finite volumes always ask: **"What is your numerical flux?"** The exact flux is unique, but there are infinitely many approximations.

**The two-point flux (TPFA).** The classical choice uses only two points, $x_K$ and $x_L$. It is more than twenty years old. Newer **multipoint** flux approximations (MPFA) look at more neighbors. They are much more complex, but also more accurate on general meshes.

Here is the idea. Write the vector from $x_K$ to $x_L$ as a length times a direction:

$$
x_L - x_K = d_{KL}\,\nu_{KL},
$$

where $d_{KL}$ is the distance and $\nu_{KL}$ is the unit vector from $K$ to $L$. Because the mesh is orthogonal, $\nu_{KL}$ is exactly the normal $\nu_{K\sigma}$ of the edge.

The quantity $\nabla u \cdot \nu$ is a **directional derivative**: how steep $u$ is in the direction $\nu$. Along that direction the problem is one-dimensional, and in 1D a derivative is approximated by a difference quotient. (If you rotate the picture, $\nu_{KL}$ is just the $x$ direction.) So, for $x$ on $\sigma$,

$$
\nabla u(x)\cdot\nu_{KL} = \frac{u(x_L) - u(x_K)}{d_{KL}} + O(\operatorname{size}(\mathcal T)).
$$

The exact flux is an integral over $\sigma$, and the true $\nabla u \cdot \nu$ changes along the edge. We replace it by one constant, the difference quotient. The integral of a constant over $\sigma$ is that constant times $|\sigma|$. Since $|\sigma|$ is of the size of the mesh, the error in the flux is $O(\operatorname{size}(\mathcal T)^2)$:

$$
\overline F_{K,\sigma}(u) = -|\sigma|\,\frac{u(x_L) - u(x_K)}{d_{KL}} + O(\operatorname{size}(\mathcal T)^2).
$$

This gives the **two-point flux** on an interior edge (watch the minus sign):

$$
F_{K,\sigma}(u^{\mathcal T}) = -|\sigma|\,\frac{u_L - u_K}{d_{KL}} .
$$

The formula is built so that the scheme is **conservative**: swap $K$ and $L$ and only the sign changes, $F_{K,\sigma} = -F_{L,\sigma}$. So we can simply write $F_{K,L}$.

**Why orthogonality matters.** (My own explanation.) The difference $(u_L - u_K)/d_{KL}$ measures the derivative in the direction from $x_K$ to $x_L$. The flux needs the derivative in the normal direction of $\sigma$. These are the same only if the segment is perpendicular to the edge. If it is tilted, the difference quotient also picks up some of the derivative *along* the edge, and the two-point flux no longer approximates the true flux.

## 5. Boundary edges

The boundary is always the hard part. When you write a program, the inside often works, but the boundary treatment breaks it. An edge on the boundary has no neighbor cell on the other side. Instead we use a point $x_\sigma$ on the edge itself. Let $d_{K\sigma}$ be the distance from $x_K$ to the edge, so that $x_\sigma - x_K = d_{K\sigma}\,\nu_{K\sigma}$. The boundary condition gives $u(x_\sigma) = 0$, so

$$
F_{K,\sigma}(u^{\mathcal T}) = -|\sigma|\,\frac{0 - u_K}{d_{K\sigma}} .
$$

The distance is now from the center to the edge, about half of a center-to-center distance. That is why the symbol is $d_{K\sigma}$ and not $d_{KL}$.

## 6. The TPFA scheme, VF4, and the 5-point stencil

Put everything together. The **TPFA scheme** looks for $u^{\mathcal T} = (u_K)_{K\in\mathcal T}$ with

$$
\begin{cases}
\displaystyle\sum_{\sigma\in\mathcal E_K} F_{K,\sigma}(u^{\mathcal T}) = |K|\,f_K & \text{for every cell } K,\\[2mm]
F_{K,\sigma}(u^{\mathcal T}) = -|\sigma|\,\dfrac{u_L - u_K}{d_{KL}} & \sigma = K|L \text{ inside},\\[2mm]
F_{K,\sigma}(u^{\mathcal T}) = -|\sigma|\,\dfrac{-u_K}{d_{K\sigma}} & \sigma \text{ on the boundary}.
\end{cases}
$$

With $N$ cells this is an $N\times N$ linear system.

- On a triangle mesh, a cell talks to its three neighbors through its three edges. With the cell itself, each equation uses **four** values. This scheme is often called **VF4**. "VF" is French for *volumes finis*, finite volumes.
- On a uniform Cartesian mesh, a cell has four neighbors (east, west, north, south), so each equation uses **five** values. It is the usual **5-point scheme** ([Lecture 3](/blog/2026-10-13-numerical-pde-lecture-3/)).

Let me check the last claim. (My own check.) Take square cells of side $h$ with centers in the middle. Then $|\sigma| = h$ and $d_{KL} = h$, so $F_{K,\sigma} = -(u_L - u_K)$. Add the four edges:

$$
4u_K - u_E - u_W - u_N - u_S = h^2 f_K
\quad\Longleftrightarrow\quad
\frac{4u_K - u_E - u_W - u_N - u_S}{h^2} = \frac{1}{|K|}\int_K f\,dx .
$$

The left side is exactly the 5-point formula. Only the right side is different: it is the **cell average** of $f$, not the value at the center. Section 8 shows the same thing in 1D.

Why did engineers like this scheme? It is simple and clear, it is easy to code, it conserves mass, and its **geometry is flexible**. With finite differences, a curved or slanted boundary becomes a staircase, and this takes a lot of work. With finite volumes, cell edges can be slanted.

Two more questions from the lecture:

- *Can one mesh mix triangles and rectangles?* Yes. Mesh generation is more flexible than with finite differences, but the mesh must still satisfy conditions like admissibility.
- *What if the domain is curved?* Approximate the curve by short straight pieces. The distance between a curve and its chord is $O(h^2)$, so this keeps the best possible order. Then the inside is a polygon, and we can cut it into triangles. Mesh generation is a big part of the work.

## 7. Piecewise constants and a discrete integration by parts

The unknown $u_K$ is one number per cell. So the natural discrete solution is a **piecewise constant** function:

$$
v^{\mathcal T}(x) = \sum_{K} v_K\,\mathbf 1_K(x),
$$

where $\mathbf 1_K$ is the indicator (characteristic) function of $K$: $1$ on $K$ and $0$ elsewhere. We treat $f^{\mathcal T} = (f_K)_K$ the same way. The natural norms copy the integrals, so they use the cell areas as weights:

$$
\|v^{\mathcal T}\|_{L^\infty} = \max_K |v_K|, \qquad \|v^{\mathcal T}\|_{L^2} = \Big(\sum_K |K|\,|v_K|^2\Big)^{1/2}.
$$

Finite volume methods are **non-conforming**. (A short note of my own: a piecewise constant function jumps across cell edges, so it has no weak derivative and is not in $H^1$. The discrete solution lives outside the space of the continuous problem.)

To work with gradients anyway, we use an **oriented difference quotient** on each edge:

$$
D_\sigma(u^{\mathcal T}) = \frac{u_L - u_K}{d_{KL}}\,\nu_{KL} \ \ (\sigma = K|L), \qquad
D_\sigma(u^{\mathcal T}) = \frac{0 - u_K}{d_{K\sigma}}\,\nu_{K\sigma} \ \ (\sigma \text{ on the boundary}).
$$

The direction is needed to get the signs right. For an interior edge, $D_{KL} = D_{LK}$, because both the difference and the direction flip.

**Lemma (discrete integration by parts).** If $u^{\mathcal T}$ solves the TPFA scheme, then for every $v^{\mathcal T}$

$$
\sum_{\sigma} d_\sigma\,|\sigma|\,D_\sigma(u^{\mathcal T})\cdot D_\sigma(v^{\mathcal T}) = \sum_K |K|\,v_K\,f_K ,
$$

where $d_\sigma = d_{KL}$ for an interior edge and $d_\sigma = d_{K\sigma}$ for a boundary edge. Local conservativity is the key to this result.

Here is the derivation. (I worked it out myself.) Multiply the equation of cell $K$ by $v_K$ and add over all cells. An interior edge $\sigma = K|L$ appears twice: once from $K$ with $v_K F_{K,\sigma}$, and once from $L$ with $v_L F_{L,\sigma} = -v_L F_{K,\sigma}$. Together:

$$
(v_K - v_L)\,F_{K,\sigma} = |\sigma|\,\frac{(u_L - u_K)(v_L - v_K)}{d_{KL}} = d_{KL}\,|\sigma|\,D_\sigma(u^{\mathcal T})\cdot D_\sigma(v^{\mathcal T}).
$$

A boundary edge gives $v_K F_{K,\sigma} = |\sigma|\,u_K v_K / d_{K\sigma}$, which is the same form. The right side is just $\sum_K v_K |K| f_K$.

This is the discrete twin of the weak form $\int \nabla u\cdot\nabla v = \int f v$. Put $v = u$, and the left side becomes

$$
\sum_{\sigma \text{ inside}} |\sigma|\,\frac{(u_L - u_K)^2}{d_{KL}} + \sum_{\sigma \text{ on boundary}} |\sigma|\,\frac{u_K^2}{d_{K\sigma}} \ \ge\ 0 ,
$$

a discrete version of the energy $\int |\nabla u|^2$. If $f = 0$, this sum is zero. Then every boundary cell has $u_K = 0$ and every pair of neighbors has the same value, so $u^{\mathcal T} = 0$. The matrix is invertible, and the scheme has exactly one solution.

## 8. Back to 1D: finite volumes vs finite differences

In 1D everything becomes very simple. Take $-u'' = f$ on an interval, with equal cells $|I_i| = h$. Integrate over the cell $I_i$ and use the fundamental theorem of calculus:

$$
-\int_{x_{i-1/2}}^{x_{i+1/2}} u''(x)\,dx = \int_{I_i} f\,dx
\quad\Longrightarrow\quad
-\big[u'(x_{i+1/2}) - u'(x_{i-1/2})\big] = \int_{I_i} f\,dx .
$$

In 1D an "edge" is a point, so there is no integral over it. The directional derivative is just the derivative. Approximate it at each interface with the two neighbor centers (the numerical flux):

$$
-\left[\frac{u_{i+1} - u_i}{h} - \frac{u_i - u_{i-1}}{h}\right] = \int_{I_i} f\,dx
\quad\Longrightarrow\quad
\frac{-u_{i-1} + 2u_i - u_{i+1}}{h^2} = \frac{1}{h}\int_{I_i} f(x)\,dx .
$$

The left side is our favorite 3-point difference ([Lecture 2](/blog/2026-10-08-numerical-pde-lecture-2/)). The only difference is the **right side**. Finite differences use the point value $f(x_i)$. Finite volumes use the **average** of $f$ over the cell. The average takes in information from the whole cell, so in some sense it is better. But in essence the two methods are close. It is more useful to understand this derivation than to memorize it.

How big is the difference? (My own addition.) For smooth $f$, a Taylor expansion gives

$$
\frac{1}{h}\int_{x_i - h/2}^{x_i + h/2} f\,dx = f(x_i) + \frac{h^2}{24}\,f''(x_i) + \cdots,
$$

so the two right sides differ by $O(h^2)$, and both schemes have the same order. The average really helps when $f$ jumps inside a cell, or when a point value has no meaning (for example, a source concentrated in a small region). Also, with averages the total source is exact: $\sum_i h\,\bar f_i = \int f\,dx$. The experiment shows both effects.

## 9. An edge unknown that disappears

Another way to build the same scheme starts with **two kinds of unknowns**: the cell values $u_K$ and edge values $u_\sigma$. On each half of the edge we use a one-sided flux, for example

$$
F_{K,\sigma} = -|\sigma|\,\frac{u_\sigma - u_K}{d_{K\sigma}}, \qquad F_{L,\sigma} = -|\sigma|\,\frac{u_\sigma - u_L}{d_{L\sigma}} .
$$

Now there are more unknowns than cell equations. The missing equations are the **flux continuity** conditions, $F_{K,\sigma} + F_{L,\sigma} = 0$ on every interior edge. But $u_\sigma$ is only a helper, so we eliminate it. (My own check of the algebra.) Solving the continuity condition for $u_\sigma$ gives a weighted average,

$$
u_\sigma = \frac{d_{L\sigma}\,u_K + d_{K\sigma}\,u_L}{d_{K\sigma} + d_{L\sigma}},
$$

and then $u_\sigma - u_K = \dfrac{d_{K\sigma}\,(u_L - u_K)}{d_{K\sigma} + d_{L\sigma}}$. Put this into $F_{K,\sigma}$:

$$
F_{K,\sigma} = -|\sigma|\,\frac{u_L - u_K}{d_\sigma}, \qquad d_\sigma = d_{K\sigma} + d_{L\sigma}.
$$

On an orthogonal mesh the edge point lies on the segment $[x_K, x_L]$, so $d_\sigma = d_{KL}$. This is exactly the two-point flux from section 4. In words: the two-point flux is what you get when you choose the edge value so that the flux from both sides is the same.

## 10. Experiment

I ran two small tests. The code is plain Python. Part 2 uses numpy for the sparse matrix–vector products and a conjugate gradient solve. All numbers below come from the script.

**Part 1: point value vs cell average in 1D.** I solve $-u'' = f$ on $(0, 1)$ with $u(0) = u(1) = 0$ and $N$ equal cells. The unknowns sit at the cell centers. Interior faces use $(u_{i+1} - u_i)/h$. The two wall faces use the half distance $h/2$, as in section 5. Both versions use **the same matrix**. Only the right side changes: $f(x_i)$ or the cell average of $f$.

First a source with a jump inside a cell: $f = 1$ for $x < 1/3$ and $f = 0$ after. The exact solution is a parabola on the left and a straight line on the right, so I can measure the error at the centers exactly. The point $1/3$ is never a cell edge or a cell center for these $N$, so one cell always contains the jump.

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>point value f(xᵢ)</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>cell average</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Largest error for -u&#x27;&#x27; = f with a jump in f at x = 1/3. With the point value on the right side the error falls like 1/N, from 6.9e-3 at N = 10 to 1.2e-4 at N = 640. With the cell average it falls like 1/N squared, from 1.2e-3 to 3.1e-7." class="viz-plot"><line x1="64" x2="560" y1="340.0" y2="340.0" class="viz-grid"/><text x="54" y="344.0" text-anchor="end" class="viz-tick">10⁻⁷</text><line x1="64" x2="560" y1="281.5" y2="281.5" class="viz-grid"/><text x="54" y="285.5" text-anchor="end" class="viz-tick">10⁻⁶</text><line x1="64" x2="560" y1="223.0" y2="223.0" class="viz-grid"/><text x="54" y="227.0" text-anchor="end" class="viz-tick">10⁻⁵</text><line x1="64" x2="560" y1="164.5" y2="164.5" class="viz-grid"/><text x="54" y="168.5" text-anchor="end" class="viz-tick">10⁻⁴</text><line x1="64" x2="560" y1="106.0" y2="106.0" class="viz-grid"/><text x="54" y="110.0" text-anchor="end" class="viz-tick">10⁻³</text><line x1="64" x2="560" y1="47.5" y2="47.5" class="viz-grid"/><text x="54" y="51.5" text-anchor="end" class="viz-tick">10⁻²</text><text x="88.0" y="362" text-anchor="middle" class="viz-tick">10</text><text x="162.7" y="362" text-anchor="middle" class="viz-tick">20</text><text x="237.3" y="362" text-anchor="middle" class="viz-tick">40</text><text x="312.0" y="362" text-anchor="middle" class="viz-tick">80</text><text x="386.7" y="362" text-anchor="middle" class="viz-tick">160</text><text x="461.3" y="362" text-anchor="middle" class="viz-tick">320</text><text x="536.0" y="362" text-anchor="middle" class="viz-tick">640</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">N (number of cells)</text><text x="64" y="14" class="viz-axis-title">largest error at the cell centers, log scale</text><path d="M88.0,57.1 L162.7,71.6 L237.3,90.9 L312.0,107.7 L386.7,125.7 L461.3,143.1 L536.0,160.8" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="88.0" cy="57.1" r="3" fill="#2a78d6"/><circle cx="162.7" cy="71.6" r="3" fill="#2a78d6"/><circle cx="237.3" cy="90.9" r="3" fill="#2a78d6"/><circle cx="312.0" cy="107.7" r="3" fill="#2a78d6"/><circle cx="386.7" cy="125.7" r="3" fill="#2a78d6"/><circle cx="461.3" cy="143.1" r="3" fill="#2a78d6"/><circle cx="536.0" cy="160.8" r="3" fill="#2a78d6"/><path d="M88.0,101.5 L162.7,136.2 L237.3,171.1 L312.0,206.2 L386.7,241.3 L461.3,276.5 L536.0,311.7" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="88.0" cy="101.5" r="3" fill="#eb6834"/><circle cx="162.7" cy="136.2" r="3" fill="#eb6834"/><circle cx="237.3" cy="171.1" r="3" fill="#eb6834"/><circle cx="312.0" cy="206.2" r="3" fill="#eb6834"/><circle cx="386.7" cy="241.3" r="3" fill="#eb6834"/><circle cx="461.3" cy="276.5" r="3" fill="#eb6834"/><circle cx="536.0" cy="311.7" r="3" fill="#eb6834"/><text x="410.7" y="94.3" text-anchor="start" class="viz-label">point value f(xᵢ)</text><text x="379.7" y="266.9" text-anchor="end" class="viz-label">cell average</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>−u″ = f on (0, 1) with u = 0 at both ends, f = 1 for x < 1/3 and 0 after. Both runs use the same matrix. Only the right side differs: the value of f at the cell center (blue, finite differences) or the average of f over the cell (orange, finite volumes). Log scale on both axes. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>N (number of cells)</th><th>point value f(xᵢ)</th><th>cell average</th></tr></thead><tbody><tr><td>10</td><td>6.861e-03</td><td>1.194e-03</td></tr><tr><td>20</td><td>3.878e-03</td><td>3.056e-04</td></tr><tr><td>40</td><td>1.817e-03</td><td>7.726e-05</td></tr><tr><td>80</td><td>9.368e-04</td><td>1.942e-05</td></tr><tr><td>160</td><td>4.608e-04</td><td>4.869e-06</td></tr><tr><td>320</td><td>2.322e-04</td><td>1.219e-06</td></tr><tr><td>640</td><td>1.156e-04</td><td>3.050e-07</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["point value f(x\u1d62)", "cell average"]; const colors = ["#2a78d6", "#eb6834"];const rows = [["6.861e-03", "1.194e-03"], ["3.878e-03", "3.056e-04"], ["1.817e-03", "7.726e-05"], ["9.368e-04", "1.942e-05"], ["4.608e-04", "4.869e-06"], ["2.322e-04", "1.219e-06"], ["1.156e-04", "3.050e-07"]]; const heads = ["N = 10", "N = 20", "N = 40", "N = 80", "N = 160", "N = 320", "N = 640"];const xs = [88.0, 162.7, 237.3, 312.0, 386.7, 461.3, 536.0]; const steps = 6, width = 680;let current = -1;const show = (n) => { n = Math.max(0, Math.min(steps, n)); current = n; const x = xs[n]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[n][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

| $N$ | $10$ | $20$ | $40$ | $80$ | $160$ | $320$ | $640$ |
|---|---|---|---|---|---|---|---|
| error, point value | $6.86\times10^{-3}$ | $3.88\times10^{-3}$ | $1.82\times10^{-3}$ | $9.37\times10^{-4}$ | $4.61\times10^{-4}$ | $2.32\times10^{-4}$ | $1.16\times10^{-4}$ |
| error, cell average | $1.19\times10^{-3}$ | $3.06\times10^{-4}$ | $7.73\times10^{-5}$ | $1.94\times10^{-5}$ | $4.87\times10^{-6}$ | $1.22\times10^{-6}$ | $3.05\times10^{-7}$ |
| total source, point value | $0.3000$ | $0.3500$ | $0.3250$ | $0.3375$ | $0.3313$ | $0.3344$ | $0.3328$ |

- With the cell average the error falls by $4$ each time $N$ doubles: order $1.97$ to $2.00$. With the point value it only falls by $2$: order $0.82$ to $1.09$. At $N = 640$ the average is $380$ times more accurate.
- The reason is the cell with the jump. The point value says "the whole cell gets $f = 1$" or "the whole cell gets $f = 0$". The average gives the right fraction.
- The last row is the total source $\sum_i h\,(\text{right side})_i$. The exact value is $\int f = 1/3$. With averages the total is $0.333333$ for every $N$. With point values it jumps around $1/3$: $0.300$, $0.350$, $0.325$, and so on.
- Both schemes are conservative. In both cases the total flux out through the two walls equals the total source of the discrete problem, to all printed digits. But the point-value scheme conserves the wrong amount.

Then a smooth source, $f = \pi^2\sin(\pi x)$ with exact $u = \sin(\pi x)$. Here both versions have order $2.00$, as the Taylor expansion of section 8 predicts. The average is still a bit better: at $N = 640$ the errors are $2.01\times10^{-6}$ (point value) and $1.00\times10^{-6}$ (average). The total source with averages is again exact, $2\pi = 6.283185$. With point values it is $6.309$ at $N = 10$ and $6.283192$ at $N = 640$.

**Part 2: TPFA on triangles, circumcenter vs centroid.** I solve $-\Delta u = f$ on a rhombus with angles $60°$ and $120°$ and $u = 0$ on the boundary. I chose the exact solution as the product of the four side equations,

$$
u = c\; y\,\Big(\tfrac{\sqrt3}{2} - y\Big)\big(\sqrt3\,x - y\big)\big(\sqrt3 - \sqrt3\,x + y\big), \qquad c = \tfrac{64}{9},
$$

so it vanishes on all four sides and its maximum is $1$. Then $f = -\Delta u$ is a polynomial of degree $2$, and the cell averages $f_K$ are exact (I use the edge-midpoint rule, which is exact for degree $2$ on a triangle). The mesh is the $60°$ triangle lattice with $n$ divisions per side ($2n^2$ triangles). I move every inner node in a random direction by up to $10\%$ of the side length $h$ (fixed seed). All angles stay below $78°$, so every triangle is acute and the circumcenters are inside.

I use exactly the TPFA formula of section 6 with two choices of $x_K$:

- **circumcenter**: the mesh is admissible and orthogonal. The largest deviation from $90°$ between $[x_K, x_L]$ and the edge is $3\times10^{-10}$ degrees (round-off).
- **centroid**: same formula, but orthogonality is broken. The worst tilt is $14°$ to $16°$.

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>circumcenter</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>centroid</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="L2 error of the two-point flux scheme on a perturbed triangle mesh. With circumcenters the error falls by four each time n doubles, from 6.4e-3 at n = 8 to 1.0e-4 at n = 64. With centroids it falls only by about two, from 1.0e-2 to 8.8e-4." class="viz-plot"><line x1="64" x2="560" y1="304.2" y2="304.2" class="viz-grid"/><text x="54" y="308.2" text-anchor="end" class="viz-tick">10⁻⁴</text><line x1="64" x2="560" y1="185.0" y2="185.0" class="viz-grid"/><text x="54" y="189.0" text-anchor="end" class="viz-tick">10⁻³</text><line x1="64" x2="560" y1="65.8" y2="65.8" class="viz-grid"/><text x="54" y="69.8" text-anchor="end" class="viz-tick">10⁻²</text><text x="105.0" y="362" text-anchor="middle" class="viz-tick">8 (128 cells)</text><text x="242.0" y="362" text-anchor="middle" class="viz-tick">16 (512 cells)</text><text x="378.9" y="362" text-anchor="middle" class="viz-tick">32 (2048 cells)</text><text x="515.9" y="362" text-anchor="middle" class="viz-tick">64 (8192 cells)</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">n (divisions per side)</text><text x="64" y="14" class="viz-axis-title">L² error at the cell centers, log scale</text><path d="M105.0,89.2 L242.0,159.4 L378.9,231.0 L515.9,302.7" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="105.0" cy="89.2" r="3" fill="#2a78d6"/><circle cx="242.0" cy="159.4" r="3" fill="#2a78d6"/><circle cx="378.9" cy="231.0" r="3" fill="#2a78d6"/><circle cx="515.9" cy="302.7" r="3" fill="#2a78d6"/><path d="M105.0,66.0 L242.0,116.2 L378.9,156.7 L515.9,191.4" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="105.0" cy="66.0" r="3" fill="#eb6834"/><circle cx="242.0" cy="116.2" r="3" fill="#eb6834"/><circle cx="378.9" cy="156.7" r="3" fill="#eb6834"/><circle cx="515.9" cy="191.4" r="3" fill="#eb6834"/><text x="423.0" y="286.3" text-anchor="end" class="viz-label">circumcenter</text><text x="423.0" y="155.2" text-anchor="start" class="viz-label">centroid</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>−Δu = f on a rhombus (angles 60° and 120°) with u = 0 on the boundary and a polynomial exact solution with max u = 1. The mesh is a triangle lattice with the inner nodes moved at random by up to 10% of h; all angles stay below 78°. Same two-point flux formula, two choices of the cell center. Log scale on both axes. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>n (divisions per side)</th><th>circumcenter</th><th>centroid</th></tr></thead><tbody><tr><td>8</td><td>6.364e-03</td><td>9.958e-03</td></tr><tr><td>16</td><td>1.640e-03</td><td>3.776e-03</td></tr><tr><td>32</td><td>4.113e-04</td><td>1.726e-03</td></tr><tr><td>64</td><td>1.031e-04</td><td>8.839e-04</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["circumcenter", "centroid"]; const colors = ["#2a78d6", "#eb6834"];const rows = [["6.364e-03", "9.958e-03"], ["1.640e-03", "3.776e-03"], ["4.113e-04", "1.726e-03"], ["1.031e-04", "8.839e-04"]]; const heads = ["n = 8", "n = 16", "n = 32", "n = 64"];const xs = [105.0, 242.0, 378.9, 515.9]; const steps = 3, width = 680;let current = -1;const show = (n) => { n = Math.max(0, Math.min(steps, n)); current = n; const x = xs[n]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[n][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

| $n$ (cells) | $8$ ($128$) | $16$ ($512$) | $32$ ($2048$) | $64$ ($8192$) |
|---|---|---|---|---|
| $L^2$ error, circumcenter | $6.36\times10^{-3}$ | $1.64\times10^{-3}$ | $4.11\times10^{-4}$ | $1.03\times10^{-4}$ |
| $L^2$ error, centroid | $9.96\times10^{-3}$ | $3.78\times10^{-3}$ | $1.73\times10^{-3}$ | $8.84\times10^{-4}$ |
| max error, circumcenter | $1.53\times10^{-2}$ | $4.57\times10^{-3}$ | $1.39\times10^{-3}$ | $4.21\times10^{-4}$ |
| max error, centroid | $2.37\times10^{-2}$ | $1.38\times10^{-2}$ | $7.37\times10^{-3}$ | $3.38\times10^{-3}$ |

The errors are measured at the centers, $u_K - u(x_K)$, with the discrete norms of section 7.

- With circumcenters the $L^2$ error has order $1.96$, $2.00$, $2.00$: second order, like the 5-point scheme on squares. The max error has order about $1.72$. The random mesh makes some cells a bit worse than others, but the trend is clear.
- With centroids the $L^2$ order is $1.40$, $1.13$, $0.97$: it drops to first order. At $n = 64$ the error is $8.6$ times larger than with circumcenters, and the gap grows each time we refine. The tilted segment measures a slightly wrong derivative on every edge (section 4), and this error does not shrink fast enough.
- **Conservation is exact in both cases.** If we add all cell equations, every interior flux appears twice with opposite signs and cancels. Only the boundary fluxes are left. So the total flux out through the boundary must equal $\int_\Omega f\,dx = 12.316806$. The measured relative gap is between $3\times10^{-16}$ and $1\times10^{-15}$, for both centers and all meshes. Conservation comes from the form of the scheme, not from its accuracy: even the less accurate centroid version conserves mass exactly.
- **The discrete integration by parts holds.** For each run I compare the energy $\sum_\sigma |\sigma|\,(\text{difference})^2/d$ with $\sum_K |K|\,u_K f_K$. The relative gap is at most $2\times10^{-15}$. The energy is $6.570$ at $n = 64$ with circumcenters.

The full scripts and the chart code are in [this site's repository](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/numerical-pde/lecture-18).

## Summary

1. For $-\Delta u = f$, finite volumes integrate the equation over each cell. The divergence theorem turns it into a **flux balance**: the source in $K$ equals the outward flux through the edges of $K$.
2. The flux leaving $K$ through $\sigma = K|L$ is the flux entering $L$ (**local conservativity**). This is mass conservation on every cell.
3. There is one unknown per cell, so the method is fixed by one choice: **"What is your numerical flux?"**
4. An **admissible orthogonal mesh** has convex cells, a center inside each cell, and $[x_K, x_L] \perp K|L$. For acute triangles the circumcenters work; for rectangles the middles; Voronoi cells work by construction.
5. The **two-point flux** is $F_{K,\sigma} = -|\sigma|\,(u_L - u_K)/d_{KL}$, and on a boundary edge $-|\sigma|\,(0 - u_K)/d_{K\sigma}$. It is a difference quotient for the directional derivative, so it needs orthogonality.
6. On triangles the scheme uses four values per cell (**VF4**). On squares it is the **5-point scheme**, with the cell average of $f$ on the right side.
7. The solution is piecewise constant, so the method is **non-conforming**. A **discrete integration by parts** mirrors the weak form, and with $v = u$ it shows that the solution is unique.
8. In 1D, finite volumes and finite differences give the same 3-point matrix. Only the right side differs: average or point value. The average keeps the total source exact and handles jumps in $f$ much better.
