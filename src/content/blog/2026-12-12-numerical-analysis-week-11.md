---
title: "Numerical Analysis, Week 11: The Rayleigh Quotient, Householder Reflections, and QR"
description: "The last week of the course: a cheap trick that doubles the speed of the power method for symmetric matrices, Householder reflections, the QR factorization and why it is unique up to signs, the QR method for all eigenvalues, and least squares with the generalized inverse. Checked with four small experiments."
pubDate: 2026-12-12
project: numerical-analysis
tags: [numerical analysis, linear algebra, eigenvalues, QR factorization, least squares, notes]
---

This is my summary of the eleventh and last week of a numerical analysis course. As before, I write the ideas in my own words and check some of them with a small experiment. The course follows K. E. Atkinson, *An Introduction to Numerical Analysis*.

[Week 10](/blog/2026-12-05-numerical-analysis-week-10/) ended with the power method. It finds one eigenvalue, the largest in size, and it is cheap. This week has four parts.

1. **The Rayleigh quotient.** A one-line change to the power method. For symmetric matrices it squares the convergence rate.
2. **Householder reflections and the QR factorization.** An orthogonal matrix that clears a column below the diagonal, and how a few of them give $A = QR$.
3. **The QR method.** A simple loop that gives **all** eigenvalues at once.
4. **Least squares.** What to do when $A$ is not square: the generalized inverse, and why the normal equation is risky.

## 1. The power method, briefly

Start from any nonzero $\mathbf{z}^{(0)}$ and repeat

$$
\mathbf{w}^{(m)} = A\mathbf{z}^{(m-1)}, \qquad \mathbf{z}^{(m)} = \mathbf{w}^{(m)} / \beta_m ,
$$

where $\beta_m$ is the entry of $\mathbf{w}^{(m)}$ with the largest size. The division keeps all entries of $\mathbf{z}^{(m)}$ at size $1$ or less. Without it, the vector grows (or shrinks) by about $|\lambda_1|$ at every step and soon overflows. The direction of $\mathbf{z}^{(m)}$ goes to an eigenvector of $\lambda_1$. An eigenvector is only fixed up to a constant, so its size and sign do not matter.

We stop when the vector hardly changes, $\|\mathbf{z}^{(m)} - \mathbf{z}^{(m-1)}\| < \varepsilon$, and estimate the eigenvalue by

$$
\lambda_1^{(m)} = \frac{\mathbf{u}^T\mathbf{w}^{(m)}}{\mathbf{u}^T\mathbf{z}^{(m-1)}}
$$

with some fixed nonzero vector $\mathbf{u}$. The error shrinks like $|\lambda_2/\lambda_1|^m$. Week 10 had two ways to speed this up: translation (shift the matrix to make the ratio smaller) and Aitken extrapolation. The most popular speed-up is the next one.

## 2. The Rayleigh quotient

The idea is very small: instead of a fixed $\mathbf{u}$, use $\mathbf{u} = \mathbf{z}^{(m)}$ itself. If $A$ is symmetric, the estimate becomes

$$
\lambda_1^{(m+1)} = \frac{(A\mathbf{z}^{(m)}, \mathbf{z}^{(m)})}{(\mathbf{z}^{(m)}, \mathbf{z}^{(m)})} = \frac{(\mathbf{w}^{(m+1)}, \mathbf{z}^{(m)})}{(\mathbf{z}^{(m)}, \mathbf{z}^{(m)})} ,
$$

with the standard inner product $(\cdot,\cdot)$. Nothing else in the method changes.

For a symmetric matrix, all eigenvalues are real and we can choose orthonormal eigenvectors $\mathbf{x}_1, \dots, \mathbf{x}_n$ (the principal axes theorem). This is what makes the analysis easy.

### It stays on one side

Write $\mathbf{z} = \alpha_1\mathbf{x}_1 + \cdots + \alpha_n\mathbf{x}_n$. Then $A\mathbf{z} = \sum_j \lambda_j\alpha_j\mathbf{x}_j$, and orthonormality kills all cross terms:

$$
\frac{(A\mathbf{z}, \mathbf{z})}{(\mathbf{z}, \mathbf{z})} = \frac{\sum_j \lambda_j\alpha_j^2}{\sum_j \alpha_j^2} .
$$

This is a weighted average of the eigenvalues with weights $\alpha_j^2 \ge 0$. So it is never larger than the largest eigenvalue. When $\lambda_1 > 0$, $\lambda_1$ is the largest eigenvalue, and the Rayleigh quotient approaches $\lambda_1$ **from below** and does not jump around it. (If $\lambda_1 < 0$, the same argument shows it approaches from above. In general its size is at most $|\lambda_1|$.)

### Why it is faster

In the power method, every $\mathbf{z}^{(m)}$ is a multiple of $A^m\mathbf{z}^{(0)}$, because each step multiplies by $A$ and divides by a number. Constants cancel in the quotient, so

$$
\lambda_1^{(m+1)} = \frac{(A^{m+1}\mathbf{z}^{(0)}, A^m\mathbf{z}^{(0)})}{(A^m\mathbf{z}^{(0)}, A^m\mathbf{z}^{(0)})} .
$$

Now write $\mathbf{z}^{(0)} = \sum_j \alpha_j\mathbf{x}_j$, so $A^m\mathbf{z}^{(0)} = \sum_j \alpha_j\lambda_j^m\mathbf{x}_j$. Using orthonormality again and dividing top and bottom by $\lambda_1^{2m}$:

$$
\lambda_1^{(m+1)} = \frac{\sum_j \alpha_j^2\lambda_j^{2m+1}}{\sum_j \alpha_j^2\lambda_j^{2m}}
= \lambda_1\,\frac{\alpha_1^2 + \sum_{j\ge2}\alpha_j^2(\lambda_j/\lambda_1)^{2m+1}}{\alpha_1^2 + \sum_{j\ge2}\alpha_j^2(\lambda_j/\lambda_1)^{2m}}
= \lambda_1\Big(1 + O\big(|\lambda_2/\lambda_1|^{2m}\big)\Big).
$$

The exponent is $2m$, not $m$. So the error ratio per step is $(\lambda_2/\lambda_1)^2$ instead of $|\lambda_2/\lambda_1|$. For example, a ratio of $0.9$ becomes $0.81$, and $0.5$ becomes $0.25$. Note that this is still **linear** convergence, only with a smaller rate. It is not quadratic convergence like Newton's method, where the new error is about the square of the old error.

## 3. A side note: CG and GMRES

Householder matrices also show up in GMRES, so here is a short reminder of the two Krylov methods.

- **CG** works when $A$ is symmetric positive definite. Each new search direction is automatically $A$-orthogonal to **all** earlier ones ([Week 10](/blog/2026-12-05-numerical-analysis-week-10/)), so we never need to store old directions.
- **GMRES** is for nonsymmetric (and possibly indefinite) $A$. There is no such automatic orthogonality. To build the 7th direction, we must make it orthogonal to the first six one by one, so we must store all of them. This makes GMRES more expensive. The orthogonalization is often done with Householder matrices.

Both methods build the same kind of search space, a Krylov subspace. They differ in how they choose directions inside it.

## 4. Householder matrices

Let $\mathbf{w} \in \mathbb{C}^n$ with $\|\mathbf{w}\|_2 = \sqrt{\mathbf{w}^*\mathbf{w}} = 1$ (if not, divide by its length). The Householder matrix is

$$
U = I - 2\mathbf{w}\mathbf{w}^* .
$$

Here $\mathbf{w}\mathbf{w}^*$ is an $n \times n$ matrix. Every column of it is a multiple of $\mathbf{w}$, so it has rank 1 and is singular. It is also Hermitian: $(\mathbf{w}\mathbf{w}^*)^* = \mathbf{w}\mathbf{w}^*$. Adding the identity turns it into a very nice matrix.

**$U$ is Hermitian.** $U^* = I - 2(\mathbf{w}^*)^*\mathbf{w}^* = I - 2\mathbf{w}\mathbf{w}^* = U$.

**$U$ is unitary (orthogonal in the real case).** Since $U^* = U$,

$$
U^*U = U^2 = I - 4\mathbf{w}\mathbf{w}^* + 4\mathbf{w}(\mathbf{w}^*\mathbf{w})\mathbf{w}^* = I - 4\mathbf{w}\mathbf{w}^* + 4\mathbf{w}\mathbf{w}^* = I ,
$$

using $\mathbf{w}^*\mathbf{w} = 1$. So $U^{-1} = U^* = U$.

**Why the 2? A mirror.** $U\mathbf{x} = \mathbf{x} - 2(\mathbf{w}^*\mathbf{x})\mathbf{w}$. The term $(\mathbf{w}^*\mathbf{x})\mathbf{w}$ is the part of $\mathbf{x}$ along $\mathbf{w}$. If we remove it once, we land on the plane orthogonal to $\mathbf{w}$ (a projection, which is singular). If we remove it twice, we go through the plane to the other side: a reflection. A reflection keeps lengths, and reflecting twice brings us back. This is exactly $U^*U = I$ and $U^2 = I$.

### Leaving the first rows alone

Now take $\mathbf{w}$ with zeros in the first $r - 1$ entries: $\mathbf{w} = [\,0, \dots, 0, \hat{\mathbf{w}}\,]$. Then $\mathbf{w}\mathbf{w}^*$ is zero except for the lower right block $\hat{\mathbf{w}}\hat{\mathbf{w}}^*$, and

$$
U = \begin{bmatrix} I_{r-1} & 0 \\ 0 & I - 2\hat{\mathbf{w}}\hat{\mathbf{w}}^* \end{bmatrix} .
$$

Multiply by blocks:

$$
UA = \begin{bmatrix} A_{11} & A_{12} \\ (I - 2\hat{\mathbf{w}}\hat{\mathbf{w}}^*)A_{21} & (I - 2\hat{\mathbf{w}}\hat{\mathbf{w}}^*)A_{22} \end{bmatrix} .
$$

So $UA$ does not change the first $r - 1$ **rows** of $A$, and in the same way $AU$ does not change the first $r - 1$ **columns**. This is the key to the QR factorization below.

### Clearing a column

**Goal.** Given a vector $\mathbf{b}$, choose $\mathbf{w} = [\,0_{r-1}, \mathbf{v}\,]$ so that

$$
U\mathbf{b} = [\,b_1, \dots, b_{r-1}, \alpha, 0, \dots, 0\,]^T .
$$

The first $r - 1$ entries stay (because of the block form), entry $r$ becomes some number $\alpha$, and everything below becomes zero. Let $\mathbf{d} = [b_r, \dots, b_n]^T$ be the part we change. In the real case we need

$$
(I - 2\mathbf{v}\mathbf{v}^T)\mathbf{d} = [\,\alpha, 0, \dots, 0\,]^T, \qquad \|\mathbf{v}\|_2 = 1. \tag{1}
$$

1. **Find $\alpha$.** A reflection keeps length, so $|\alpha| = \|\mathbf{d}\|_2 =: \beta$. We know $\alpha$ up to its sign.
2. **Name a scalar.** Let $p = \mathbf{v}^T\mathbf{d}$. Then (1) says $\mathbf{d} - 2p\mathbf{v} = [\alpha, 0, \dots, 0]^T$.
3. **Multiply by $\mathbf{v}^T$.** Using $\mathbf{v}^T\mathbf{v} = 1$, the left side gives $p - 2p = -p$ and the right side gives $\alpha v_1$. So $p = -\alpha v_1$.
4. **First entry.** $d_1 - 2pv_1 = \alpha$ becomes $d_1 + 2\alpha v_1^2 = \alpha$, so
   $$
   v_1^2 = \frac{1}{2}\Big(1 - \frac{d_1}{\alpha}\Big).
   $$
5. **Choose the sign.** Take $\mathrm{sign}(\alpha) = -\mathrm{sign}(d_1)$. Then $1 - d_1/\alpha = 1 + |d_1|/\beta$. This is "1 plus something", so there is no subtraction of nearly equal numbers, and $v_1$ is not small.
6. **The other entries.** Entry $j \ge 2$ of (1) says $d_j - 2pv_j = 0$, so $v_j = d_j/(2p)$.

The details matter less than the frame: a Householder matrix can turn any column into "one number, then zeros", and it does not touch the rows above.

**A small example.** Take $\mathbf{d} = (2, -1, 2)$, so $\beta = 3$. Since $d_1 > 0$, $\alpha = -3$. Then $v_1^2 = \frac12(1 + \frac23) = \frac56$, $p = 3v_1$, and $\mathbf{v} = (5, -1, 2)/\sqrt{30}$. The matrix is

$$
U = \frac{1}{15}\begin{bmatrix} -10 & 5 & -10 \\ 5 & 14 & 2 \\ -10 & 2 & 11 \end{bmatrix}, \qquad U\mathbf{d} = (-3, 0, 0).
$$

## 5. The QR factorization

We want $A = QR$ with $Q$ orthogonal and $R$ upper triangular. Use Householder matrices $P_r = I - 2\mathbf{w}^{(r)}\mathbf{w}^{(r)T}$, $r = 1, \dots, n-1$, with $\mathbf{w}^{(r)}$ zero in its first $r - 1$ entries.

- Choose $P_1$ so that the first column of $P_1A$ is $(\alpha_1, 0, \dots, 0)$.
- Choose $P_2$ so that the second column of $P_2P_1A$ is zero below the diagonal. $P_2$ does not touch row 1, and it maps the first column $(\alpha_1, 0, \dots, 0)$ to itself (the top block is $I$, and the bottom block multiplies zeros). So the zeros from step 1 survive.
- Repeat for every column. In the end

$$
R = P_{n-1}\cdots P_2P_1A
$$

is upper triangular. Each $P_r$ is symmetric and orthogonal, so $Q = P_1P_2\cdots P_{n-1}$ is orthogonal and $A = QR$.

LU and QR are the two most used direct factorizations. To solve $A\mathbf{x} = \mathbf{b}$ with QR:

| LU | QR |
|---|---|
| Solve $L\mathbf{y} = \mathbf{b}$ (forward substitution) | $\mathbf{y} = Q^T\mathbf{b}$ (only a multiplication) |
| Solve $U\mathbf{x} = \mathbf{y}$ (back substitution) | Solve $R\mathbf{x} = \mathbf{y}$ (back substitution) |

### Unique up to signs

The QR factorization of a nonsingular $A$ is unique **up to a sign diagonal matrix**. This means: if $A = Q_1R_1 = Q_2R_2$, then there is a diagonal $D$ with entries $\pm1$ such that

$$
Q_1 = Q_2D, \qquad R_2 = DR_1 .
$$

So we can flip the sign of a column of $Q$ if we flip the same row of $R$, and nothing else is free.

**A lemma first.** The inverse of an upper triangular matrix is upper triangular, and a product of upper triangular matrices is upper triangular. (The same holds for lower triangular.) To see the inverse part for a lower triangular $L$ with nonzero diagonal, solve $L\mathbf{y}_j = \mathbf{e}_j$ for each column $\mathbf{y}_j$ of $L^{-1}$ by forward substitution. The first $j - 1$ equations have zero on the right, so the first $j - 1$ entries of $\mathbf{y}_j$ are zero. That is exactly "lower triangular".

**Proof.** $A$ is nonsingular, so $R_1$ and $R_2$ are nonsingular.

1. Multiply $Q_1R_1 = Q_2R_2$ by $Q_2^T$ on the left and by $R_1^{-1}$ on the right:
   $$
   D := Q_2^TQ_1 = R_2R_1^{-1} .
   $$
   This gives $Q_1 = Q_2D$ and $R_2 = DR_1$. We still need to show that $D$ is a sign diagonal matrix.
2. By the lemma, $D = R_2R_1^{-1}$ is upper triangular, and so is $D^{-1} = R_1R_2^{-1}$.
3. $D$ is orthogonal: $DD^T = Q_2^TQ_1Q_1^TQ_2 = I$. So $D^{-1} = D^T$, which is **lower** triangular.
4. $D^{-1}$ is both upper and lower triangular, so it is diagonal. Then $D$ is diagonal too.
5. A diagonal matrix with $D^2 = DD^T = I$ has $d_{ii}^2 = 1$, so $d_{ii} = \pm 1$. $\blacksquare$

The trick is the transpose: orthogonality turns an upper triangular matrix into a lower triangular one, and only a diagonal matrix can be both. Note that step 1 uses $R_1^{-1}$, so we need $A$ to be nonsingular.

## 6. The QR method for all eigenvalues

The power method gives one eigenvalue. The most widely used general method for **all** eigenvalues is the QR method, and the loop is very simple:

$$
A_1 = A, \qquad A_m = Q_mR_m \ \ (\text{QR factorization}), \qquad A_{m+1} = R_mQ_m .
$$

Factor, then multiply in the other order.

**All $A_m$ have the same eigenvalues.** From $R_m = Q_m^TA_m$,

$$
A_{m+1} = R_mQ_m = Q_m^TA_mQ_m .
$$

So $A_{m+1}$ is orthogonally similar to $A_m$. Unrolling, $A_{m+1} = (Q_1\cdots Q_m)^TA\,(Q_1\cdots Q_m)$, which is similar to $A$.

**Where it goes.** Under mild conditions, $A_m$ tends to an upper triangular matrix (or a nearly triangular one with small $2 \times 2$ blocks) with the eigenvalues of $A$ on its diagonal. I do not go into the proof. It fits two facts we have seen without proof: every square matrix is unitarily similar to an upper triangular matrix with the eigenvalues on its diagonal (Schur), and for a symmetric matrix this triangular matrix is diagonal (principal axes). So for symmetric $A$, the off-diagonal entries of $A_m$ go to zero.

**Cost.** Each step needs a full QR factorization, which costs about as much as LU, and we need many steps. So the QR method is slow and expensive. But it gives every eigenvalue, and there are not many other general methods that do. The power method is the opposite: cheap and easy, but only one eigenvalue.

## 7. Least squares

If $A$ is $m \times n$ and not square, $A\mathbf{x} = \mathbf{b}$ may have no solution or many. So we pick the $\mathbf{x}$ that makes the residual as small as possible:

$$
\min_{\mathbf{x} \in \mathbb{R}^n} \|A\mathbf{x} - \mathbf{b}\|_2 . \tag{2}
$$

A minimizer $\mathbf{x}^*$ is called a least squares solution.

### The SVD and the generalized inverse

The singular value decomposition says that there are orthogonal $U$ ($n \times n$) and $V$ ($m \times m$) with

$$
V^TAU = F = \begin{bmatrix} \mathrm{diag}(\mu_1, \dots, \mu_r) & 0 \\ 0 & 0 \end{bmatrix} \quad (m \times n), \qquad \mu_1 \ge \cdots \ge \mu_r > 0 .
$$

The $\mu_i$ are the singular values of $A$, and $r$ is its rank. Since $V^T$ keeps lengths, (2) becomes a problem with the diagonal matrix $F$, and it is easy to solve entry by entry. The result is best written with the **generalized inverse**:

$$
F^+ = \begin{bmatrix} \mathrm{diag}(\mu_1^{-1}, \dots, \mu_r^{-1}) & 0 \\ 0 & 0 \end{bmatrix} \quad (n \times m), \qquad A^+ = UF^+V^T ,
$$

$$
\mathbf{x}^* = A^+\mathbf{b} .
$$

When the solution of (2) is not unique ($r < n$), this $\mathbf{x}^*$ is the one with the smallest length. If $A$ is square and nonsingular, $A^+ = A^{-1}$. So $A^+$ plays the role of the inverse for any matrix. It is often called the pseudo-inverse, but "generalized inverse" is the better name. Also note that $\mathbf{x}^*$ depends linearly on $\mathbf{b}$.

### The normal equation, and why to be careful

Another way: set the gradient of $f(\mathbf{x}) = \|A\mathbf{x} - \mathbf{b}\|_2^2$ to zero. This gives the **normal equation**

$$
A^TA\mathbf{x} = A^T\mathbf{b} .
$$

Any minimizer of (2) must satisfy it, and $A^TA$ is square. So it looks attractive. But there is a problem. With $A = VFU^T$, we get $A^TA = U(F^TF)U^T$, so the eigenvalues of $A^TA$ are $\mu_i^2$. When $A$ has full column rank,

$$
\mathrm{cond}_2(A^TA) = \frac{\mu_1^2}{\mu_n^2} = \big(\mathrm{cond}_2(A)\big)^2 .
$$

The condition number is **squared**. If $\mathrm{cond}_2(A) = 10^6$, then $\mathrm{cond}_2(A^TA) = 10^{12}$, and we can lose twice as many digits. This is the main reason to avoid the normal equation and to use QR or the SVD instead. Experiment D shows this.

With QR, write $A = QR$ where $Q$ is $m \times m$ orthogonal and $R$ is $m \times n$ with an upper triangular top block $R_1$ ($n \times n$). Then $\|A\mathbf{x} - \mathbf{b}\|_2 = \|R\mathbf{x} - Q^T\mathbf{b}\|_2$, and the best we can do is to solve $R_1\mathbf{x} = $ (first $n$ entries of $Q^T\mathbf{b}$). No product $A^TA$ is ever formed.

## 8. Experiments

The script uses Python with numpy. All numbers below come from running it.

### A. Power method against the Rayleigh quotient

I made a $5 \times 5$ symmetric matrix $A = Q\,\mathrm{diag}(6, 5, 2, 1, -3)\,Q^T$ with a random orthogonal $Q$. So $\lambda_1 = 6$ and $\lambda_2/\lambda_1 = 5/6$. I ran the power method from $\mathbf{z}^{(0)} = (1, 1, 1, 1, 1)$ and computed two estimates from the **same** vectors $\mathbf{z}^{(m)}$: the usual one with the fixed vector $\mathbf{u} = \mathbf{e}_1$, and the Rayleigh quotient.

| | Fixed $\mathbf{u} = \mathbf{e}_1$ | Rayleigh quotient |
|---|---|---|
| Measured rate per step | $0.834$ (steps 40 to 80) | $0.694$ (steps 20 to 60) |
| Theory | $5/6 = 0.833$ | $(5/6)^2 = 0.694$ |
| First step with error $< 10^{-8}$ | $123$ | $53$ |

The Rayleigh quotient was below $\lambda_1 = 6$ at every step, as the weighted-average argument says. It reached rounding level (error below $10^{-13}$) at step $85$.

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>power method, fixed u = e₁</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>Rayleigh quotient, u = z⁽ᵐ⁾</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Error of the largest eigenvalue estimate against the step number m, on a log scale, for a 5 by 5 symmetric matrix with eigenvalues 6, 5, 2, 1 and minus 3. With a fixed vector u the error falls by about 0.83 per step and is near 1e-11 after 160 steps. With the Rayleigh quotient it falls by about 0.69 per step, the square of 0.83, and reaches rounding level near step 85." class="viz-plot"><line x1="64" x2="560" y1="30.0" y2="30.0" class="viz-grid"/><text x="54" y="34.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">2</tspan></text><line x1="64" x2="560" y1="68.8" y2="68.8" class="viz-grid"/><text x="54" y="72.8" text-anchor="end" class="viz-tick">1</text><line x1="64" x2="560" y1="107.5" y2="107.5" class="viz-grid"/><text x="54" y="111.5" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−2</tspan></text><line x1="64" x2="560" y1="146.2" y2="146.2" class="viz-grid"/><text x="54" y="150.2" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−4</tspan></text><line x1="64" x2="560" y1="185.0" y2="185.0" class="viz-grid"/><text x="54" y="189.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−6</tspan></text><line x1="64" x2="560" y1="223.8" y2="223.8" class="viz-grid"/><text x="54" y="227.8" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−8</tspan></text><line x1="64" x2="560" y1="262.5" y2="262.5" class="viz-grid"/><text x="54" y="266.5" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−10</tspan></text><line x1="64" x2="560" y1="301.2" y2="301.2" class="viz-grid"/><text x="54" y="305.2" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−12</tspan></text><line x1="64" x2="560" y1="340.0" y2="340.0" class="viz-grid"/><text x="54" y="344.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−14</tspan></text><text x="64.0" y="362" text-anchor="middle" class="viz-tick">1</text><text x="123.3" y="362" text-anchor="middle" class="viz-tick">20</text><text x="185.7" y="362" text-anchor="middle" class="viz-tick">40</text><text x="248.1" y="362" text-anchor="middle" class="viz-tick">60</text><text x="310.4" y="362" text-anchor="middle" class="viz-tick">80</text><text x="372.8" y="362" text-anchor="middle" class="viz-tick">100</text><text x="435.2" y="362" text-anchor="middle" class="viz-tick">120</text><text x="497.6" y="362" text-anchor="middle" class="viz-tick">140</text><text x="560.0" y="362" text-anchor="middle" class="viz-tick">160</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">Step m</text><text x="64" y="14" class="viz-axis-title">Error |λ₁⁽ᵐ⁾ − λ₁|</text><path d="M64.0,62.5 L67.1,57.6 L70.2,73.9 L73.4,61.3 L76.5,76.2 L79.6,65.4 L82.7,71.9 L85.8,67.9 L89.0,70.5 L92.1,69.2 L95.2,70.2 L98.3,69.9 L101.4,70.5 L104.6,70.6 L107.7,71.0 L110.8,71.3 L113.9,71.8 L117.0,72.3 L120.2,72.9 L123.3,73.5 L126.4,74.2 L129.5,74.9 L132.6,75.8 L135.7,76.7 L138.9,77.6 L142.0,78.7 L145.1,79.8 L148.2,80.9 L151.3,82.1 L154.5,83.3 L157.6,84.6 L160.7,85.9 L163.8,87.3 L166.9,88.7 L170.1,90.1 L173.2,91.5 L176.3,92.9 L179.4,94.4 L182.5,95.9 L185.7,97.3 L188.8,98.8 L191.9,100.3 L195.0,101.8 L198.1,103.3 L201.3,104.8 L204.4,106.3 L207.5,107.9 L210.6,109.4 L213.7,110.9 L216.9,112.4 L220.0,114.0 L223.1,115.5 L226.2,117.0 L229.3,118.5 L232.5,120.1 L235.6,121.6 L238.7,123.1 L241.8,124.7 L244.9,126.2 L248.1,127.7 L251.2,129.3 L254.3,130.8 L257.4,132.3 L260.5,133.9 L263.6,135.4 L266.8,136.9 L269.9,138.5 L273.0,140.0 L276.1,141.5 L279.2,143.1 L282.4,144.6 L285.5,146.1 L288.6,147.7 L291.7,149.2 L294.8,150.7 L298.0,152.3 L301.1,153.8 L304.2,155.3 L307.3,156.9 L310.4,158.4 L313.6,159.9 L316.7,161.5 L319.8,163.0 L322.9,164.5 L326.0,166.1 L329.2,167.6 L332.3,169.1 L335.4,170.7 L338.5,172.2 L341.6,173.8 L344.8,175.3 L347.9,176.8 L351.0,178.4 L354.1,179.9 L357.2,181.4 L360.4,183.0 L363.5,184.5 L366.6,186.0 L369.7,187.6 L372.8,189.1 L375.9,190.6 L379.1,192.2 L382.2,193.7 L385.3,195.2 L388.4,196.8 L391.5,198.3 L394.7,199.8 L397.8,201.4 L400.9,202.9 L404.0,204.4 L407.1,206.0 L410.3,207.5 L413.4,209.0 L416.5,210.6 L419.6,212.1 L422.7,213.6 L425.9,215.2 L429.0,216.7 L432.1,218.2 L435.2,219.8 L438.3,221.3 L441.5,222.8 L444.6,224.4 L447.7,225.9 L450.8,227.4 L453.9,229.0 L457.1,230.5 L460.2,232.0 L463.3,233.6 L466.4,235.1 L469.5,236.6 L472.7,238.2 L475.8,239.7 L478.9,241.3 L482.0,242.8 L485.1,244.3 L488.3,245.9 L491.4,247.4 L494.5,248.9 L497.6,250.5 L500.7,252.0 L503.8,253.5 L507.0,255.1 L510.1,256.6 L513.2,258.1 L516.3,259.7 L519.4,261.2 L522.6,262.7 L525.7,264.3 L528.8,265.8 L531.9,267.3 L535.0,268.9 L538.2,270.4 L541.3,271.9 L544.4,273.5 L547.5,275.0 L550.6,276.5 L553.8,278.1 L556.9,279.6 L560.0,281.1" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="560.0" cy="281.1" r="4" fill="#2a78d6" stroke="#ffffff" stroke-width="2"/><path d="M64.0,52.6 L67.1,53.0 L70.2,56.1 L73.4,62.3 L76.5,70.1 L79.6,77.3 L82.7,82.8 L85.8,86.9 L89.0,90.3 L92.1,93.4 L95.2,96.5 L98.3,99.5 L101.4,102.5 L104.6,105.5 L107.7,108.5 L110.8,111.6 L113.9,114.6 L117.0,117.7 L120.2,120.7 L123.3,123.8 L126.4,126.9 L129.5,129.9 L132.6,133.0 L135.7,136.1 L138.9,139.1 L142.0,142.2 L145.1,145.3 L148.2,148.3 L151.3,151.4 L154.5,154.5 L157.6,157.5 L160.7,160.6 L163.8,163.7 L166.9,166.8 L170.1,169.8 L173.2,172.9 L176.3,176.0 L179.4,179.0 L182.5,182.1 L185.7,185.2 L188.8,188.2 L191.9,191.3 L195.0,194.4 L198.1,197.4 L201.3,200.5 L204.4,203.6 L207.5,206.6 L210.6,209.7 L213.7,212.8 L216.9,215.8 L220.0,218.9 L223.1,222.0 L226.2,225.1 L229.3,228.1 L232.5,231.2 L235.6,234.3 L238.7,237.3 L241.8,240.4 L244.9,243.5 L248.1,246.5 L251.2,249.6 L254.3,252.7 L257.4,255.7 L260.5,258.8 L263.6,261.9 L266.8,264.9 L269.9,268.0 L273.0,271.1 L276.1,274.1 L279.2,277.2 L282.4,280.3 L285.5,283.3 L288.6,286.4 L291.7,289.5 L294.8,292.6 L298.0,295.6 L301.1,298.7 L304.2,301.8 L307.3,304.8 L310.4,307.9 L313.6,311.0 L316.7,314.0 L319.8,317.1 L322.9,320.2 L326.0,323.4" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="326.0" cy="323.4" r="4" fill="#eb6834" stroke="#ffffff" stroke-width="2"/><text x="570.0" y="285.1" class="viz-label">fixed u</text><text x="336.0" y="327.4" class="viz-label">Rayleigh</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>Error of the estimate of the largest eigenvalue (λ₁ = 6) for a 5 × 5 symmetric matrix with eigenvalues 6, 5, 2, 1, −3, start z⁽⁰⁾ = (1, 1, 1, 1, 1), on a log scale. Both curves use the same vectors z⁽ᵐ⁾; only the vector u in the estimate is different. A line stops when the error drops below 10<sup>−13</sup>; after that only rounding is left ("rounding" in the table). Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>m</th><th>power method, fixed u = e₁</th><th>Rayleigh quotient, u = z⁽ᵐ⁾</th></tr></thead><tbody><tr><td>1</td><td>2.1</td><td>6.82</td></tr><tr><td>2</td><td>3.77</td><td>6.47</td></tr><tr><td>5</td><td>0.415</td><td>0.856</td></tr><tr><td>10</td><td>0.953</td><td>0.0532</td></tr><tr><td>20</td><td>0.571</td><td>1.44e-3</td></tr><tr><td>30</td><td>0.177</td><td>3.76e-5</td></tr><tr><td>40</td><td>0.0335</td><td>9.81e-7</td></tr><tr><td>50</td><td>5.57e-3</td><td>2.56e-8</td></tr><tr><td>60</td><td>9.03e-4</td><td>6.67e-10</td></tr><tr><td>70</td><td>1.46e-4</td><td>1.74e-11</td></tr><tr><td>80</td><td>2.36e-5</td><td>4.56e-13</td></tr><tr><td>100</td><td>6.15e-7</td><td>rounding</td></tr><tr><td>120</td><td>1.60e-8</td><td>rounding</td></tr><tr><td>140</td><td>4.18e-10</td><td>rounding</td></tr><tr><td>160</td><td>1.09e-11</td><td>rounding</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["fixed u", "Rayleigh"]; const colors = ["#2a78d6", "#eb6834"];const rows = [["2.1", "6.82"], ["3.77", "6.47"], ["0.545", "4.5"], ["2.43", "2.16"], ["0.415", "0.856"], ["1.49", "0.364"], ["0.686", "0.188"], ["1.1", "0.115"], ["0.813", "0.0769"], ["0.953", "0.0532"], ["0.839", "0.0372"], ["0.872", "0.026"], ["0.815", "0.0182"], ["0.806", "0.0127"], ["0.764", "8.85e-3"], ["0.736", "6.16e-3"], ["0.695", "4.29e-3"], ["0.657", "2.98e-3"], ["0.614", "2.07e-3"], ["0.571", "1.44e-3"], ["0.525", "1.00e-3"], ["0.48", "6.95e-4"], ["0.435", "4.83e-4"], ["0.39", "3.35e-4"], ["0.348", "2.33e-4"], ["0.308", "1.62e-4"], ["0.27", "1.12e-4"], ["0.236", "7.80e-5"], ["0.205", "5.41e-5"], ["0.177", "3.76e-5"], ["0.152", "2.61e-5"], ["0.13", "1.81e-5"], ["0.11", "1.26e-5"], ["0.0938", "8.75e-6"], ["0.0794", "6.07e-6"], ["0.067", "4.22e-6"], ["0.0565", "2.93e-6"], ["0.0475", "2.03e-6"], ["0.0399", "1.41e-6"], ["0.0335", "9.81e-7"], ["0.0281", "6.81e-7"], ["0.0235", "4.73e-7"], ["0.0197", "3.28e-7"], ["0.0164", "2.28e-7"], ["0.0137", "1.58e-7"], ["0.0115", "1.10e-7"], ["9.58e-3", "7.64e-8"], ["7.99e-3", "5.31e-8"], ["6.67e-3", "3.68e-8"], ["5.57e-3", "2.56e-8"], ["4.64e-3", "1.78e-8"], ["3.87e-3", "1.23e-8"], ["3.23e-3", "8.57e-9"], ["2.69e-3", "5.95e-9"], ["2.24e-3", "4.13e-9"], ["1.87e-3", "2.87e-9"], ["1.56e-3", "1.99e-9"], ["1.30e-3", "1.38e-9"], ["1.08e-3", "9.61e-10"], ["9.03e-4", "6.67e-10"], ["7.53e-4", "4.63e-10"], ["6.27e-4", "3.22e-10"], ["5.23e-4", "2.23e-10"], ["4.36e-4", "1.55e-10"], ["3.63e-4", "1.08e-10"], ["3.03e-4", "7.48e-11"], ["2.52e-4", "5.20e-11"], ["2.10e-4", "3.61e-11"], ["1.75e-4", "2.51e-11"], ["1.46e-4", "1.74e-11"], ["1.22e-4", "1.21e-11"], ["1.01e-4", "8.40e-12"], ["8.45e-5", "5.83e-12"], ["7.04e-5", "4.05e-12"], ["5.87e-5", "2.81e-12"], ["4.89e-5", "1.95e-12"], ["4.07e-5", "1.36e-12"], ["3.39e-5", "9.41e-13"], ["2.83e-5", "6.54e-13"], ["2.36e-5", "4.56e-13"], ["1.96e-5", "3.14e-13"], ["1.64e-5", "2.19e-13"], ["1.36e-5", "1.52e-13"], ["1.14e-5", "1.05e-13"], ["9.47e-6", "7.19e-14"], ["7.90e-6", "rounding"], ["6.58e-6", "rounding"], ["5.48e-6", "rounding"], ["4.57e-6", "rounding"], ["3.81e-6", "rounding"], ["3.17e-6", "rounding"], ["2.64e-6", "rounding"], ["2.20e-6", "rounding"], ["1.84e-6", "rounding"], ["1.53e-6", "rounding"], ["1.28e-6", "rounding"], ["1.06e-6", "rounding"], ["8.86e-7", "rounding"], ["7.38e-7", "rounding"], ["6.15e-7", "rounding"], ["5.12e-7", "rounding"], ["4.27e-7", "rounding"], ["3.56e-7", "rounding"], ["2.97e-7", "rounding"], ["2.47e-7", "rounding"], ["2.06e-7", "rounding"], ["1.72e-7", "rounding"], ["1.43e-7", "rounding"], ["1.19e-7", "rounding"], ["9.93e-8", "rounding"], ["8.28e-8", "rounding"], ["6.90e-8", "rounding"], ["5.75e-8", "rounding"], ["4.79e-8", "rounding"], ["3.99e-8", "rounding"], ["3.33e-8", "rounding"], ["2.77e-8", "rounding"], ["2.31e-8", "rounding"], ["1.92e-8", "rounding"], ["1.60e-8", "rounding"], ["1.34e-8", "rounding"], ["1.11e-8", "rounding"], ["9.28e-9", "rounding"], ["7.74e-9", "rounding"], ["6.45e-9", "rounding"], ["5.37e-9", "rounding"], ["4.48e-9", "rounding"], ["3.73e-9", "rounding"], ["3.11e-9", "rounding"], ["2.59e-9", "rounding"], ["2.16e-9", "rounding"], ["1.80e-9", "rounding"], ["1.50e-9", "rounding"], ["1.25e-9", "rounding"], ["1.04e-9", "rounding"], ["8.68e-10", "rounding"], ["7.23e-10", "rounding"], ["6.02e-10", "rounding"], ["5.02e-10", "rounding"], ["4.18e-10", "rounding"], ["3.49e-10", "rounding"], ["2.91e-10", "rounding"], ["2.42e-10", "rounding"], ["2.02e-10", "rounding"], ["1.68e-10", "rounding"], ["1.40e-10", "rounding"], ["1.17e-10", "rounding"], ["9.73e-11", "rounding"], ["8.11e-11", "rounding"], ["6.76e-11", "rounding"], ["5.63e-11", "rounding"], ["4.69e-11", "rounding"], ["3.91e-11", "rounding"], ["3.26e-11", "rounding"], ["2.72e-11", "rounding"], ["2.26e-11", "rounding"], ["1.89e-11", "rounding"], ["1.57e-11", "rounding"], ["1.31e-11", "rounding"], ["1.09e-11", "rounding"]]; const ms = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120, 121, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159, 160];const width = 680, last = ms.length - 1;const xs = [64.0, 67.1, 70.2, 73.4, 76.5, 79.6, 82.7, 85.8, 89.0, 92.1, 95.2, 98.3, 101.4, 104.6, 107.7, 110.8, 113.9, 117.0, 120.2, 123.3, 126.4, 129.5, 132.6, 135.7, 138.9, 142.0, 145.1, 148.2, 151.3, 154.5, 157.6, 160.7, 163.8, 166.9, 170.1, 173.2, 176.3, 179.4, 182.5, 185.7, 188.8, 191.9, 195.0, 198.1, 201.3, 204.4, 207.5, 210.6, 213.7, 216.9, 220.0, 223.1, 226.2, 229.3, 232.5, 235.6, 238.7, 241.8, 244.9, 248.1, 251.2, 254.3, 257.4, 260.5, 263.6, 266.8, 269.9, 273.0, 276.1, 279.2, 282.4, 285.5, 288.6, 291.7, 294.8, 298.0, 301.1, 304.2, 307.3, 310.4, 313.6, 316.7, 319.8, 322.9, 326.0, 329.2, 332.3, 335.4, 338.5, 341.6, 344.8, 347.9, 351.0, 354.1, 357.2, 360.4, 363.5, 366.6, 369.7, 372.8, 375.9, 379.1, 382.2, 385.3, 388.4, 391.5, 394.7, 397.8, 400.9, 404.0, 407.1, 410.3, 413.4, 416.5, 419.6, 422.7, 425.9, 429.0, 432.1, 435.2, 438.3, 441.5, 444.6, 447.7, 450.8, 453.9, 457.1, 460.2, 463.3, 466.4, 469.5, 472.7, 475.8, 478.9, 482.0, 485.1, 488.3, 491.4, 494.5, 497.6, 500.7, 503.8, 507.0, 510.1, 513.2, 516.3, 519.4, 522.6, 525.7, 528.8, 531.9, 535.0, 538.2, 541.3, 544.4, 547.5, 550.6, 553.8, 556.9, 560.0];let current = -1;const show = (k) => { k = Math.max(0, Math.min(last, k)); current = k; const x = xs[k]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = 'm = ' + ms[k]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[k][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

The fixed-$\mathbf{u}$ curve goes up and down in the first ten steps. It depends on how $\mathbf{u}$ happens to sit against the other eigenvectors. The Rayleigh curve falls smoothly, and its slope on the log scale is twice as steep. That is the $2m$ in the exponent.

### B. Householder reflections

**The small example.** For $\mathbf{d} = (2, -1, 2)$ the code gave $\alpha = -3$, $\mathbf{v} = (0.91287, -0.18257, 0.36515) = (5, -1, 2)/\sqrt{30}$, and $U\mathbf{d} = (-3, 0, 0)$. The checks: $\max|U - U^T| = 0$ and $\max|U^2 - I| = 2.2 \times 10^{-16}$.

**The sign of $\alpha$.** I took $\mathbf{d} = (1, \varepsilon, \varepsilon)$, a vector that is almost along $\mathbf{e}_1$. With the right sign, $1 - d_1/\alpha \approx 2$. With the wrong sign, $1 - d_1/\alpha \approx 0$, and we subtract two nearly equal numbers.

| $\varepsilon$ | Right sign: $\big\lvert\lVert\mathbf{v}\rVert_2 - 1\big\rvert$ | Wrong sign: $\big\lvert\lVert\mathbf{v}\rVert_2 - 1\big\rvert$ | Wrong sign: largest entry left below $\alpha$ |
|---|---|---|---|
| $10^{-2}$ | $0$ | $7.4 \times 10^{-13}$ | $3.0 \times 10^{-14}$ |
| $10^{-4}$ | $0$ | $1.1 \times 10^{-9}$ | $4.4 \times 10^{-13}$ |
| $10^{-6}$ | $0$ | $4.4 \times 10^{-5}$ | $1.8 \times 10^{-10}$ |
| $10^{-8}$ | $0$ | breaks down | breaks down |

With the wrong sign, $\mathbf{v}$ loses its unit length, so $U$ is no longer orthogonal. At $\varepsilon = 10^{-8}$, $\|\mathbf{d}\|_2$ rounds to exactly $1$, so $1 - d_1/\alpha = 0$, then $p = 0$, and $v_j = d_j/(2p)$ divides by zero. With the right sign, all entries below $\alpha$ were zero or at the $10^{-18}$ level in every case.

**A full QR factorization.** For a random $6 \times 6$ matrix, my Householder QR gave $\max|Q^TQ - I| = 3.3 \times 10^{-16}$, $\max|QR - A| = 6.7 \times 10^{-16}$, and entries below the diagonal of $R$ at most $3.3 \times 10^{-16}$. numpy's own QR gave the same $Q$ and $R$ to within $9 \times 10^{-16}$ after matching the signs of the diagonal of $R$. (In this case the signs already agreed, so $D = I$.) This is the uniqueness result in action.

### C. The QR method

I made a $4 \times 4$ symmetric matrix with eigenvalues $8, 4, 3, 1$ and ran the QR method. Below are the diagonal of $A_{m+1}$ and the sizes of the three entries just below the diagonal.

| $m$ | Diagonal of $A_{m+1}$ | $\lvert a_{21}\rvert $ | $\lvert a_{32}\rvert $ | $\lvert a_{43}\rvert $ |
|---|---|---|---|---|
| 1 | $7.8316,\ 3.1889,\ 3.9201,\ 1.0593$ | $4.8 \times 10^{-1}$ | $2.9 \times 10^{-1}$ | $2.4 \times 10^{-1}$ |
| 5 | $7.9998,\ 3.6765,\ 3.3238,\ 1.0000$ | $1.4 \times 10^{-2}$ | $4.7 \times 10^{-1}$ | $7.4 \times 10^{-4}$ |
| 10 | $8.0000,\ 3.9738,\ 3.0262,\ 1.0000$ | $8.5 \times 10^{-4}$ | $1.6 \times 10^{-1}$ | $7.5 \times 10^{-6}$ |
| 20 | $8.0000,\ 3.9999,\ 3.0001,\ 1.0000$ | $8.6 \times 10^{-7}$ | $9.2 \times 10^{-3}$ | $1.3 \times 10^{-10}$ |
| 40 | $8.0000,\ 4.0000,\ 3.0000,\ 1.0000$ | $8.2 \times 10^{-13}$ | $2.9 \times 10^{-5}$ | $3.8 \times 10^{-20}$ |

The diagonal goes to the eigenvalues, in order of size. Between steps 10 and 20 the three entries shrank by $0.502$, $0.752$ and $0.335$ per step. These match the eigenvalue ratios $4/8 = 0.5$, $3/4 = 0.75$ and $1/3 = 0.333$. So each entry behaves like a small power method between two neighboring eigenvalues, and the slowest one is where two eigenvalues are close ($4$ and $3$). After 40 steps the largest eigenvalue error was $8.6 \times 10^{-10}$.

The method needs eigenvalues of different sizes. For the rotation matrix $\begin{bmatrix} 0 & 1 \\ -1 & 0 \end{bmatrix}$ (eigenvalues $\pm i$, same size) the iterates were $\begin{bmatrix} 0 & -1 \\ 1 & 0 \end{bmatrix}$, $\begin{bmatrix} 0 & 1 \\ -1 & 0 \end{bmatrix}$, $\begin{bmatrix} 0 & -1 \\ 1 & 0 \end{bmatrix}, \dots$ They switch back and forth forever and never become triangular. (A real matrix cannot show complex eigenvalues on a real diagonal; this is the case of the $2 \times 2$ blocks above.)

### D. Least squares: QR against the normal equation

I fit a polynomial of degree $k$, $c_0 + c_1x + \cdots + c_kx^k$, to $40$ equally spaced points on $[0, 1]$. $A$ is the $40 \times (k+1)$ matrix with columns $1, x, x^2, \dots$. Its columns become nearly dependent as $k$ grows, so its condition number grows fast. I chose $\mathbf{b} = A\mathbf{c}$ with $\mathbf{c} = (1, \dots, 1)$, so the exact answer is known. The table shows the relative error in $\mathbf{c}$.

| Degree $k$ | $\mathrm{cond}_2(A)$ | $\mathrm{cond}_2(A^TA)$ | Householder QR | Generalized inverse $A^+\mathbf{b}$ | Normal equation |
|---|---|---|---|---|---|
| 3 | $1.2 \times 10^{2}$ | $1.4 \times 10^{4}$ | $1.1 \times 10^{-14}$ | $6.2 \times 10^{-15}$ | $2.4 \times 10^{-13}$ |
| 6 | $1.9 \times 10^{4}$ | $3.8 \times 10^{8}$ | $1.1 \times 10^{-12}$ | $1.6 \times 10^{-12}$ | $2.3 \times 10^{-9}$ |
| 9 | $3.5 \times 10^{6}$ | $1.2 \times 10^{13}$ | $2.6 \times 10^{-11}$ | $4.6 \times 10^{-11}$ | $9.4 \times 10^{-5}$ |
| 12 | $6.9 \times 10^{8}$ | $3.3 \times 10^{17}$ | $1.1 \times 10^{-8}$ | $9.7 \times 10^{-9}$ | $17$ |
| 15 | $1.5 \times 10^{11}$ | $1.1 \times 10^{18}$ (see below) | $4.3 \times 10^{-6}$ | $4.2 \times 10^{-6}$ | $20$ |

The QR and SVD errors grow roughly like $\mathrm{cond}_2(A) \times 10^{-16}$. The normal equation error grows like $\mathrm{cond}_2(A)^2 \times 10^{-16}$, as predicted. At degree 12 the normal equation gives an answer with error $17$, so not one digit is right, while QR still has 8 correct digits. At degree 15 the true $\mathrm{cond}_2(A^TA)$ is about $(1.5 \times 10^{11})^2 \approx 2 \times 10^{22}$. The computed value stops near $10^{18}$ because $A^TA$ itself already has rounding errors of relative size $10^{-16}$.

## Summary

| Topic | Main point |
|---|---|
| Rayleigh quotient | Use $\mathbf{u} = \mathbf{z}^{(m)}$. For symmetric $A$ the rate goes from $\lvert \lambda_2/\lambda_1\rvert $ to $(\lambda_2/\lambda_1)^2$. Still linear. It never passes $\lambda_1$ (for $\lambda_1 > 0$). |
| CG vs GMRES | CG: SPD, no stored directions. GMRES: nonsymmetric, stores all directions, more expensive. |
| Householder | $U = I - 2\mathbf{w}\mathbf{w}^*$, $\Vert\mathbf{w}\Vert_2 = 1$. Hermitian and unitary, a mirror. With leading zeros in $\mathbf{w}$, it keeps the first rows. |
| Clearing a column | $\lvert \alpha\rvert  = \Vert\mathbf{d}\Vert_2$, $\mathrm{sign}(\alpha) = -\mathrm{sign}(d_1)$, $v_1^2 = \frac12(1 - d_1/\alpha)$, $v_j = d_j/(2p)$ with $p = -\alpha v_1$. |
| QR factorization | $R = P_{n-1}\cdots P_1A$, $Q = P_1\cdots P_{n-1}$. Unique up to a sign diagonal matrix (for nonsingular $A$). |
| QR method | $A_m = Q_mR_m$, $A_{m+1} = R_mQ_m = Q_m^TA_mQ_m$. Goes to triangular (diagonal if symmetric) with the eigenvalues on the diagonal. Expensive, but gives all of them. |
| Least squares | $\mathbf{x}^* = A^+\mathbf{b}$ with the generalized inverse $A^+ = UF^+V^T$. |
| Normal equation | $A^TA\mathbf{x} = A^T\mathbf{b}$ squares the condition number. Prefer QR or the SVD. |

This was the last week of the course. Looking back, the second half kept coming back to two ideas: orthogonal matrices (they keep lengths, so they do not amplify errors) and the condition number (it tells us how many digits we can lose). Householder QR and the generalized inverse are good examples of both. Thank you for reading the series.

The full script, with all the numbers and the chart, is in [this site's repository](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/numerical-analysis/week-11).
