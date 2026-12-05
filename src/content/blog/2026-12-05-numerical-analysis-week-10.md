---
title: "Numerical Analysis, Week 10: Finishing CG, Gerschgorin Discs, and the Power Method"
description: "The end of the CG orthogonality proof, why CG is fast, its convergence bound and preconditioning, then the start of eigenvalue problems: Gerschgorin discs, how eigenvalues move under perturbation, a residual bound, and the power method with translation and Aitken extrapolation. Checked with four small experiments."
pubDate: 2026-12-05
project: numerical-analysis
tags: [numerical analysis, linear algebra, conjugate gradient, eigenvalues, power method, notes]
---

This is my summary of the tenth week of a numerical analysis course. As before, I write the ideas in my own words and check some of them with a small experiment. The course follows K. E. Atkinson, *An Introduction to Numerical Analysis*.

This week has two halves.

1. **The end of CG.** We finish the orthogonality proof from [Week 9](/blog/2026-11-28-numerical-analysis-week-9/), see why it makes CG fast, and look at its convergence bound and at preconditioning.
2. **The start of eigenvalue problems.** Where are the eigenvalues (Gerschgorin)? How much do they move when the matrix moves a little? And how do we compute the largest one (the power method)?

## 1. Finishing the orthogonality lemma

We use the notation of Week 9. $A$ is symmetric positive definite (SPD), $\mathbf{r}^k = A\boldsymbol\xi^k - \mathbf{b}$ is the residual (it is also the gradient of the energy function), and $\langle \mathbf{u}, \mathbf{v} \rangle = \mathbf{u} \cdot A\mathbf{v}$ is the $A$-inner product. CG uses

$$
\mathbf{d}^0 = -\mathbf{r}^0, \qquad \mathbf{d}^{k+1} = -\mathbf{r}^{k+1} + \beta_k\mathbf{d}^k, \qquad \mathbf{r}^{k+1} = \mathbf{r}^k + \alpha_k A\mathbf{d}^k,
$$

with $\alpha_k$ from the line search and $\beta_k$ chosen so that $\langle \mathbf{d}^{k+1}, \mathbf{d}^k \rangle = 0$.

**A note on signs.** With $\mathbf{r} = A\boldsymbol\xi - \mathbf{b}$ we must start with $\mathbf{d}^0 = -\mathbf{r}^0$. With the other convention $\mathbf{r} = \mathbf{b} - A\mathbf{x}$ (Week 8) we start with $\mathbf{d}^0 = \mathbf{r}^0$. The final results do not depend on the convention. But if we mix the two inside one proof, terms that should cancel do not cancel. So pick one convention and keep it.

The lemma says: $\langle \mathbf{d}^i, \mathbf{d}^j \rangle = 0$ and $\mathbf{r}^i \cdot \mathbf{r}^j = 0$ for all $i \ne j$. Week 9 did the first case ($k = 1$) and explained why the case $k = 2$ needs its own check.

### The case $k = 2$

- $\langle \mathbf{d}^2, \mathbf{d}^1 \rangle = 0$: this is how $\beta_1$ is chosen.
- $\mathbf{r}^2 \cdot \mathbf{r}^1 = 0$. Write $\mathbf{r}^2 = \mathbf{r}^1 + \alpha_1 A\mathbf{d}^1$. From $\mathbf{d}^1 = -\mathbf{r}^1 + \beta_0\mathbf{d}^0$ we get $\mathbf{r}^1 = -\mathbf{d}^1 + \beta_0\mathbf{d}^0$, so $\langle \mathbf{d}^1, \mathbf{r}^1 \rangle = -\langle \mathbf{d}^1, \mathbf{d}^1 \rangle$ (the other term is zero by $\beta_0$). With $\alpha_1 = -\mathbf{r}^1 \cdot \mathbf{d}^1 / \langle \mathbf{d}^1, \mathbf{d}^1 \rangle$,
  $$
  \mathbf{r}^2 \cdot \mathbf{r}^1 = \mathbf{r}^1 \cdot \mathbf{r}^1 + \alpha_1\langle \mathbf{d}^1, \mathbf{r}^1 \rangle = \mathbf{r}^1 \cdot (\mathbf{r}^1 + \mathbf{d}^1) = \beta_0\,\mathbf{r}^1 \cdot \mathbf{d}^0 = -\beta_0\,\mathbf{r}^1 \cdot \mathbf{r}^0 = 0 .
  $$
- $\mathbf{r}^2 \cdot \mathbf{r}^0 = \mathbf{r}^1 \cdot \mathbf{r}^0 + \alpha_1\langle \mathbf{d}^1, \mathbf{r}^0 \rangle = 0 - \alpha_1\langle \mathbf{d}^1, \mathbf{d}^0 \rangle = 0$.
- $\langle \mathbf{d}^2, \mathbf{d}^0 \rangle = -\langle \mathbf{r}^2, \mathbf{d}^0 \rangle + \beta_1\langle \mathbf{d}^1, \mathbf{d}^0 \rangle = -\mathbf{r}^2 \cdot A\mathbf{d}^0$. Read the residual update backward: $A\mathbf{d}^0 = \frac{1}{\alpha_0}(\mathbf{r}^1 - \mathbf{r}^0)$. So $\mathbf{r}^2 \cdot A\mathbf{d}^0$ is a combination of $\mathbf{r}^2 \cdot \mathbf{r}^1$ and $\mathbf{r}^2 \cdot \mathbf{r}^0$, and both are zero.

### The induction step

Assume that $\mathbf{d}^0, \dots, \mathbf{d}^k$ are pairwise $A$-orthogonal and $\mathbf{r}^0, \dots, \mathbf{r}^k$ are pairwise orthogonal. We show the same for $k + 1$. The pair $\langle \mathbf{d}^{k+1}, \mathbf{d}^k \rangle$ is zero by the choice of $\beta_k$. For the rest we go in three steps.

1. **$\mathbf{r}^{k+1} \cdot \mathbf{r}^j = 0$ for $j \le k - 1$.** We have $\mathbf{r}^{k+1} \cdot \mathbf{r}^j = \mathbf{r}^k \cdot \mathbf{r}^j + \alpha_k\langle \mathbf{d}^k, \mathbf{r}^j \rangle$. The first term is zero by assumption. By the span lemma of Week 9, $\mathbf{r}^j$ is a combination of $\mathbf{d}^0, \dots, \mathbf{d}^{k-1}$, and $\mathbf{d}^k$ is $A$-orthogonal to all of them. So the second term is zero too.
2. **$\mathbf{r}^{k+1} \cdot \mathbf{r}^k = 0$.** Put $\mathbf{r}^k = -\mathbf{d}^k + \beta_{k-1}\mathbf{d}^{k-1}$. Then we need $\mathbf{r}^{k+1} \cdot \mathbf{d}^k = 0$ and $\mathbf{r}^{k+1} \cdot \mathbf{d}^{k-1} = 0$. The first one is the line search condition: $\mathbf{r}^{k+1} \cdot \mathbf{d}^k$ is the derivative of $f(\boldsymbol\xi^k + \alpha\mathbf{d}^k)$ at $\alpha = \alpha_k$, and $\alpha_k$ was chosen to make it zero. The second one holds because $\mathbf{d}^{k-1}$ is a combination of $\mathbf{r}^0, \dots, \mathbf{r}^{k-1}$, and step 1 says $\mathbf{r}^{k+1}$ is orthogonal to those.
3. **$\langle \mathbf{d}^{k+1}, \mathbf{d}^j \rangle = 0$ for $j \le k - 1$.** As in the case $k = 2$, this equals $-\mathbf{r}^{k+1} \cdot A\mathbf{d}^j$. Since $\mathbf{d}^j$ lies in the Krylov space $\mathrm{span}\{\mathbf{r}^0, A\mathbf{r}^0, \dots, A^j\mathbf{r}^0\}$, the vector $A\mathbf{d}^j$ lies in $\mathrm{span}\{\mathbf{r}^0, \dots, A^{j+1}\mathbf{r}^0\} = \mathrm{span}\{\mathbf{r}^0, \dots, \mathbf{r}^{j+1}\}$. Here $j + 1 \le k$, so steps 1 and 2 make the dot product zero.

The proof is only careful bookkeeping. Each step uses one of four facts: the span lemma, the update $\mathbf{r}^{k+1} = \mathbf{r}^k + \alpha_k A\mathbf{d}^k$, the line search condition $\mathbf{r}^{k+1} \cdot \mathbf{d}^k = 0$, and $A\mathbf{d}^j \in \mathrm{span}\{\mathbf{r}^0, \dots, \mathbf{r}^{j+1}\}$.

### Why this matters

The way of proving it is not the important part. The result is. **CG makes every search direction $A$-orthogonal to all earlier ones, and every residual orthogonal to all earlier ones.** So it never searches in a direction it has already used. Steepest descent does not have this property: with its zigzag, the direction of step $j + 2$ is often almost the same as the direction of step $j$, so it walks the same way again and again. That is the short answer to "why is CG faster than steepest descent?" GMRES and MINRES are built on the same idea.

## 2. Three remarks on CG

**At most $N$ steps.** For an $N \times N$ system, the directions $\mathbf{d}^0, \dots, \mathbf{d}^{N-1}$ are $A$-orthogonal, so they are linearly independent (Week 9) and form a basis. The solution is a combination of them, and CG finds the coefficients one by one. So without rounding errors, CG gives the exact solution after at most $N$ steps. With rounding, the orthogonality slowly decays, and it can take more.

**Only for SPD matrices.** $\langle \mathbf{u}, \mathbf{v} \rangle_A$ is an inner product only when $A$ is positive definite, and it is symmetric in $\mathbf{u}, \mathbf{v}$ only when $A$ is symmetric. The theory proves "SPD ⇒ CG converges", which is a sufficient condition. Nobody has proved that it is necessary. But in practice CG on a nonsymmetric or indefinite matrix is not reliable. So it is safest to treat SPD as a requirement: check it before using CG.

**Krylov subspace.** The space

$$
W_k = \mathrm{span}\{\mathbf{d}^0, \dots, \mathbf{d}^{k-1}\} = \mathrm{span}\{\mathbf{r}^0, A\mathbf{r}^0, \dots, A^{k-1}\mathbf{r}^0\}
$$

is the Krylov subspace of CG. GMRES and MINRES have their own Krylov subspaces.

## 3. How fast is CG?

**Theorem.** Let $0 < \lambda_1 \le \dots \le \lambda_n$ be the eigenvalues of the SPD matrix $A$, let $c = \lambda_1 / \lambda_n = 1/\mathrm{cond}_2(A)$, and start CG from $\mathbf{x}_0 = \mathbf{0}$. Then the iterates satisfy

$$
\|\mathbf{x}^* - \mathbf{x}_k\|_A \le 2\left(\frac{1 - \sqrt{c}}{1 + \sqrt{c}}\right)^k \|\mathbf{x}^*\|_A ,
$$

where $\mathbf{x}^*$ is the exact solution and $\|\mathbf{v}\|_A = \sqrt{\mathbf{v} \cdot A\mathbf{v}}$ is the energy norm. The proof is long, so the course only states it.

The rate can also be written as $\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \approx 1 - \frac{2}{\sqrt{\kappa}}$ with $\kappa = \mathrm{cond}_2(A)$. Compare it with the gradient method of Week 9, whose rate is about $1 - 1/\kappa$. CG has $\sqrt{\kappa}$ where the gradient method has $\kappa$.

| $\kappa$ | CG rate | gradient rate $1 - 1/\kappa$ |
|---|---|---|
| $1.5$ | $0.101$ | $0.333$ |
| $400$ | $0.905$ | $0.9975$ |
| $10^6$ | $0.998$ | $0.999999$ |

Still, if $\kappa$ is large, the CG rate is close to $1$, and the bound promises little. A condition number of $10^6$ is not unusual for a discretized PDE. This links the condition number directly to the speed of an iterative method. The cure is to make the condition number small first.

### Preconditioned CG

Pick a nonsingular matrix $Q$ and rewrite $A\mathbf{x} = \mathbf{b}$ as

$$
\underbrace{(Q^{-1} A Q^{-T})}_{\tilde A}\;\underbrace{(Q^T\mathbf{x})}_{\tilde{\mathbf{x}}} = \underbrace{Q^{-1}\mathbf{b}}_{\tilde{\mathbf{b}}} .
$$

We want $\mathrm{cond}_2(\tilde A)$ close to $1$. Then we run CG on $\tilde A\tilde{\mathbf{x}} = \tilde{\mathbf{b}}$ and get back $\mathbf{x} = Q^{-T}\tilde{\mathbf{x}}$.

Why this particular form? Because $\tilde A$ stays SPD, so CG can still be used: $\tilde A^T = Q^{-1}A^TQ^{-T} = \tilde A$, and $\mathbf{y} \cdot \tilde A\mathbf{y} = (Q^{-T}\mathbf{y}) \cdot A(Q^{-T}\mathbf{y}) > 0$ for $\mathbf{y} \ne \mathbf{0}$. If we only multiplied by $Q^{-1}$ on the left, symmetry would be lost.

The general form is $P^{-1}AQ^{-1}(Q\mathbf{x}) = P^{-1}\mathbf{b}$.

- $P$ is a **left** preconditioner. It changes the equations.
- $Q$ is a **right** preconditioner. It keeps the equations but changes the variable: we look for $Q\mathbf{x}$ instead of $\mathbf{x}$.

Applying $Q^{-1}$ must be cheap. In practice a preconditioner is often not a stored matrix but a procedure that turns the problem into an equivalent one that converges faster ([Week 8](/blog/2026-11-21-numerical-analysis-week-8/), Section 4). The simplest choice is the diagonal (Jacobi) one: $Q = \mathrm{diag}(\sqrt{a_{ii}})$. Experiment A shows what it can do for a badly scaled matrix.

## 4. Eigenvalues: why and where

The second half of the week starts the matrix eigenvalue problem. Why do we care? To solve $A\mathbf{x} = \mathbf{b}$ well, we need to know the matrix. Symmetry and definiteness matter, and the eigenvalues matter most: they decide the condition number, the speed of iterative methods, and the choice of preconditioner.

Computing eigenvalues exactly is harder than solving $A\mathbf{x} = \mathbf{b}$. The eigenvalues are the roots of $\det(A - \lambda I)$, a polynomial of degree $n$. For $n \ge 5$ there is no general formula for the roots with radicals (Abel–Ruffini). So eigenvalues are always approximated by iterative algorithms. This chapter has two: the power method (this week), which finds the eigenvalue of largest size, and the QR method (next week), which drives a matrix toward a form with the eigenvalues on the diagonal.

Eigenvalues exist only for square matrices. For an $m \times n$ matrix we use singular values instead (the SVD, [Week 7](/blog/2026-11-14-numerical-analysis-week-7/)).

### A first bound

For any operator norm, $|\lambda| \le \|A\|$ for every eigenvalue $\lambda$. Take an eigenvector $\mathbf{x}$ of $\lambda$. Then $\|A\mathbf{x}\| / \|\mathbf{x}\| = |\lambda|$, and $\|A\|$ is the supremum of this ratio over all $\mathbf{x}$, so it is at least $|\lambda|$. (Week 7 wrote this as $\rho(A) \le \|A\|$.)

### Gerschgorin discs

This bound gives one big disc around $0$. We can do much better with small discs. For row $i$, let

$$
r_i = \sum_{j \ne i} |a_{ij}|, \qquad Z_i = \{ z \in \mathbb{C} : |z - a_{ii}| \le r_i \} .
$$

So $Z_i$ is a disc in the complex plane. Its center is the diagonal entry $a_{ii}$, and its radius is the sum of the sizes of the other entries in the row.

**Gerschgorin's theorem.** Every eigenvalue of $A$ lies in at least one disc $Z_i$. Moreover, if $m$ of the discs form a connected set $S$ that does not touch the other $n - m$ discs, then $S$ contains exactly $m$ eigenvalues (counted with multiplicity).

**Why the first part is true.** Let $A\mathbf{x} = \lambda\mathbf{x}$ and choose $i$ with $|x_i| = \max_j |x_j|$. Row $i$ of the equation says $(\lambda - a_{ii})x_i = \sum_{j \ne i} a_{ij}x_j$. Divide by $x_i$ and take sizes: $|\lambda - a_{ii}| \le \sum_{j \ne i} |a_{ij}|\,|x_j|/|x_i| \le r_i$. (The counting part uses a continuity argument: shrink the off-diagonal entries from zero to full size and follow the eigenvalues.)

The theorem is very simple, but it tells us a lot. Without any algorithm, we know roughly where the eigenvalues are.

Two remarks.

- $A$ and $A^T$ have the same eigenvalues, because $\det(A - \lambda I) = \det\big((A - \lambda I)^T\big) = \det(A^T - \lambda I)$. So the same theorem holds with **column** sums. Using both row and column discs often gives a sharper picture.
- If two discs overlap (or only touch), we can no longer say "one eigenvalue in each". We can only say "two eigenvalues in their union". Experiment B shows such a case.
- For a real matrix, nonreal eigenvalues come in conjugate pairs. So if a disc centered on the real axis is alone and contains exactly one eigenvalue, that eigenvalue must be real.

Gerschgorin also shows that a strictly diagonally dominant matrix is nonsingular. Each disc has $r_i < |a_{ii}|$, so no disc contains $0$, and $0$ is not an eigenvalue.

## 5. How much do eigenvalues move?

Any algorithm works with a slightly wrong matrix $A + E$, because of rounding. A good eigenvalue problem should react to a small $E$ with a small change in the eigenvalues. Otherwise we can not trust the computed values. The short story: **for symmetric matrices this is true, for nonsymmetric matrices it can fail.**

### Symmetric matrices

Assume that $A$ is diagonalizable: $P^{-1}AP = D = \mathrm{diag}(\lambda_1, \dots, \lambda_n)$. Then $AP = PD$. Multiplying by a diagonal matrix on the right scales the columns, so column $j$ of this equation says $A\mathbf{p}_j = \lambda_j\mathbf{p}_j$: the columns of $P$ are eigenvectors. (On the left, a diagonal matrix would scale the rows instead.)

**Bauer–Fike theorem.** If $\lambda$ is an eigenvalue of $A + E$, then

$$
\min_{1 \le i \le n} |\lambda - \lambda_i| \le \|P\|\,\|P^{-1}\|\,\|E\| .
$$

If $A$ is symmetric (or Hermitian), we can take $P$ unitary (the principal axes theorem, Week 7). A unitary matrix has $\|P\|_2 = \|P^{-1}\|_2 = 1$, so

$$
\min_{i} |\lambda - \lambda_i| \le \|E\|_2 .
$$

A perturbation of size $10^{-6}$ moves each eigenvalue by at most $10^{-6}$. For a nonsymmetric matrix the factor $\|P\|\,\|P^{-1}\|$ (the condition number of the eigenvector matrix) can be large, and then a small $E$ can move an eigenvalue a lot. This does not mean that every nonsymmetric matrix is badly behaved. It means we have no general guarantee.

**Wielandt–Hoffman theorem.** If $A$ and $E$ are real symmetric, and the eigenvalues $\lambda_j$ of $A$ and $\tilde\lambda_j$ of $A + E$ are both sorted in increasing order, then

$$
\Big(\sum_{j=1}^n (\lambda_j - \tilde\lambda_j)^2\Big)^{1/2} \le \|E\|_F = \Big(\sum_{i,j} |e_{ij}|^2\Big)^{1/2} .
$$

$\|E\|_F$ is the Frobenius norm: square every entry, add, and take the square root. Again only the size of $E$ appears.

### Nonsymmetric matrices: the idea

For a diagonalizable nonsymmetric matrix, each eigenvalue $\lambda_k$ has a right eigenvector $\mathbf{u}_k$ ($A\mathbf{u}_k = \lambda_k\mathbf{u}_k$) and a left eigenvector $\mathbf{v}_k$ ($A^*\mathbf{v}_k = \bar\lambda_k\mathbf{v}_k$), both of length $1$. Let $s_k = |\mathbf{v}_k^*\mathbf{u}_k|$, the cosine of the angle between them. To first order, a perturbation $\varepsilon B$ moves $\lambda_k$ by about $\varepsilon\,|\mathbf{v}_k^* B\mathbf{u}_k| / s_k$. The vectors have length $1$, so the numerator stays moderate. The danger is a small $s_k$: when the two eigenvectors are nearly perpendicular, $\lambda_k$ is **ill-conditioned**. For a symmetric matrix the left and right eigenvectors are the same, so $s_k = 1$, the best possible value.

### A computable error bound

Suppose we have an approximate eigenvalue $\lambda$ and an approximate eigenvector $\mathbf{x}$ for a symmetric $A$. Look at the residual $\boldsymbol\eta = A\mathbf{x} - \lambda\mathbf{x}$. Then

$$
\min_{1 \le j \le n} |\lambda - \lambda_j| \le \frac{\|\boldsymbol\eta\|_2}{\|\mathbf{x}\|_2} .
$$

We use a minimum because we do not know which of the $n$ eigenvalues $\lambda$ is trying to approximate. The nearest one is the natural answer. Everything on the right side can be computed, so this is a practical error bound.

**Proof.** By the principal axes theorem, $A = UDU^*$ with $U$ unitary. Then $U^*\boldsymbol\eta = DU^*\mathbf{x} - \lambda U^*\mathbf{x} = (D - \lambda I)U^*\mathbf{x}$. If $\lambda$ is an exact eigenvalue, there is nothing to prove. Otherwise $D - \lambda I$ is diagonal with no zero entry, so

$$
U^*\mathbf{x} = (D - \lambda I)^{-1}U^*\boldsymbol\eta, \qquad \|U^*\mathbf{x}\|_2 \le \max_j \frac{1}{|\lambda - \lambda_j|}\,\|U^*\boldsymbol\eta\|_2 .
$$

A unitary matrix does not change lengths, so $\|U^*\mathbf{x}\|_2 = \|\mathbf{x}\|_2$ and $\|U^*\boldsymbol\eta\|_2 = \|\boldsymbol\eta\|_2$. Rearranging gives the bound.

**Unitary matrices keep lengths.** The last step used a fact worth remembering:

$$
\|U\mathbf{x}\|_2^2 = (U\mathbf{x}) \cdot (U\mathbf{x}) = (U^*U\mathbf{x}) \cdot \mathbf{x} = \mathbf{x} \cdot \mathbf{x} = \|\mathbf{x}\|_2^2 .
$$

A unitary matrix only turns vectors on the unit sphere. It never stretches them. Whenever sizes matter, unitary transformations are safe.

For a nonsymmetric matrix the bound can fail badly (Experiment C).

### Similarity transforms should be unitary

Similar matrices $B = P^{-1}AP$ have the same eigenvalues (the eigenvectors can differ). So if the eigenvalues of $A$ are hard to find, we can change $A$ into a simpler similar matrix. The best target is a diagonal matrix, whose eigenvalues we can just read off. QR and Householder methods next week follow this plan.

But the change should not make the problem worse. Unitary (orthogonal) similarity is the best choice. If $\hat A = U^*AU$, then $U^*\mathbf{u}_j$ and $U^*\mathbf{v}_j$ are the right and left eigenvectors of $\hat A$. Since $U^*$ keeps lengths and angles, every $s_k$ stays the same, and so does the sensitivity of every eigenvalue. A unitary similarity also keeps the singular values, so it keeps $\mathrm{cond}_2$. A general similarity keeps the eigenvalues but not the condition number: $\mathrm{diag}(1, 2)$ and $\begin{bmatrix} 1 & 50 \\ 0 & 2 \end{bmatrix}$ are similar, but their $\mathrm{cond}_2$ are $2$ and about $1250$.

## 6. The power method

**Goal.** Find the eigenvalue of largest size (the *dominant* eigenvalue) and its eigenvector.

**Assumptions.** $A$ is a real $n \times n$ matrix with a diagonal Jordan form, eigenvalues $\lambda_1, \dots, \lambda_n$ and eigenvectors $\mathbf{x}_1, \dots, \mathbf{x}_n$, and

$$
|\lambda_1| > |\lambda_2| \ge |\lambda_3| \ge \dots \ge |\lambda_n| \ge 0 .
$$

So one eigenvalue must be strictly larger in size than all the others. The others may tie. The diagonal Jordan form is needed for the analysis below (it holds for every symmetric matrix). In practice the method often works without it.

**Algorithm.** Choose a real starting vector $\mathbf{z}^{(0)} \ne \mathbf{0}$; $(1, 1, \dots, 1)$ is fine. For $m = 1, 2, \dots$:

$$
\mathbf{w}^{(m)} = A\mathbf{z}^{(m-1)}, \qquad \beta_m = w^{(m)}_j \ \text{ where } |w^{(m)}_j| = \|\mathbf{w}^{(m)}\|_\infty, \qquad \mathbf{z}^{(m)} = \mathbf{w}^{(m)} / \beta_m .
$$

Then $\mathbf{z}^{(m)} \to \pm\,\mathbf{x}_1 / \|\mathbf{x}_1\|_\infty$.

One detail matters: we pick the entry of $\mathbf{w}^{(m)}$ with the largest **size**, but we divide by that entry **with its sign**. For example, if $\mathbf{w} = (2, -4, 1)$, then $\beta = -4$ and $\mathbf{z} = (-0.5, 1, -0.25)$. With the sign, the largest entry of $\mathbf{z}$ is always $+1$, and the iterates settle down even when $\lambda_1 < 0$. Without the sign they would flip back and forth (Experiment D).

The name comes from what the method does: $\mathbf{z}^{(m)}$ is a multiple of $A^m\mathbf{z}^{(0)}$. We just keep multiplying by $A$ and rescale so the numbers stay of size $1$. An eigenvector has no fixed sign or length, so finding $\pm\mathbf{x}_1/\|\mathbf{x}_1\|_\infty$ means we have found the eigenvector.

### Why it works

First, $\beta_1 = \sigma_1\|\mathbf{w}^{(1)}\|_\infty$ with a sign $\sigma_1 = \pm 1$, so $\mathbf{z}^{(1)} = \sigma_1 A\mathbf{z}^{(0)} / \|A\mathbf{z}^{(0)}\|_\infty$. In the next step, the sign and the scalar $1/\|A\mathbf{z}^{(0)}\|_\infty$ come out of $A$ and cancel between the top and bottom of the fraction. By induction,

$$
\mathbf{z}^{(m)} = \sigma_m \frac{A^m\mathbf{z}^{(0)}}{\|A^m\mathbf{z}^{(0)}\|_\infty}, \qquad \sigma_m = \pm 1 .
$$

The eigenvectors form a basis, so $\mathbf{z}^{(0)} = \alpha_1\mathbf{x}_1 + \dots + \alpha_n\mathbf{x}_n$. We assume $\alpha_1 \ne 0$ (a random start almost always has this). Since $A^m\mathbf{x}_j = \lambda_j^m\mathbf{x}_j$,

$$
A^m\mathbf{z}^{(0)} = \lambda_1^m\Big(\alpha_1\mathbf{x}_1 + \sum_{j=2}^n \alpha_j\Big(\frac{\lambda_j}{\lambda_1}\Big)^m\mathbf{x}_j\Big) .
$$

Every ratio $|\lambda_j / \lambda_1|$ with $j \ge 2$ is less than $1$, so these terms die out and the $\mathbf{x}_1$ part takes over. After normalizing,

$$
\Big\| \mathbf{z}^{(m)} - \hat\sigma_m \frac{\mathbf{x}_1}{\|\mathbf{x}_1\|_\infty} \Big\|_\infty \le c\,\Big|\frac{\lambda_2}{\lambda_1}\Big|^m, \qquad \hat\sigma_m = \pm 1 .
$$

The slowest dying term is the one with $\lambda_2$, so $|\lambda_2 / \lambda_1|$ decides the speed.

### The eigenvalue

Take any fixed vector $\mathbf{u}$ with $\mathbf{u}^T\mathbf{z}^{(m-1)} \ne 0$ and set

$$
\lambda_1^{(m)} = \frac{\mathbf{u}^T\mathbf{w}^{(m)}}{\mathbf{u}^T\mathbf{z}^{(m-1)}} = \frac{\mathbf{u}^T A\mathbf{z}^{(m-1)}}{\mathbf{u}^T\mathbf{z}^{(m-1)}} .
$$

As $\mathbf{z}^{(m-1)}$ approaches a multiple of $\mathbf{x}_1$, this approaches $\mathbf{u}^T(\lambda_1\mathbf{x}_1) / \mathbf{u}^T\mathbf{x}_1 = \lambda_1$ (the sign and length cancel). More precisely,

$$
\lambda_1^{(m)} = \lambda_1\Big(1 + O\Big(\Big|\frac{\lambda_2}{\lambda_1}\Big|^m\Big)\Big) .
$$

This is **linear convergence** with rate $|\lambda_2 / \lambda_1|$. If $\lambda_2$ is close to $\lambda_1$ in size, it is slow. The method is very simple, but it is strong, and it is the first eigenvalue method in most textbooks. Because it is slow, there are many ways to speed it up.

### Variants

- **Inverse power method.** Apply the method to $A^{-1}$. Its dominant eigenvalue is $1/\lambda_n$, so we get the eigenvalue of $A$ with the **smallest** size. We never form $A^{-1}$: we solve $A\mathbf{w}^{(m)} = \mathbf{z}^{(m-1)}$ instead. With an LU factorization of $A$ (Week 7) done once, each step is only a forward and a back substitution.
- **Shifting.** After we know $\lambda_1$, apply the method to $A - \lambda_1 I$. Its eigenvalues are $\lambda_j - \lambda_1$, so the largest in size is now $\lambda_2 - \lambda_1$ or $\lambda_n - \lambda_1$. This finds another eigenvalue.

### Speed-up 1: translation

Use $B = A - bI$ with a constant $b$. Its eigenvalues are $\lambda_j - b$. Assume all eigenvalues are real, $\lambda_1 > \lambda_2 \ge \dots \ge \lambda_n$, and $\lambda_1 > |\lambda_n|$. (A case like $\lambda_1 = 4$, $\lambda_n = -6$ is excluded, because then $-6$ would be the dominant one.) The dominant eigenvalue of $B$ should stay $\lambda_1 - b$, and the rate becomes

$$
\max\Big\{ \frac{|\lambda_2 - b|}{|\lambda_1 - b|},\ \frac{|\lambda_n - b|}{|\lambda_1 - b|} \Big\} .
$$

Moving $b$ up makes the first ratio smaller and the second one larger. The best $b$ makes them equal: $\lambda_2 - b = -(\lambda_n - b)$, so

$$
b^* = \frac{\lambda_2 + \lambda_n}{2}, \qquad \text{rate} = \frac{\lambda_2 - \lambda_n}{2\lambda_1 - \lambda_2 - \lambda_n} .
$$

The convergence is still linear, only with a smaller rate. If $\lambda_2$ is very close to $\lambda_1$, the gain is small. And to use $b^*$ we need $\lambda_2$ and $\lambda_n$, which we usually do not know. So translation is more a theoretical idea than a practical tool.

### Speed-up 2: Aitken extrapolation

This is the most common speed-up. The error of the power method is a sum of terms of decreasing size,

$$
\lambda_1 = \lambda_1^{(m)} + A_1 + A_2 + \cdots, \qquad |A_1| > |A_2| > \cdots ,
$$

and the largest term behaves like $c\,r^m$ with an unknown rate $r$ (in theory $r = \lambda_2/\lambda_1$). Aitken's method uses three consecutive estimates $\lambda_1^{(m-2)}, \lambda_1^{(m-1)}, \lambda_1^{(m)}$ to estimate this largest term and add it back. What is left starts with $A_2$, so the new sequence converges faster. It is the same Aitken extrapolation that [Week 1](/blog/2026-10-03-numerical-analysis-week-1/) mentioned for fixed-point iteration. For it to work in this simple form we also need $|\lambda_2| \ne |\lambda_3|$, so that the largest error term is clearly separated from the next one.

## 7. Experiments

I wrote one Python script with four small experiments. It uses numpy for matrix products and for the eigenvalues of nonsymmetric matrices.

### A. CG against its bound, and a diagonal preconditioner

Three SPD matrices of size $200 \times 200$, built as $Q\,\mathrm{diag}(\lambda)\,Q^T$ with a random orthogonal $Q$. I counted the CG steps until the energy-norm error was below $10^{-6}$ of its first value, and compared with the smallest $k$ where the bound $2q^k$ drops below $10^{-6}$ ($q$ is the CG rate).

| eigenvalues | $\mathrm{cond}_2$ | rate $q$ | steps (actual) | steps (bound) |
|---|---|---|---|---|
| evenly spread in $[1, 100]$ | $100$ | $0.818$ | $52$ | $73$ |
| evenly spread in $[1, 10^4]$ | $10^4$ | $0.980$ | $80$ | $726$ |
| $195$ in $[1, 2]$, plus $5$ between $100$ and $10^4$ | $10^4$ | $0.980$ | $19$ | $726$ |

- The bound is always true, but it is only an upper bound. For $\mathrm{cond} = 100$ it is not far off.
- The last two matrices have the same condition number, but CG needs $80$ and $19$ steps. The bound only knows the two extreme eigenvalues. CG really depends on how all eigenvalues are spread: a few isolated large eigenvalues cost only a few extra steps.

Then a badly scaled matrix: $A = SMS$, where $M$ is tridiagonal with $4$ on the diagonal and $-1$ beside it (well conditioned), and $S$ is diagonal with entries from $1$ to $1000$ in random order. So $\mathrm{cond}_2(A) = 1.16 \times 10^6$. The diagonal preconditioner $Q = \mathrm{diag}(\sqrt{a_{ii}})$ removes the scaling exactly: $\mathrm{cond}_2(\tilde A) = 3.000$.

| | steps to relative residual $10^{-10}$ | final relative error |
|---|---|---|
| CG on $A$ | $2183$ | $2.2 \times 10^{-6}$ |
| CG with the diagonal preconditioner | $17$ | $1.5 \times 10^{-8}$ |

Without preconditioning, CG needs about $11$ times $N = 200$ steps, because rounding destroys the "at most $N$ steps" property. With it, CG is done in $17$ steps. (The error is larger than the residual in both cases, as the condition number of $A$ predicts, Week 8.)

### B. Gerschgorin discs

For the nonsymmetric matrix

$$
A = \begin{bmatrix} 6 & 1 & -0.5 & 0 \\ 0.5 & 2 & 1 & 0.3 \\ 0 & 1.2 & -1 & 0.4 \\ 0.2 & 0 & 0.3 & -6 \end{bmatrix}
$$

the discs are:

| | center | row radius | column radius |
|---|---|---|---|
| 1 | $6$ | $1.5$ | $0.7$ |
| 2 | $2$ | $1.8$ | $2.2$ |
| 3 | $-1$ | $1.6$ | $1.8$ |
| 4 | $-6$ | $0.5$ | $0.7$ |

- Row discs 1 and 4 are alone, so each holds exactly one eigenvalue, and that eigenvalue is real: one in $[4.5, 7.5]$ and one in $[-6.5, -5.5]$.
- Row discs 2 and 3 overlap (the real intervals $[0.2, 3.8]$ and $[-2.6, 0.6]$). So the theorem only says: two eigenvalues in their union. The column discs 2 and 3 overlap too, so they do not help here.

The true eigenvalues are $6.1169$, $2.2622$, $-1.3571$, $-6.0220$, all real. In fact each lies in its own row disc and its own column disc. But Gerschgorin alone could not tell us that for the middle two.

### C. Perturbation of eigenvalues

I made two $5 \times 5$ matrices with the same eigenvalues $1, 2, 3, 4, 5$: a symmetric one $S = Q\,\mathrm{diag}(1, \dots, 5)\,Q^T$, and a nonsymmetric one $N = P\,\mathrm{diag}(1, \dots, 5)\,P^{-1}$ whose eigenvectors (the columns of $P$) are nearly parallel, with $\mathrm{cond}_2(P) = 250$. Then I added 2000 random perturbations $E$ with $\|E\|_2 = 10^{-6}$ (symmetric ones for $S$).

| | largest eigenvalue shift | Bauer–Fike bound |
|---|---|---|
| symmetric $S$ | $9.9 \times 10^{-7}$ | $10^{-6}$ |
| nonsymmetric $N$ | $9.1 \times 10^{-5}$ | $2.5 \times 10^{-4}$ |

For $S$ the shift never exceeded $\|E\|_2$, and the Wielandt–Hoffman ratio (left side divided by $\|E\|_F$) was at most $0.954$. For $N$ the same small $E$ moved an eigenvalue $91$ times further. The values $s_k$ for $N$ were between $0.0100$ and $0.0200$, so $1/s_k$ is between $50$ and $100$. This matches the factor $91$.

**Residual bound.** For $S$, I took the true eigenvector of $\lambda = 3$ plus random noise as $\mathbf{x}$.

| $\lambda$ | bound $\|\boldsymbol\eta\|_2/\|\mathbf{x}\|_2$ | true distance to nearest eigenvalue |
|---|---|---|
| $2.9$ | $0.182$ | $0.100$ |
| $\mathbf{x}^T S\mathbf{x} / \mathbf{x}^T\mathbf{x} = 3.00658$ | $0.147$ | $0.0066$ |

Both are below the bound. (The second choice of $\lambda$ is much closer. This is the Rayleigh quotient, which comes next week.)

For a nonsymmetric matrix the bound fails. Take $J = \begin{bmatrix} 1 & 10^4 \\ 0 & 1 \end{bmatrix}$, whose only eigenvalue is $1$, and $\lambda = 1.01$, $\mathbf{x} = (1, 10^{-6})$. Then $\|\boldsymbol\eta\|_2/\|\mathbf{x}\|_2 = 1.0 \times 10^{-8}$, but the true distance is $0.01$, a million times larger. A tiny residual says nothing here.

**Similarity.** $\mathrm{cond}_2(S) = 5$. After a random orthogonal similarity $U^TSU$, $\mathrm{cond}_2$ was still $5$. After a general similarity $G^{-1}SG$ (with a random upper triangular $G$), it was $226.7$. The eigenvalues were the same in both cases (difference $9 \times 10^{-15}$).

### D. The power method

A $4 \times 4$ symmetric matrix with eigenvalues $10, 8, 2, 0.5$ (built with a Householder reflection), start $\mathbf{z}^{(0)} = (1, 1, 1, 1)$, and $\mathbf{u} = (1, 1, 1, 1)$ for the eigenvalue estimate. The theory says: rate $8/10 = 0.8$. Translation with $b^* = (8 + 0.5)/2 = 4.25$ gives rate $3.75/5.75 = 0.652$. Aitken removes the $(\lambda_2/\lambda_1)^m$ term, and what is left decays like $\max\{(\lambda_2/\lambda_1)^2, |\lambda_3/\lambda_1|\} = \max\{0.64, 0.2\} = 0.64$.

| | observed rate | theory | steps until error $< 10^{-10}$ |
|---|---|---|---|
| power method | $0.8048$ | $0.8$ | $118$ |
| with translation $b^* = 4.25$ | $0.6580$ | $0.652$ | $62$ |
| power method + Aitken | $0.6479$ | $0.64$ | $65$ |

(The rates are measured between $m = 20$ and $40$ for the plain method, and between $m = 10$ and $30$ for the other two.) The eigenvector error also shrank with rate $0.8004$.

<figure class="viz">
<div class="viz-legend"><span class="viz-key"><span class="viz-swatch" style="background:#2a78d6"></span>power method</span><span class="viz-key"><span class="viz-swatch" style="background:#eb6834"></span>with translation b* = 4.25</span><span class="viz-key"><span class="viz-swatch" style="background:#1baf7a"></span>power method + Aitken</span></div>
<div class="viz-frame">
<svg viewBox="0 0 680 400" role="img" tabindex="0" aria-label="Error of the dominant eigenvalue estimate against the step number m, on a log scale, for a 4 by 4 symmetric matrix with eigenvalues 10, 8, 2 and 0.5. The plain power method falls by a factor 0.8 per step and is at about 5e-11 after 120 steps. With the translation b star equal to 4.25 it falls by about 0.65 per step and reaches 1e-12 after 73 steps. Aitken extrapolation jumps around for the first dozen steps, then falls by about 0.64 per step." class="viz-plot"><line x1="64" x2="560" y1="30.0" y2="30.0" class="viz-grid"/><text x="54" y="34.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">2</tspan></text><line x1="64" x2="560" y1="68.8" y2="68.8" class="viz-grid"/><text x="54" y="72.8" text-anchor="end" class="viz-tick">1</text><line x1="64" x2="560" y1="107.5" y2="107.5" class="viz-grid"/><text x="54" y="111.5" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−2</tspan></text><line x1="64" x2="560" y1="146.2" y2="146.2" class="viz-grid"/><text x="54" y="150.2" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−4</tspan></text><line x1="64" x2="560" y1="185.0" y2="185.0" class="viz-grid"/><text x="54" y="189.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−6</tspan></text><line x1="64" x2="560" y1="223.8" y2="223.8" class="viz-grid"/><text x="54" y="227.8" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−8</tspan></text><line x1="64" x2="560" y1="262.5" y2="262.5" class="viz-grid"/><text x="54" y="266.5" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−10</tspan></text><line x1="64" x2="560" y1="301.2" y2="301.2" class="viz-grid"/><text x="54" y="305.2" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−12</tspan></text><line x1="64" x2="560" y1="340.0" y2="340.0" class="viz-grid"/><text x="54" y="344.0" text-anchor="end" class="viz-tick">10<tspan dy="-0.5em" font-size="75%">−14</tspan></text><text x="64.0" y="362" text-anchor="middle" class="viz-tick">1</text><text x="143.2" y="362" text-anchor="middle" class="viz-tick">20</text><text x="226.6" y="362" text-anchor="middle" class="viz-tick">40</text><text x="309.9" y="362" text-anchor="middle" class="viz-tick">60</text><text x="393.3" y="362" text-anchor="middle" class="viz-tick">80</text><text x="476.6" y="362" text-anchor="middle" class="viz-tick">100</text><text x="560.0" y="362" text-anchor="middle" class="viz-tick">120</text><text x="312.0" y="388" text-anchor="middle" class="viz-axis-title">Step m</text><text x="64" y="14" class="viz-axis-title">Error |λ₁⁽ᵐ⁾ − λ₁|</text><path d="M64.0,61.3 L68.2,63.3 L72.3,64.1 L76.5,64.5 L80.7,64.9 L84.8,65.4 L89.0,65.9 L93.2,66.5 L97.3,67.2 L101.5,68.0 L105.7,68.9 L109.8,69.9 L114.0,71.0 L118.2,72.2 L122.4,73.5 L126.5,74.9 L130.7,76.4 L134.9,77.9 L139.0,79.5 L143.2,81.1 L147.4,82.8 L151.5,84.5 L155.7,86.3 L159.9,88.1 L164.0,89.8 L168.2,91.7 L172.4,93.5 L176.5,95.3 L180.7,97.1 L184.9,99.0 L189.0,100.9 L193.2,102.7 L197.4,104.6 L201.5,106.4 L205.7,108.3 L209.9,110.2 L214.1,112.0 L218.2,113.9 L222.4,115.8 L226.6,117.7 L230.7,119.5 L234.9,121.4 L239.1,123.3 L243.2,125.2 L247.4,127.0 L251.6,128.9 L255.7,130.8 L259.9,132.7 L264.1,134.6 L268.2,136.4 L272.4,138.3 L276.6,140.2 L280.7,142.1 L284.9,143.9 L289.1,145.8 L293.2,147.7 L297.4,149.6 L301.6,151.5 L305.7,153.3 L309.9,155.2 L314.1,157.1 L318.3,159.0 L322.4,160.8 L326.6,162.7 L330.8,164.6 L334.9,166.5 L339.1,168.4 L343.3,170.2 L347.4,172.1 L351.6,174.0 L355.8,175.9 L359.9,177.7 L364.1,179.6 L368.3,181.5 L372.4,183.4 L376.6,185.3 L380.8,187.1 L384.9,189.0 L389.1,190.9 L393.3,192.8 L397.4,194.6 L401.6,196.5 L405.8,198.4 L409.9,200.3 L414.1,202.2 L418.3,204.0 L422.5,205.9 L426.6,207.8 L430.8,209.7 L435.0,211.5 L439.1,213.4 L443.3,215.3 L447.5,217.2 L451.6,219.0 L455.8,220.9 L460.0,222.8 L464.1,224.7 L468.3,226.6 L472.5,228.4 L476.6,230.3 L480.8,232.2 L485.0,234.1 L489.1,235.9 L493.3,237.8 L497.5,239.7 L501.6,241.6 L505.8,243.5 L510.0,245.3 L514.2,247.2 L518.3,249.1 L522.5,251.0 L526.7,252.8 L530.8,254.7 L535.0,256.6 L539.2,258.5 L543.3,260.4 L547.5,262.2 L551.7,264.1 L555.8,266.0 L560.0,267.9" fill="none" stroke="#2a78d6" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="560.0" cy="267.9" r="4" fill="#2a78d6" stroke="#ffffff" stroke-width="2"/><path d="M64.0,61.3 L68.2,67.0 L72.3,63.5 L76.5,66.9 L80.7,66.2 L84.8,69.2 L89.0,69.9 L93.2,73.3 L97.3,74.9 L101.5,78.8 L105.7,80.9 L109.8,85.2 L114.0,87.5 L118.2,92.0 L122.4,94.5 L126.5,99.0 L130.7,101.6 L134.9,106.1 L139.0,108.7 L143.2,113.3 L147.4,115.9 L151.5,120.5 L155.7,123.1 L159.9,127.7 L164.0,130.3 L168.2,134.9 L172.4,137.5 L176.5,142.0 L180.7,144.7 L184.9,149.2 L189.0,151.9 L193.2,156.4 L197.4,159.0 L201.5,163.6 L205.7,166.2 L209.9,170.8 L214.1,173.4 L218.2,178.0 L222.4,180.6 L226.6,185.2 L230.7,187.8 L234.9,192.4 L239.1,195.0 L243.2,199.6 L247.4,202.2 L251.6,206.8 L255.7,209.4 L259.9,214.0 L264.1,216.6 L268.2,221.2 L272.4,223.8 L276.6,228.4 L280.7,231.0 L284.9,235.6 L289.1,238.2 L293.2,242.8 L297.4,245.4 L301.6,249.9 L305.7,252.6 L309.9,257.1 L314.1,259.8 L318.3,264.3 L322.4,266.9 L326.6,271.5 L330.8,274.1 L334.9,278.7 L339.1,281.3 L343.3,285.9 L347.4,288.5 L351.6,293.1 L355.8,295.7 L359.9,300.3 L364.1,302.9" fill="none" stroke="#eb6834" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="364.1" cy="302.9" r="4" fill="#eb6834" stroke="#ffffff" stroke-width="2"/><path d="M72.3,64.5 L76.5,65.0 L80.7,68.1 L84.8,59.4 L89.0,61.4 L93.2,61.1 L97.3,60.1 L101.5,58.0 L105.7,53.2 L109.8,40.7 L114.0,59.6 L118.2,66.9 L122.4,72.4 L126.5,77.1 L130.7,81.4 L134.9,85.5 L139.0,89.4 L143.2,93.3 L147.4,97.1 L151.5,101.0 L155.7,104.7 L159.9,108.5 L164.0,112.3 L168.2,116.1 L172.4,119.8 L176.5,123.6 L180.7,127.3 L184.9,131.1 L189.0,134.8 L193.2,138.6 L197.4,142.4 L201.5,146.1 L205.7,149.9 L209.9,153.6 L214.1,157.4 L218.2,161.1 L222.4,164.9 L226.6,168.6 L230.7,172.4 L234.9,176.2 L239.1,179.9 L243.2,183.7 L247.4,187.4 L251.6,191.2 L255.7,194.9 L259.9,198.7 L264.1,202.4 L268.2,206.2 L272.4,209.9 L276.6,213.7 L280.7,217.5 L284.9,221.2 L289.1,225.0 L293.2,228.7 L297.4,232.5 L301.6,236.2 L305.7,240.0 L309.9,243.7 L314.1,247.5 L318.3,251.3 L322.4,255.0 L326.6,258.8 L330.8,262.5 L334.9,266.3 L339.1,270.0 L343.3,273.8 L347.4,277.6 L351.6,281.2 L355.8,285.3 L359.9,288.6 L364.1,292.6 L368.3,295.7 L372.4,302.7" fill="none" stroke="#1baf7a" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/><circle cx="372.4" cy="302.7" r="4" fill="#1baf7a" stroke="#ffffff" stroke-width="2"/><text x="570.0" y="271.9" class="viz-label">plain</text><text x="374.1" y="320.9" class="viz-label">translation</text><text x="382.4" y="296.7" class="viz-label">Aitken</text><line x1="0" x2="0" y1="30" y2="340" class="viz-crosshair" visibility="hidden"/></svg>
<div class="viz-tooltip" hidden></div>
</div>
<figcaption>Error of the estimate of the largest eigenvalue (λ₁ = 10) for a 4 × 4 symmetric matrix with eigenvalues 10, 8, 2, 0.5, start z⁽⁰⁾ = (1, 1, 1, 1), on a log scale. A line stops when the error drops below 10<sup>−12</sup>; after that only rounding is left ("rounding" in the table). Aitken needs three estimates, so it starts at m = 3. Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>
<details class="viz-table"><summary>Show the numbers</summary><table><thead><tr><th>m</th><th>power method</th><th>with translation b* = 4.25</th><th>power method + Aitken</th></tr></thead><tbody><tr><td>1</td><td>2.43</td><td>2.44</td><td>–</td></tr><tr><td>2</td><td>1.91</td><td>1.24</td><td>–</td></tr><tr><td>3</td><td>1.74</td><td>1.86</td><td>1.66</td></tr><tr><td>5</td><td>1.58</td><td>1.36</td><td>1.08</td></tr><tr><td>10</td><td>1.09</td><td>0.303</td><td>3.57</td></tr><tr><td>15</td><td>0.567</td><td>0.0469</td><td>0.648</td></tr><tr><td>20</td><td>0.23</td><td>5.02e-3</td><td>0.054</td></tr><tr><td>30</td><td>0.0275</td><td>7.01e-5</td><td>6.06e-4</td></tr><tr><td>40</td><td>2.99e-3</td><td>9.75e-7</td><td>6.99e-6</td></tr><tr><td>50</td><td>3.21e-4</td><td>1.36e-8</td><td>8.06e-8</td></tr><tr><td>60</td><td>3.45e-5</td><td>1.89e-10</td><td>9.29e-10</td></tr><tr><td>70</td><td>3.70e-6</td><td>2.63e-12</td><td>1.09e-11</td></tr><tr><td>80</td><td>3.98e-7</td><td>rounding</td><td>rounding</td></tr><tr><td>100</td><td>4.58e-9</td><td>rounding</td><td>rounding</td></tr><tr><td>120</td><td>5.28e-11</td><td>rounding</td><td>rounding</td></tr></tbody></table></details>
<script>(() => {const fig = document.currentScript.closest('figure');const svg = fig.querySelector('svg');const line = svg.querySelector('.viz-crosshair');const tip = fig.querySelector('.viz-tooltip');const names = ["power method", "translation", "Aitken"]; const colors = ["#2a78d6", "#eb6834", "#1baf7a"];const rows = [["2.43", "2.44", "\u2013"], ["1.91", "1.24", "\u2013"], ["1.74", "1.86", "1.66"], ["1.65", "1.24", "1.55"], ["1.58", "1.36", "1.08"], ["1.49", "0.944", "3.02"], ["1.4", "0.877", "2.4"], ["1.31", "0.581", "2.48"], ["1.2", "0.484", "2.8"], ["1.09", "0.303", "3.57"], ["0.983", "0.236", "6.37"], ["0.872", "0.142", "28.2"], ["0.764", "0.107", "2.97"], ["0.662", "0.0632", "1.24"], ["0.567", "0.0469", "0.648"], ["0.481", "0.0274", "0.372"], ["0.404", "0.0202", "0.223"], ["0.337", "0.0118", "0.137"], ["0.279", "8.65e-3", "0.0857"], ["0.23", "5.02e-3", "0.054"], ["0.188", "3.69e-3", "0.0342"], ["0.153", "2.14e-3", "0.0218"], ["0.125", "1.57e-3", "0.0139"], ["0.101", "9.10e-4", "8.86e-3"], ["0.0815", "6.68e-4", "5.66e-3"], ["0.0658", "3.87e-4", "3.62e-3"], ["0.053", "2.84e-4", "2.31e-3"], ["0.0426", "1.65e-4", "1.48e-3"], ["0.0342", "1.21e-4", "9.48e-4"], ["0.0275", "7.01e-5", "6.06e-4"], ["0.022", "5.14e-5", "3.88e-4"], ["0.0177", "2.98e-5", "2.48e-4"], ["0.0142", "2.19e-5", "1.59e-4"], ["0.0113", "1.27e-5", "1.02e-4"], ["9.09e-3", "9.30e-6", "6.51e-5"], ["7.28e-3", "5.39e-6", "4.17e-5"], ["5.82e-3", "3.95e-6", "2.67e-5"], ["4.66e-3", "2.29e-6", "1.71e-5"], ["3.73e-3", "1.68e-6", "1.09e-5"], ["2.99e-3", "9.75e-7", "6.99e-6"], ["2.39e-3", "7.15e-7", "4.47e-6"], ["1.91e-3", "4.15e-7", "2.86e-6"], ["1.53e-3", "3.04e-7", "1.83e-6"], ["1.22e-3", "1.76e-7", "1.17e-6"], ["9.80e-4", "1.29e-7", "7.50e-7"], ["7.84e-4", "7.51e-8", "4.80e-7"], ["6.27e-4", "5.50e-8", "3.07e-7"], ["5.02e-4", "3.19e-8", "1.97e-7"], ["4.01e-4", "2.34e-8", "1.26e-7"], ["3.21e-4", "1.36e-8", "8.06e-8"], ["2.57e-4", "9.96e-9", "5.16e-8"], ["2.06e-4", "5.78e-9", "3.30e-8"], ["1.64e-4", "4.24e-9", "2.11e-8"], ["1.32e-4", "2.46e-9", "1.35e-8"], ["1.05e-4", "1.80e-9", "8.65e-9"], ["8.42e-5", "1.04e-9", "5.54e-9"], ["6.73e-5", "7.66e-10", "3.54e-9"], ["5.39e-5", "4.44e-10", "2.27e-9"], ["4.31e-5", "3.26e-10", "1.45e-9"], ["3.45e-5", "1.89e-10", "9.29e-10"], ["2.76e-5", "1.39e-10", "5.94e-10"], ["2.21e-5", "8.04e-11", "3.80e-10"], ["1.77e-5", "5.90e-11", "2.43e-10"], ["1.41e-5", "3.42e-11", "1.56e-10"], ["1.13e-5", "2.51e-11", "9.98e-11"], ["9.04e-6", "1.45e-11", "6.38e-11"], ["7.23e-6", "1.07e-11", "4.09e-11"], ["5.78e-6", "6.19e-12", "2.61e-11"], ["4.63e-6", "4.54e-12", "1.67e-11"], ["3.70e-6", "2.63e-12", "1.09e-11"], ["2.96e-6", "1.93e-12", "6.68e-12"], ["2.37e-6", "1.12e-12", "4.49e-12"], ["1.90e-6", "8.21e-13", "2.79e-12"], ["1.52e-6", "rounding", "1.93e-12"], ["1.21e-6", "rounding", "8.38e-13"], ["9.71e-7", "rounding", "rounding"], ["7.76e-7", "rounding", "rounding"], ["6.21e-7", "rounding", "rounding"], ["4.97e-7", "rounding", "rounding"], ["3.98e-7", "rounding", "rounding"], ["3.18e-7", "rounding", "rounding"], ["2.54e-7", "rounding", "rounding"], ["2.04e-7", "rounding", "rounding"], ["1.63e-7", "rounding", "rounding"], ["1.30e-7", "rounding", "rounding"], ["1.04e-7", "rounding", "rounding"], ["8.34e-8", "rounding", "rounding"], ["6.67e-8", "rounding", "rounding"], ["5.34e-8", "rounding", "rounding"], ["4.27e-8", "rounding", "rounding"], ["3.41e-8", "rounding", "rounding"], ["2.73e-8", "rounding", "rounding"], ["2.19e-8", "rounding", "rounding"], ["1.75e-8", "rounding", "rounding"], ["1.40e-8", "rounding", "rounding"], ["1.12e-8", "rounding", "rounding"], ["8.95e-9", "rounding", "rounding"], ["7.16e-9", "rounding", "rounding"], ["5.73e-9", "rounding", "rounding"], ["4.58e-9", "rounding", "rounding"], ["3.67e-9", "rounding", "rounding"], ["2.93e-9", "rounding", "rounding"], ["2.35e-9", "rounding", "rounding"], ["1.88e-9", "rounding", "rounding"], ["1.50e-9", "rounding", "rounding"], ["1.20e-9", "rounding", "rounding"], ["9.61e-10", "rounding", "rounding"], ["7.69e-10", "rounding", "rounding"], ["6.15e-10", "rounding", "rounding"], ["4.92e-10", "rounding", "rounding"], ["3.94e-10", "rounding", "rounding"], ["3.15e-10", "rounding", "rounding"], ["2.52e-10", "rounding", "rounding"], ["2.02e-10", "rounding", "rounding"], ["1.61e-10", "rounding", "rounding"], ["1.29e-10", "rounding", "rounding"], ["1.03e-10", "rounding", "rounding"], ["8.26e-11", "rounding", "rounding"], ["6.61e-11", "rounding", "rounding"], ["5.28e-11", "rounding", "rounding"]]; const ms = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120];const width = 680, last = ms.length - 1;const xs = [64.0, 68.2, 72.3, 76.5, 80.7, 84.8, 89.0, 93.2, 97.3, 101.5, 105.7, 109.8, 114.0, 118.2, 122.4, 126.5, 130.7, 134.9, 139.0, 143.2, 147.4, 151.5, 155.7, 159.9, 164.0, 168.2, 172.4, 176.5, 180.7, 184.9, 189.0, 193.2, 197.4, 201.5, 205.7, 209.9, 214.1, 218.2, 222.4, 226.6, 230.7, 234.9, 239.1, 243.2, 247.4, 251.6, 255.7, 259.9, 264.1, 268.2, 272.4, 276.6, 280.7, 284.9, 289.1, 293.2, 297.4, 301.6, 305.7, 309.9, 314.1, 318.3, 322.4, 326.6, 330.8, 334.9, 339.1, 343.3, 347.4, 351.6, 355.8, 359.9, 364.1, 368.3, 372.4, 376.6, 380.8, 384.9, 389.1, 393.3, 397.4, 401.6, 405.8, 409.9, 414.1, 418.3, 422.5, 426.6, 430.8, 435.0, 439.1, 443.3, 447.5, 451.6, 455.8, 460.0, 464.1, 468.3, 472.5, 476.6, 480.8, 485.0, 489.1, 493.3, 497.5, 501.6, 505.8, 510.0, 514.2, 518.3, 522.5, 526.7, 530.8, 535.0, 539.2, 543.3, 547.5, 551.7, 555.8, 560.0];let current = -1;const show = (k) => { k = Math.max(0, Math.min(last, k)); current = k; const x = xs[k]; line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible'); tip.replaceChildren(); const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = 'm = ' + ms[k]; tip.append(head); names.forEach((name, i) => {  const row = document.createElement('div'); row.className = 'viz-tooltip-row';  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];  const value = document.createElement('strong'); value.textContent = rows[k][i];  const label = document.createElement('span'); label.textContent = name;  row.append(key, value, label); tip.append(row); }); const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect(); const xp = box.left - frame.left + x * box.width / width; tip.hidden = false; const room = frame.width - tip.offsetWidth - 8; tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px'; tip.style.top = (box.top - frame.top + 8) + 'px';};const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };svg.addEventListener('pointermove', (event) => { const box = svg.getBoundingClientRect(); const x = (event.clientX - box.left) * width / box.width; let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);});svg.addEventListener('pointerleave', hide);svg.addEventListener('focus', () => show(current < 0 ? 0 : current));svg.addEventListener('blur', hide);svg.addEventListener('keydown', (event) => { if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); } if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); } if (event.key === 'Escape') hide();});})();</script>
</figure>

Two things in the chart. First, the start $(1, 1, 1, 1)$ has only a small part along $\mathbf{x}_1$, so all three curves stay flat for about ten steps before the $\lambda_1$ part takes over. Second, Aitken jumps around in those early steps (the error even reaches $28$ at $m = 12$). Aitken assumes that one error term already dominates. Before that is true, its extrapolation can make things worse. Once the plain method settles, Aitken is as fast as the best translation, and it needs no knowledge of $\lambda_2$ or $\lambda_n$.

Two more checks.

- **Inverse power method** on the same matrix: the estimate of the smallest eigenvalue was $0.51367$, $0.5000129$ and $0.500000000012$ after $5$, $10$ and $20$ steps. The rate is $0.5/2 = 0.25$, much faster.
- **The sign of $\beta_m$.** With eigenvalues $-10, 8, 2, 0.5$, dividing by $\beta_m$ with its sign gave $\|\mathbf{z}^{(41)} - \mathbf{z}^{(40)}\|_\infty = 7.6 \times 10^{-4}$, still converging. Dividing by $|\beta_m|$ instead gave $2.000$: the vector flips its sign at every step and never settles.

## Summary

| Topic | Main point |
|---|---|
| CG orthogonality | Directions are $A$-orthogonal and residuals orthogonal to **all** earlier ones, so CG never repeats a direction. This is why it beats steepest descent. |
| Remarks on CG | At most $N$ steps without rounding. Use only for SPD matrices. Its search space is the Krylov subspace. |
| CG bound | Rate $\frac{\sqrt\kappa - 1}{\sqrt\kappa + 1}$ instead of about $1 - 1/\kappa$. Large $\kappa$ is still slow. |
| Preconditioning | $\tilde A = Q^{-1}AQ^{-T}$ stays SPD, and we want $\mathrm{cond}(\tilde A) \approx 1$. Left changes the equations, right changes the variable. |
| Gerschgorin | Each eigenvalue lies in a disc centered at $a_{ii}$ with radius $\sum_{j\ne i}|a_{ij}|$. A separate group of $m$ discs has exactly $m$ eigenvalues. Columns work too. |
| Perturbation | Symmetric: eigenvalues move at most $\|E\|_2$ (Bauer–Fike, Wielandt–Hoffman). Nonsymmetric: can be much more ($\|P\|\|P^{-1}\|$, $1/s_k$). |
| Residual bound | Symmetric: $\min_j|\lambda - \lambda_j| \le \|A\mathbf{x} - \lambda\mathbf{x}\|_2 / \|\mathbf{x}\|_2$. |
| Unitary | $\|U\mathbf{x}\|_2 = \|\mathbf{x}\|_2$. Use unitary similarity, because it keeps the sensitivity of the eigenvalues. |
| Power method | Multiply by $A$ and rescale by the largest entry (with its sign). Linear convergence with rate $|\lambda_2/\lambda_1|$. |
| Variants | $A^{-1}$ gives the smallest eigenvalue. $A - \lambda_1 I$ gives another one. |
| Speed-ups | Translation $b^* = (\lambda_2 + \lambda_n)/2$ (needs unknown eigenvalues). Aitken removes the largest error term (needs $|\lambda_2| \ne |\lambda_3|$). |

The main thing I take from this week: the condition number and the eigenvalues keep coming back. They decide how fast CG runs, how much rounding can move a computed eigenvalue, and how fast the power method converges. Symmetric matrices are the friendly case almost everywhere.

The full script, with all the numbers and the chart, is in [this site's repository](https://github.com/doubleyands/doubleyands.github.io/tree/main/scripts/posts/numerical-analysis/week-10).
