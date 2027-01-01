---
title: "Paper Review: DeepONet, a Network That Takes a Function as Input"
description: "DeepONet learns a map from an input function to a solution. I read its main formula one symbol at a time, set the weights of a tiny DeepONet by hand, and check what the theorem promises."
pubDate: 2027-01-02
project: paper-reviews
tags: [neural operators, DeepONet, paper review, universal approximation]
---

**Paper.** Lu Lu, Pengzhan Jin, George Em Karniadakis, *DeepONet: Learning nonlinear operators for identifying differential equations based on the universal approximation theorem of operators*, [arXiv:1910.03193](https://arxiv.org/abs/1910.03193). The journal version is in [Nature Machine Intelligence 3, 218–229 (2021)](https://doi.org/10.1038/s42256-021-00302-5). I read the arXiv version.

The idea fits in one sentence. **DeepONet puts the input function and the coordinate into two networks, multiplies their outputs, and adds the products to get the solution.**

The main theorem was hard for me at first. This post follows the questions I had.

## 1. What does it learn?

Take a small equation on $[0, 1]$:

$$
s'(x) = u(x), \qquad s(0) = 0.
$$

We choose $u$, and $s$ is the solution. If $u$ changes, $s$ changes too.

| input $u(x)$ | solution $s(y)$ |
|---|---|
| $5$ | $5y$ |
| $2 + 3x$ | $2y + 1.5y^2$ |
| $1 + 4x$ | $y + 2y^2$ |

The rule "$u$ goes to $s$" is called an **operator**. We write it as $G$. Then $G(u)$ is the whole solution, and $G(u)(y)$ is its value at the point $y$. For $u = 2 + 3x$ and $y = 1$, we get $G(u)(y) = 3.5$.

A standard PINN learns one row of this table. For a new $u$, we train it again. DeepONet learns the rule $G$. After training, a new $u$ needs only one forward pass.

## 2. The words before the formula

The theorem starts with $K_1$, $K_2$, $V$, $C(K_1)$, and a Banach space $X$. Each word has a simple example.

- **Compact set**: in $\mathbb{R}^d$, this means closed and bounded. $[0, 1]$ is compact. $(0, 1)$ is not, because the end points are missing. $[0, \infty)$ is not, because it has no upper bound. A compact set can have several pieces: $[0, 1] \cup [2, 3]$ and $\{0, 1, 2\}$ are both compact.
- **$K_1$ and $K_2$**: $u$ lives on $K_1$, and the solution lives on $K_2$. In our example, both are $[0, 1]$.
- **$C(K_1)$**: the set of all continuous functions on $K_1$. One element of this set is a whole function, not a number.
- **$V$**: a compact set inside $C(K_1)$. It holds the input functions that we allow. One example is the set of all lines $a + bx$ with $|a| \le 5$ and $|b| \le 5$. Both $5$ and $2 + 3x$ are in it. For sets of functions, closed and bounded is not enough. The functions must also be equicontinuous (the Arzelà–Ascoli theorem, in the paper's appendix).
- **$X$**: a Banach space. It is a vector space with a norm, and no limits are missing. $\mathbb{R}^d$ is one. In the paper's experiments, $K_1$ is an interval, so we can read $X$ as $\mathbb{R}$.

## 3. The formula

Theorem 1 says this. Pick any error $\varepsilon > 0$. Then there are sizes $n, p, m$, sensor points $x_j$, and weights such that

$$
\Bigg| G(u)(y) - \sum_{k=1}^{p} \underbrace{\sum_{i=1}^{n} c_i^k\, \sigma\Big(\sum_{j=1}^{m} \xi_{ij}^k\, u(x_j) + \theta_i^k\Big)}_{\text{branch } B_k} \; \underbrace{\sigma(w_k \cdot y + \zeta_k)}_{\text{trunk } T_k} \Bigg| < \varepsilon
$$

for all $u \in V$ and all $y \in K_2$.

The first term $G(u)(y)$ is the true solution. The sum is the output of the network. So the theorem says: **a network of this shape can get as close to the true solution as we want.**

The symbols are the usual parts of a neural network.

| symbol | meaning |
|---|---|
| $u(x_j)$ | the value of $u$ at sensor $j$. These $m$ numbers are the input of the branch |
| $\xi_{ij}^k,\ \theta_i^k$ | weight and bias of the hidden layer in branch $k$ |
| $c_i^k$ | weight of the output layer in branch $k$ |
| $w_k,\ \zeta_k$ | weight and bias of the trunk |
| $\sigma$ | activation function |
| $m,\ n,\ p$ | number of sensors, hidden neurons, and branch–trunk pairs |

The sums were still hard to see, so I drew them. One tile is one number. Here $m = 5$, $n = 4$, $p = 3$.

<div class="wide">

![The DeepONet formula as tiles. Step 1: for each k, a 4 by 5 weight matrix times the 5 sensor values plus a bias gives 4 hidden values. Step 2: a row of 4 weights times the 4 hidden values gives one number B_k. Step 3: three weights times y plus three biases gives three trunk values T_k. Step 4: the row B times the column T gives the prediction of G(u)(y).](../../assets/posts/paper-reviews/deeponet-tiles-en.png)

</div>

Steps 1 and 2 are the branch. They turn $u$ into the numbers $B_1, B_2, B_3$. Step 3 is the trunk. It turns $y$ into the numbers $T_1, T_2, T_3$. Step 4 multiplies them in pairs and adds the products.

## 4. Why do we multiply?

This was my biggest question. Two answers helped me.

**It is the output layer of a PINN with new weights.** The last layer of a PINN is $\sum_k W_k\, h_k(y)$. Here $h_k(y)$ are the values of the last hidden layer, and $W_k$ are weights. After training, $W_k$ is a fixed number, so the network gives one solution. In DeepONet, the same layer is $\sum_k B_k(u)\, T_k(y)$. Now the weight is the output of another network. A new $u$ gives new weights, and the new weights give a new solution. The paper also explains it this way.

**Adding is not enough.** Suppose we add the two outputs: $B(u) + T(y)$. If $u$ changes, only $B(u)$ changes, and it is the same number for every $y$. So the curve can only move up or down. But $5y$ and $2y + 1.5y^2$ have different shapes. With the product, $u$ can change the shape.

There is also a third way. We can put $u$ and $y$ together into one large network. The paper uses this as its baseline, and section 8 shows the result.

## 5. A DeepONet by hand

Let us build a DeepONet for $s' = u$ without any training. I use two sensors, $x_1 = 0.25$ and $x_2 = 0.75$, and $p = 2$. I choose the weights myself.

$$
\begin{aligned}
B_1 &= u(0.25), & B_2 &= u(0.75) - u(0.25), \\
T_1 &= \text{ReLU}(y), & T_2 &= \text{ReLU}(y - 0.5).
\end{aligned}
$$

This branch is one linear layer without $\sigma$. That is enough here, because $G$ is linear in $u$.

- For $u = 2 + 3x$, the sensors read $2.75$ and $4.25$. So $B_1 = 2.75$ and $B_2 = 1.5$. At $y = 1$, the prediction is $2.75 \times 1 + 1.5 \times 0.5 = 3.5$. The true value is $3.5$.
- For $u = 5$, the sensors read $5$ and $5$. So $B_1 = 5$ and $B_2 = 0$. The prediction is $5y$, and this is the exact solution.

![Top: the two trunk curves T1 = ReLU(y) and T2 = ReLU(y - 0.5). Bottom left: for u = 2 + 3x the branch gives 2.75 and 1.5, and the sum of the two scaled curves meets the true solution at y = 0.5 and y = 1. Bottom right: for u = 5 the branch gives 5 and 0, and the prediction is the exact solution.](../../assets/posts/paper-reviews/deeponet-byhand-en.png)

The trunk curves are the same in both cases. Only the two numbers $B_1$ and $B_2$ change. **The trunk gives the basis functions, and the branch gives the coefficients.**

For $u = 2 + 3x$, the largest error is about $0.094$. Two straight pieces cannot follow a parabola. With more trunk curves (a larger $p$), the error gets smaller. A trained DeepONet has the same structure, but it finds $B_k$ and $T_k$ from data.

The whole network is a few lines of Python:

```python
import numpy as np

def deeponet(u, y):
    B = np.array([[1, 0], [-1, 1]]) @ u(np.array([0.25, 0.75]))  # branch
    T = np.maximum(y - np.array([0, 0.5]), 0)                    # trunk
    return B @ T

print(deeponet(lambda x: 2 + 3 * x, 1.0))  # 3.5
```

## 6. Why is the theorem true?

The paper does not prove Theorem 1. It takes the theorem from [Chen and Chen (1995)](https://doi.org/10.1109/72.392253). The idea has two steps.

1. Fix $u$. Then $G(u)$ is a continuous function of $y$, so a network with one hidden layer can approximate it: $\sum_k B_k\, \sigma(w_k \cdot y + \zeta_k)$. Because $V$ is compact, the same $w_k$ and $\zeta_k$ work for every $u$ in $V$. Only the coefficients $B_k$ depend on $u$.
2. Each $B_k(u)$ takes a function and returns one number. It is also continuous. So a second network can approximate it from the sensor values $u(x_1), \dots, u(x_m)$.

Put step 2 into step 1, and the formula appears. The product is "coefficient times basis function".

The theorem has a limit, and the paper says so. It only says that good weights **exist**. It does not say that training finds them, and it does not say how well the network works on a new $u$.

## 7. From the theorem to DeepONet

The network in the theorem is shallow. The paper changes three things.

- **Deeper networks.** The branch and the trunk can have many layers.
- **One branch network.** The theorem has $p$ separate branch networks. The paper calls this the *stacked* DeepONet. The *unstacked* DeepONet has one branch network with $p$ outputs. It has fewer parameters.
- **Bias.** The paper adds biases to the branch and one more bias $b_0$ at the end.

**Training data.** One data point is a triple $(u, y, G(u)(y))$. We solve the equation for one $u$ with a numerical solver, and we read the solution at some points $y$. With 100 functions and 100 points for each, we get 10,000 data points. So this is supervised learning. The loss has no PDE residual.

There is one rule. The sensor points must be the same for every $u$. The points $y$ can be anywhere.

## 8. Results in the paper

These numbers are from the paper. I did not run the experiments again.

| problem | result |
|---|---|
| $s' = u$ | The best fully connected network after a grid search has a test MSE of about $10^{-4}$. DeepONet has a smaller test error, because its generalization error is much smaller |
| $s' = -s^2 + u$ | The unstacked DeepONet has a smaller test error than the stacked one |
| pendulum with a force $u(t)$ | With few sensors, the MSE falls like $4.6^{-m}$. After about 10 sensors, more sensors do not help. The MSE grows like $8^T$ with the final time $T$ |
| diffusion–reaction PDE | 100 input functions with 1000 points each give a test MSE of about $10^{-5}$ |

The first row is the main message for me. The network with $u$ and $y$ together can also learn $G$. But DeepONet works better on new inputs. The paper gives the structure as the reason: $u$ and $y$ are two different things, and the two networks already know this.

## 9. Limits

- **The basis is fixed after training.** Every prediction is a sum of the same $p$ trunk curves. If the solution has a sharp front and the front moves with $u$, we need many curves. [Lanthaler et al. (2022)](https://arxiv.org/abs/2210.01074) study this problem.
- **The sensors are fixed.** If the sensor points change, the branch does not work any more.
- **It needs solved examples.** A numerical solver must make the training data first.

## Summary

- An operator $G$ takes a function $u$ and returns the solution.
- DeepONet computes $\sum_k B_k(u)\, T_k(y)$. The branch gives the coefficients, and the trunk gives the basis functions.
- The theorem says that such a network exists. Training it well is a separate question.

The next paper to read is the Fourier neural operator (FNO). It has the same goal, but it mixes the information with a Fourier transform in every layer. I used one in [this post](/blog/2026-11-05-neural-operator-fno/).
