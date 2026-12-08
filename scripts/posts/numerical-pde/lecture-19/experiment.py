"""Experiment for the Lecture 19 post: 1D linear finite elements for -u'' = f on (0, 1), u(0) = u(1) = 0.

Exact solution u(x) = e^{2x} sin(pi x), so f(x) = e^{2x} ((pi^2 - 4) sin(pi x) - 4 pi cos(pi x)).
Uniform mesh with N elements, hat functions phi_1 ... phi_{N-1}.

Part 1: the stiffness matrix. Assemble A_ij = int phi_i' phi_j' element by element and compare it with
        (1/h) tridiag(-1, 2, -1). Check symmetry and the smallest eigenvalue (positive definite).
Part 2: same matrix, four right sides b_j:
          a) FE load, b_j = int f phi_j, computed with 10-point Gauss on each element ("exact"),
          b) h f(x_j)                           (= finite differences, multiplied by h),
          c) int_{x_j - h/2}^{x_j + h/2} f      (= vertex-centered finite volumes, multiplied by h),
          d) FE load with Simpson's rule on each element.
        Measure the largest error at the nodes.
Part 3: FE solution with the exact load: L2 and H1-seminorm errors between the nodes, and the same
        errors for the piecewise linear interpolant of u.
Part 4: energy. F(v) = 1/2 int v'^2 - int f v. Check F(u_h + e v) - F(u_h) = e^2/2 int v'^2 for random v in V_h.

Uses numpy (Gauss points, a small eigenvalue check, random numbers). Writes experiment.json.
Run: python scripts/posts/numerical-pde/lecture-19/experiment.py
"""

import json
import math
from pathlib import Path

import numpy as np

PI = math.pi
GX, GW = np.polynomial.legendre.leggauss(10)


def u_exact(x):
    return np.exp(2 * x) * np.sin(PI * x)


def du_exact(x):
    return np.exp(2 * x) * (2 * np.sin(PI * x) + PI * np.cos(PI * x))


def f(x):
    return np.exp(2 * x) * ((PI**2 - 4) * np.sin(PI * x) - 4 * PI * np.cos(PI * x))


def gauss(g, a, b):
    """10-point Gauss-Legendre on [a, b]."""
    x = 0.5 * (b - a) * GX + 0.5 * (a + b)
    return 0.5 * (b - a) * float(np.sum(GW * g(x)))


def assemble(N):
    """Global stiffness matrix from element matrices (1/h) [[1, -1], [-1, 1]]; interior nodes only."""
    h = 1.0 / N
    A = np.zeros((N - 1, N - 1))
    ke = np.array([[1.0, -1.0], [-1.0, 1.0]]) / h
    for e in range(N):  # element [x_e, x_{e+1}], local nodes e and e+1
        for a in range(2):
            for b in range(2):
                i, j = e + a - 1, e + b - 1  # interior index = node index - 1
                if 0 <= i < N - 1 and 0 <= j < N - 1:
                    A[i, j] += ke[a, b]
    return A


def thomas(N, b):
    """Solve (1/h) tridiag(-1, 2, -1) x = b."""
    h = 1.0 / N
    n = N - 1
    lo = [-1.0 / h] * n
    di = [2.0 / h] * n
    up = [-1.0 / h] * n
    c = [0.0] * n
    d = [0.0] * n
    c[0] = up[0] / di[0]
    d[0] = b[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / m
        d[i] = (b[i] - lo[i] * d[i - 1]) / m
    x = [0.0] * n
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return np.array(x)


def loads(N):
    h = 1.0 / N
    xs = np.array([j * h for j in range(N + 1)])
    out = {k: np.zeros(N - 1) for k in ("fe_exact", "fd_point", "fv_average", "fe_simpson")}
    for j in range(1, N):
        xl, xj, xr = xs[j - 1], xs[j], xs[j + 1]
        out["fe_exact"][j - 1] = (gauss(lambda x: f(x) * (x - xl) / h, xl, xj)
                                  + gauss(lambda x: f(x) * (xr - x) / h, xj, xr))
        out["fd_point"][j - 1] = h * f(xj)
        out["fv_average"][j - 1] = gauss(f, xj - h / 2, xj + h / 2)
        # Simpson on each element for f*phi_j: end values f(xj)*1 and 0, middle f(m)*1/2
        ml, mr = 0.5 * (xl + xj), 0.5 * (xj + xr)
        out["fe_simpson"][j - 1] = h / 6 * (4 * f(ml) * 0.5 + f(xj)) + h / 6 * (f(xj) + 4 * f(mr) * 0.5)
    return xs, out


def errors_between_nodes(N, nodal):
    """L2 and H1-seminorm errors of the piecewise linear function with the given interior nodal values."""
    h = 1.0 / N
    vals = np.concatenate([[0.0], nodal, [0.0]])
    e2 = 0.0
    d2 = 0.0
    for e in range(N):
        a, b = e * h, (e + 1) * h
        va, vb = vals[e], vals[e + 1]
        slope = (vb - va) / h
        e2 += gauss(lambda x: (u_exact(x) - (va + slope * (x - a))) ** 2, a, b)
        d2 += gauss(lambda x: (du_exact(x) - slope) ** 2, a, b)
    return math.sqrt(e2), math.sqrt(d2)


def energy(N, nodal):
    h = 1.0 / N
    vals = np.concatenate([[0.0], nodal, [0.0]])
    F = 0.0
    for e in range(N):
        a, b = e * h, (e + 1) * h
        va, vb = vals[e], vals[e + 1]
        slope = (vb - va) / h
        F += 0.5 * slope**2 * h - gauss(lambda x: f(x) * (va + slope * (x - a)), a, b)
    return F


def order(errs):
    return [math.log2(errs[k] / errs[k + 1]) for k in range(len(errs) - 1)]


results = {}

# Part 1
p1 = []
for N in (4, 8, 16, 64):
    A = assemble(N)
    h = 1.0 / N
    T = (np.diag([2.0] * (N - 1)) + np.diag([-1.0] * (N - 2), 1) + np.diag([-1.0] * (N - 2), -1)) / h
    lam = np.linalg.eigvalsh(A)
    p1.append({
        "N": N,
        "max_diff_to_tridiag": float(np.max(np.abs(A - T))),
        "symmetric": bool(np.array_equal(A, A.T)),
        "nonzeros": int(np.count_nonzero(A)),
        "size": N - 1,
        "lambda_min": float(lam[0]),
        "lambda_min_formula": 4 / h * math.sin(PI * h / 2) ** 2,
        "lambda_max": float(lam[-1]),
    })
results["part1"] = p1
print("Part 1")
for r in p1:
    print(r)

# Part 2 and 3
Ns = [4, 8, 16, 32, 64, 128, 256]
p2 = {k: [] for k in ("fe_exact", "fd_point", "fv_average", "fe_simpson")}
p3 = {"fe_L2": [], "fe_H1": [], "interp_L2": [], "interp_H1": []}
for N in Ns:
    xs, b = loads(N)
    ue = u_exact(xs[1:-1])
    for k, bk in b.items():
        uh = thomas(N, bk)
        p2[k].append(float(np.max(np.abs(uh - ue))))
        if k == "fe_exact":
            l2, h1 = errors_between_nodes(N, uh)
            p3["fe_L2"].append(l2)
            p3["fe_H1"].append(h1)
    l2, h1 = errors_between_nodes(N, ue)
    p3["interp_L2"].append(l2)
    p3["interp_H1"].append(h1)
results["Ns"] = Ns
results["part2"] = p2
results["part2_order"] = {k: order(v) for k, v in p2.items() if k != "fe_exact"}
results["part3"] = p3
results["part3_order"] = {k: order(v) for k, v in p3.items()}
print("Part 2 max nodal error")
for k, v in p2.items():
    print(k, ["%.3e" % e for e in v], ["%.2f" % o for o in order(v)] if k != "fe_exact" else "")
print("Part 3")
for k, v in p3.items():
    print(k, ["%.4e" % e for e in v], ["%.3f" % o for o in order(v)])

# Part 4
rng = np.random.default_rng(19)
N = 16
xs, b = loads(N)
uh = thomas(N, b["fe_exact"])
F0 = energy(N, uh)
p4 = []
for trial in range(5):
    v = rng.normal(size=N - 1)
    eps = float(rng.choice([1e-2, 1e-1, 1.0]))
    vals = np.concatenate([[0.0], v, [0.0]])
    dv2 = float(np.sum(np.diff(vals) ** 2) * N)  # int v'^2 = sum (dv/h)^2 h
    F1 = energy(N, uh + eps * v)
    p4.append({"eps": eps, "F_diff": F1 - F0, "predicted": 0.5 * eps**2 * dv2})
results["part4"] = {"N": N, "F_uh": F0, "F_exact_u": None, "trials": p4}
# energy of the exact solution: F(u) = -1/2 int u'^2
results["part4"]["F_exact_u"] = -0.5 * gauss(lambda x: du_exact(x) ** 2, 0.0, 1.0)
results["part4"]["half_H1_err_sq"] = 0.5 * results["part3"]["fe_H1"][Ns.index(N)] ** 2
print("half |u - u_h|_H1^2 =", results["part4"]["half_H1_err_sq"])
print("Part 4 F(u_h) =", F0, "F(u) =", results["part4"]["F_exact_u"])
for t in p4:
    print(t)

Path(__file__).with_name("experiment.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
