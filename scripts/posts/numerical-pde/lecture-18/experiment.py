"""Experiment for the Lecture 18 post: finite volumes for -u'' = f and -Δu = f (two-point flux).

Part 1 uses the standard library only. Part 2 uses numpy (sparse matrix-vector products and a
conjugate gradient solve on meshes with up to 8192 cells). Writes experiment.json next to this file.

Part 1  1D, -u'' = f on (0, 1), u(0) = u(1) = 0, N equal cells, unknowns at cell centers.
        The matrix is the same for both versions. Only the right side differs:
        point value f(x_i) (finite differences) or cell average (finite volumes).
        (a) f = 1 on (0, 1/3), 0 after (a jump inside a cell)  (b) f = pi^2 sin(pi x) (smooth).
Part 2  2D, -Δu = f on a rhombus with angles 60 and 120 degrees, u = 0 on the boundary.
        Exact u = c * y (sqrt3/2 - y)(sqrt3 x - y)(sqrt3 - sqrt3 x + y), scaled so max u = 1.
        Triangle mesh: the 60-degree lattice with interior nodes moved at random by up to 10% of h
        (fixed seed). Two-point flux scheme with cell centers at the circumcenter (orthogonal mesh)
        or at the centroid (same formula, orthogonality broken). Error at the centers,
        global balance (sum of boundary fluxes vs integral of f), discrete energy identity.

Run: python scripts/posts/numerical-pde/lecture-18/experiment.py
"""

import json
import math
import random
from pathlib import Path

import numpy as np

# ---------------- Part 1: 1D ----------------


def thomas(a, b, c, d):
    """Solve a tridiagonal system: a = sub, b = main, c = super diagonal."""
    n = len(b)
    cp, dp = [0.0] * n, [0.0] * n
    cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve_1d(N, rhs):
    """Cell-centered two-point flux for -u'' = f, u = 0 at both ends.
    Interior faces: flux -(u_{i+1} - u_i)/h. Boundary faces: distance h/2 to the wall."""
    h = 1.0 / N
    a, b, c = [0.0] * N, [0.0] * N, [0.0] * N
    for i in range(N):
        left = 2.0 if i == 0 else 1.0     # coefficient |sigma| / d = 1/(h/2) or 1/h, times h
        right = 2.0 if i == N - 1 else 1.0
        b[i] = (left + right) / h**2
        if i > 0:
            a[i] = -1.0 / h**2
        if i < N - 1:
            c[i] = -1.0 / h**2
    return thomas(a, b, c, rhs)


A_JUMP = 1.0 / 3.0


def jump_f(x):
    return 1.0 if x < A_JUMP else 0.0


def jump_avg(lo, hi):
    return max(0.0, min(hi, A_JUMP) - lo) / (hi - lo)


def jump_u(x):
    a = A_JUMP
    c2 = a * a / 2
    return -x * x / 2 + (a - c2) * x if x <= a else c2 * (1 - x)


def smooth_f(x):
    return math.pi**2 * math.sin(math.pi * x)


def smooth_avg(lo, hi):
    return math.pi * (math.cos(math.pi * lo) - math.cos(math.pi * hi)) / (hi - lo)


def smooth_u(x):
    return math.sin(math.pi * x)


def part1():
    out = {}
    for name, f, avg, u, total in (("jump", jump_f, jump_avg, jump_u, A_JUMP),
                                   ("smooth", smooth_f, smooth_avg, smooth_u, 2 * math.pi)):
        rows = []
        for N in (10, 20, 40, 80, 160, 320, 640):
            h = 1.0 / N
            xs = [(i + 0.5) * h for i in range(N)]
            res = {"N": N}
            for kind, rhs in (("point", [f(x) for x in xs]),
                              ("average", [avg(i * h, (i + 1) * h) for i in range(N)])):
                U = solve_1d(N, rhs)
                err = max(abs(U[i] - u(xs[i])) for i in range(N))
                # total source in the discrete problem, and total flux out through the two walls
                source = sum(h * r for r in rhs)
                outflow = U[0] / (h / 2) + U[-1] / (h / 2)
                res[kind] = {"max_err": err, "source": source, "outflow": outflow}
            rows.append(res)
        for k in range(1, len(rows)):
            for kind in ("point", "average"):
                e0, e1 = rows[k - 1][kind]["max_err"], rows[k][kind]["max_err"]
                rows[k][kind]["order"] = math.log2(e0 / e1)
        out[name] = {"rows": rows, "exact_total": total}
    return out


# ---------------- Part 2: 2D on triangles ----------------

S3 = math.sqrt(3.0)
LINES = [(0.0, 1.0, 0.0), (0.0, -1.0, S3 / 2), (S3, -1.0, 0.0), (-S3, 1.0, S3)]  # a x + b y + c >= 0 inside


def raw_u(x, y):
    p = 1.0
    for a, b, c in LINES:
        p = p * (a * x + b * y + c)
    return p


def raw_lap(x, y):
    """Laplacian of a product of four linear factors: sum over i != j of (grad L_i . grad L_j) prod of the rest."""
    vals = [a * x + b * y + c for a, b, c in LINES]
    s = 0.0
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            g = LINES[i][0] * LINES[j][0] + LINES[i][1] * LINES[j][1]
            rest = 1.0
            for k in range(4):
                if k != i and k != j:
                    rest = rest * vals[k]
            s = s + g * rest
    return s


def find_scale():
    best = 0.0
    m = 600
    for i in range(m + 1):
        for j in range(m + 1):
            x, y = i / m + 0.5 * j / m, (S3 / 2) * j / m
            best = max(best, raw_u(x, y))
    return 1.0 / best


SCALE = find_scale()


def exact_u(x, y):
    return SCALE * raw_u(x, y)


def f_rhs(x, y):
    return -SCALE * raw_lap(x, y)


def build_mesh(n, delta=0.10, seed=18):
    h = 1.0 / n
    rng = random.Random(seed * 1000 + n)
    P = np.zeros(((n + 1) * (n + 1), 2))
    idx = lambda i, j: j * (n + 1) + i
    for j in range(n + 1):
        for i in range(n + 1):
            x, y = i * h + 0.5 * j * h, (S3 / 2) * j * h
            if 0 < i < n and 0 < j < n:
                r, t = delta * h * math.sqrt(rng.random()), 2 * math.pi * rng.random()
                x, y = x + r * math.cos(t), y + r * math.sin(t)
            P[idx(i, j)] = (x, y)
    tris = []
    for j in range(n):
        for i in range(n):
            tris.append((idx(i, j), idx(i + 1, j), idx(i, j + 1)))
            tris.append((idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)))
    return P, np.array(tris)


def circumcenter(a, b, c):
    d = 2 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
    ux = ((a @ a) * (b[1] - c[1]) + (b @ b) * (c[1] - a[1]) + (c @ c) * (a[1] - b[1])) / d
    uy = ((a @ a) * (c[0] - b[0]) + (b @ b) * (a[0] - c[0]) + (c @ c) * (b[0] - a[0])) / d
    return np.array([ux, uy])


def cg(matvec, b, tol=1e-14, maxit=100000):
    x = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rr = r @ r
    nb = math.sqrt(b @ b)
    for it in range(maxit):
        Ap = matvec(p)
        alpha = rr / (p @ Ap)
        x += alpha * p
        r -= alpha * Ap
        rr_new = r @ r
        if math.sqrt(rr_new) < tol * nb:
            return x, it + 1
        p = r + (rr_new / rr) * p
        rr = rr_new
    return x, maxit


def tpfa(n, center):
    P, T = build_mesh(n)
    nt = len(T)
    # geometry
    area = np.zeros(nt)
    max_angle = 0.0
    X = np.zeros((nt, 2))
    for k, (i, j, l) in enumerate(T):
        a, b, c = P[i], P[j], P[l]
        area[k] = 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
        for p, q, r in ((a, b, c), (b, c, a), (c, a, b)):
            u, v = q - p, r - p
            max_angle = max(max_angle, math.degrees(math.acos(u @ v / math.sqrt((u @ u) * (v @ v)))))
        X[k] = circumcenter(a, b, c) if center == "circumcenter" else (a + b + c) / 3
    # cell averages of f: edge-midpoint rule, exact for quadratics (f has degree 2 here)
    fK = np.zeros(nt)
    for k, (i, j, l) in enumerate(T):
        mids = [(P[i] + P[j]) / 2, (P[j] + P[l]) / 2, (P[l] + P[i]) / 2]
        fK[k] = sum(f_rhs(*m) for m in mids) / 3
    # edges
    owner = {}
    for k, tri in enumerate(T):
        for e in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault(tuple(sorted(e)), []).append(k)
    IK, IL, TI, BK, TB = [], [], [], [], []
    worst_tilt = 0.0
    for (i, j), ks in owner.items():
        e = P[j] - P[i]
        length = math.sqrt(e @ e)
        if len(ks) == 2:
            K, L = ks
            dvec = X[L] - X[K]
            d = math.sqrt(dvec @ dvec)
            worst_tilt = max(worst_tilt, abs(90 - math.degrees(math.acos(abs(dvec @ e) / (d * length)))))
            IK.append(K)
            IL.append(L)
            TI.append(length / d)
        else:
            K = ks[0]
            nrm = np.array([e[1], -e[0]]) / length
            dK = abs((X[K] - P[i]) @ nrm)  # distance from the center to the boundary edge
            BK.append(K)
            TB.append(length / dK)
    IK, IL, TI = np.array(IK), np.array(IL), np.array(TI)
    BK, TB = np.array(BK), np.array(TB)
    diag = np.zeros(nt)
    np.add.at(diag, IK, TI)
    np.add.at(diag, IL, TI)
    np.add.at(diag, BK, TB)

    def matvec(v):
        out = diag * v
        np.add.at(out, IK, -TI * v[IL])
        np.add.at(out, IL, -TI * v[IK])
        return out

    rhs = area * fK
    u, iters = cg(matvec, rhs)
    ue = np.array([exact_u(*x) for x in X])
    err = u - ue
    outflow = float(np.sum(TB * u[BK]))  # sum of F_{K,sigma} over boundary edges
    energy = float(np.sum(TI * (u[IL] - u[IK]) ** 2) + np.sum(TB * u[BK] ** 2))
    return {
        "n": n, "cells": int(nt), "max_angle_deg": max_angle, "worst_tilt_deg": worst_tilt,
        "max_err": float(np.max(np.abs(err))), "l2_err": float(math.sqrt(np.sum(area * err**2))),
        "max_u": float(np.max(u)), "cg_iters": iters,
        "source": float(np.sum(rhs)), "outflow": outflow,
        "energy": energy, "u_dot_f": float(u @ rhs),
    }


def part2():
    out = {}
    for center in ("circumcenter", "centroid"):
        rows = [tpfa(n, center) for n in (8, 16, 32, 64)]
        for k in range(1, len(rows)):
            rows[k]["order_max"] = math.log2(rows[k - 1]["max_err"] / rows[k]["max_err"])
            rows[k]["order_l2"] = math.log2(rows[k - 1]["l2_err"] / rows[k]["l2_err"])
        out[center] = rows
    return out


if __name__ == "__main__":
    data = {"part1": part1(), "part2": part2(), "scale": SCALE}
    Path(__file__).with_name("experiment.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
    for name, d in data["part1"].items():
        print("part1", name, "exact total", d["exact_total"])
        for r in d["rows"]:
            print(f"  N={r['N']:4d}", *(f"{k}: err {r[k]['max_err']:.3e} ord {r[k].get('order', 0):.2f} src {r[k]['source']:.6f} out {r[k]['outflow']:.6f}" for k in ("point", "average")))
    for c, rows in data["part2"].items():
        print("part2", c)
        for r in rows:
            print("  ", {k: (round(v, 6) if isinstance(v, float) and abs(v) > 1e-3 else v) for k, v in r.items()})
