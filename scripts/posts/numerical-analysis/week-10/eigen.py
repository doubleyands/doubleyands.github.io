"""Experiments for "Numerical Analysis, Week 10": the end of CG, Gerschgorin discs,
eigenvalue perturbation, and the power method.

Uses numpy (eigenvalues of nonsymmetric matrices, matrix products). Writes eigen.json next to this file.

A. CG against its convergence bound 2((1 - sqrt c)/(1 + sqrt c))^k, c = 1/cond, for three spectra,
   and CG with a diagonal (Jacobi) preconditioner on a badly scaled matrix.
B. Gerschgorin discs (rows and columns) for a 4x4 nonsymmetric matrix, and the true eigenvalues.
C. Perturbation: symmetric vs nonsymmetric matrices with the same eigenvalues, random E with
   ||E||_2 = 1e-6; the residual bound for symmetric matrices and a nonsymmetric case where it fails;
   unitary vs general similarity.
D. Power method on a 4x4 symmetric matrix: rate |l2/l1|, translation b* = (l2 + ln)/2,
   Aitken extrapolation, inverse power method, and the sign of beta_m.

Run: python scripts/posts/numerical-analysis/week-10/eigen.py
"""

import json
import math
from pathlib import Path

import numpy as np

OUT = {}


def householder(n, v):
    v = np.array(v, dtype=float)
    v = v / np.linalg.norm(v)
    return np.eye(n) - 2.0 * np.outer(v, v)


# ---------- A. CG ----------

def cg(A, b, tol, maxit, apply_pre=None):
    """Plain CG with r = b - Ax (Week 8 form). Returns iterates. apply_pre(r) = M^{-1} r for PCG."""
    x = np.zeros_like(b)
    r = b - A @ x
    z = r if apply_pre is None else apply_pre(r)
    d = z.copy()
    xs = [x.copy()]
    rz = r @ z
    for _ in range(maxit):
        Ad = A @ d
        alpha = rz / (d @ Ad)
        x = x + alpha * d
        r = r - alpha * Ad
        xs.append(x.copy())
        if np.linalg.norm(r) <= tol * np.linalg.norm(b):
            break
        z = r if apply_pre is None else apply_pre(r)
        rz_new = r @ z
        d = z + (rz_new / rz) * d
        rz = rz_new
    return xs


def a_norm(A, v):
    return math.sqrt(v @ (A @ v))


def part_a():
    n = 200
    rng = np.random.default_rng(10)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    xstar = rng.standard_normal(n)
    spectra = {
        "even_1_to_100": np.linspace(1, 100, n),
        "even_1_to_1e4": np.linspace(1, 1e4, n),
        "cluster_plus_5_outliers": np.concatenate([np.linspace(1, 2, n - 5), [1e2, 3e2, 1e3, 3e3, 1e4]]),
    }
    res = {}
    for name, lam in spectra.items():
        A = (Q * lam) @ Q.T
        A = 0.5 * (A + A.T)
        b = A @ xstar
        xs = cg(A, b, 1e-13, 2000)
        e0 = a_norm(A, xstar)
        errs = [a_norm(A, xstar - x) / e0 for x in xs]
        cond = lam.max() / lam.min()
        q = (math.sqrt(cond) - 1) / (math.sqrt(cond) + 1)
        k_actual = next(k for k, e in enumerate(errs) if e <= 1e-6)
        k_bound = math.ceil(math.log(1e-6 / 2) / math.log(q))
        res[name] = {
            "cond": cond, "q": q, "steps_to_1e-6_actual": k_actual, "steps_to_1e-6_bound": k_bound,
            "errors": errs, "bound": [min(1.0, 2 * q**k) for k in range(len(errs))],
        }
        print(f"A {name}: cond {cond:.4g}, q {q:.4f}, steps actual {k_actual}, bound {k_bound}")

    # Jacobi preconditioner on a badly scaled matrix A = S M S
    M = 4 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    s = 10.0 ** np.linspace(0, 3, n)
    rng.shuffle(s)
    A = (s[:, None] * M) * s[None, :]
    b = A @ xstar
    condA = np.linalg.cond(A)
    qd = np.sqrt(np.diag(A))
    At = A / qd[:, None] / qd[None, :]
    condAt = np.linalg.cond(At)
    plain = cg(A, b, 1e-10, 5000)
    pre = cg(A, b, 1e-10, 5000, apply_pre=lambda r: r / np.diag(A))
    err_plain = np.linalg.norm(plain[-1] - xstar) / np.linalg.norm(xstar)
    err_pre = np.linalg.norm(pre[-1] - xstar) / np.linalg.norm(xstar)
    res["jacobi"] = {"cond_A": condA, "cond_Atilde": condAt, "steps_plain": len(plain) - 1,
                     "steps_pre": len(pre) - 1, "err_plain": err_plain, "err_pre": err_pre}
    print(f"A jacobi: cond A {condA:.3e}, cond Atilde {condAt:.3f}, CG {len(plain)-1} steps (err {err_plain:.1e}), PCG {len(pre)-1} (err {err_pre:.1e})")
    OUT["part_a"] = res


# ---------- B. Gerschgorin ----------

def part_b():
    A = np.array([[6.0, 1.0, -0.5, 0.0],
                  [0.5, 2.0, 1.0, 0.3],
                  [0.0, 1.2, -1.0, 0.4],
                  [0.2, 0.0, 0.3, -6.0]])
    rows = [(A[i, i], float(np.sum(np.abs(A[i])) - abs(A[i, i]))) for i in range(4)]
    cols = [(A[j, j], float(np.sum(np.abs(A[:, j])) - abs(A[j, j]))) for j in range(4)]
    ev = np.linalg.eigvals(A)
    ev = sorted(ev, key=lambda z: -z.real)
    print("B rows", rows)
    print("B cols", cols)
    print("B eig", [f"{z.real:.4f}{z.imag:+.4f}i" for z in ev])
    for z in ev:
        inr = [i for i, (c, r) in enumerate(rows) if abs(z - c) <= r + 1e-12]
        inc = [i for i, (c, r) in enumerate(cols) if abs(z - c) <= r + 1e-12]
        print(f"   {z.real:.4f}: in row discs {[i+1 for i in inr]}, column discs {[i+1 for i in inc]}")
    OUT["part_b"] = {"A": A.tolist(), "rows": rows, "cols": cols,
                     "eig": [[float(z.real), float(z.imag)] for z in ev]}


# ---------- C. Perturbation ----------

def part_c():
    rng = np.random.default_rng(3)
    lam = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    n = 5
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    S = (Q * lam) @ Q.T
    S = 0.5 * (S + S.T)
    # nonsymmetric with the same eigenvalues: P with nearly parallel columns
    P = np.eye(n) + 0.0
    for j in range(1, n):
        P[:, j] = P[:, 0] + 0.02 * Q[:, j]
    P = P / np.linalg.norm(P, axis=0)
    N = P @ np.diag(lam) @ np.linalg.inv(P)
    kP = np.linalg.cond(P)
    eps = 1e-6
    worst_s, worst_n, wh_ratio = 0.0, 0.0, 0.0
    for _ in range(2000):
        E = rng.standard_normal((n, n))
        Es = 0.5 * (E + E.T)
        Es *= eps / np.linalg.norm(Es, 2)
        E *= eps / np.linalg.norm(E, 2)
        es = np.sort(np.linalg.eigvalsh(S + Es))
        worst_s = max(worst_s, np.max(np.abs(es - lam)))
        wh_ratio = max(wh_ratio, np.linalg.norm(es - lam) / np.linalg.norm(Es, "fro"))
        en = np.linalg.eigvals(N + E)
        shift = max(min(abs(z - l) for l in lam) for z in en)
        worst_n = max(worst_n, shift)
    # s_k for N
    W = np.linalg.inv(P).conj().T
    s_k = 1.0 / np.linalg.norm(W, axis=0)
    print(f"C sym: max shift {worst_s:.3e} (||E|| = {eps}), WH ratio max {wh_ratio:.3f}")
    print(f"C nonsym: cond(P) {kP:.3e}, max shift {worst_n:.3e}, bound {kP*eps:.3e}, s_k {s_k}")

    # residual bound (symmetric)
    v = Q[:, 2]  # true eigenvector for lambda = 3
    x = v + 0.05 * rng.standard_normal(n)
    lam_try = [2.9, x @ S @ x / (x @ x)]
    rb = []
    for lt in lam_try:
        eta = S @ x - lt * x
        bound = np.linalg.norm(eta) / np.linalg.norm(x)
        dist = min(abs(lt - l) for l in lam)
        rb.append({"lambda": lt, "bound": bound, "dist": dist})
        print(f"C residual: lambda {lt:.5f}, bound {bound:.4e}, true distance {dist:.4e}")
    # nonsymmetric failure: [[1, M],[0, 1]]
    Mbig, delta = 1e4, 1e-2
    J = np.array([[1.0, Mbig], [0.0, 1.0]])
    x2 = np.array([1.0, delta / Mbig])
    eta2 = J @ x2 - (1 + delta) * x2
    nb = np.linalg.norm(eta2) / np.linalg.norm(x2)
    print(f"C nonsym residual: bound {nb:.3e}, true distance {delta}")

    # unitary vs general similarity
    U, _ = np.linalg.qr(rng.standard_normal((n, n)))
    G = np.eye(n) + np.triu(rng.standard_normal((n, n)) * 3, 1)
    sim = {}
    for name, T, Ti in [("unitary", U, U.T), ("general", G, np.linalg.inv(G))]:
        B = Ti @ S @ T
        eB = np.sort(np.linalg.eigvals(B).real)
        sim[name] = {"cond2": float(np.linalg.cond(B)), "eig_diff": float(np.max(np.abs(eB - lam)))}
        print(f"C {name} similarity: cond2 {np.linalg.cond(B):.4g}, eig diff {np.max(np.abs(eB-lam)):.1e}")
    print(f"C cond2(S) = {np.linalg.cond(S):.4g}")
    OUT["part_c"] = {"sym_max_shift": worst_s, "wh_ratio_max": wh_ratio, "cond_P": kP,
                     "nonsym_max_shift": worst_n, "s_k": s_k.tolist(), "residual": rb,
                     "nonsym_residual_bound": nb, "nonsym_distance": delta, "similarity": sim,
                     "cond_S": float(np.linalg.cond(S))}


# ---------- D. Power method ----------

def power(A, z0, steps, u):
    z = np.array(z0, dtype=float)
    lams, zs = [], [z.copy()]
    for _ in range(steps):
        w = A @ z
        j = int(np.argmax(np.abs(w)))
        beta = w[j]
        lams.append(float(u @ w / (u @ z)))
        z = w / beta
        zs.append(z.copy())
    return lams, zs


def aitken(seq):
    out = []
    for m in range(2, len(seq)):
        d1, d0 = seq[m] - seq[m - 1], seq[m - 1] - seq[m - 2]
        out.append(seq[m] - d1 * d1 / (d1 - d0) if d1 != d0 else seq[m])
    return out


def part_d():
    lam = np.array([10.0, 8.0, 2.0, 0.5])
    H = householder(4, [1, -2, 1, 3])
    A = H @ np.diag(lam) @ H
    x1 = H[:, 0] / np.max(np.abs(H[:, 0]))
    z0 = [1.0, 1.0, 1.0, 1.0]
    u = np.array([1.0, 1.0, 1.0, 1.0])
    steps = 150
    lams, zs = power(A, z0, steps, u)
    err = [abs(l - 10) for l in lams]
    rates = [err[m] / err[m - 1] for m in range(1, steps) if err[m - 1] > 1e-13]
    # translation
    bstar = 0.5 * (8 + 0.5)
    lt, _ = power(A - bstar * np.eye(4), z0, steps, u)
    err_t = [abs(l + bstar - 10) for l in lt]
    # Aitken on the plain sequence
    ait = aitken(lams)
    err_a = [abs(l - 10) for l in ait]
    # eigenvector error
    zerr = [min(np.max(np.abs(z - x1)), np.max(np.abs(z + x1))) for z in zs]

    def first_below(e, tol, offset=1):
        for m, v in enumerate(e):
            if v < tol:
                return m + offset
        return None

    print(f"D A eigen {np.linalg.eigvalsh(A)}")
    for m in [1, 2, 5, 10, 20, 30, 40]:
        print(f"D m={m}: plain {lams[m-1]:.10f} err {err[m-1]:.3e}, shifted err {err_t[m-1]:.3e}, "
              + (f"aitken err {err_a[m-3]:.3e}" if m >= 3 else ""), f"z err {zerr[m]:.3e}")
    obs = lambda e, a, b: (e[b - 1] / e[a - 1]) ** (1 / (b - a))
    r_plain = obs(err, 20, 40)
    r_shift = obs(err_t, 10, 30)
    r_ait = (err_a[30 - 3] / err_a[10 - 3]) ** (1 / 20)
    r_z = (zerr[40] / zerr[20]) ** (1 / 20)
    print(f"D observed rates: plain {r_plain:.4f} (theory 0.8), shifted {r_shift:.4f} (theory {3.75/5.75:.4f}), "
          f"aitken {r_ait:.4f} (theory 0.64), z {r_z:.4f}")
    tol = 1e-10
    n_plain, n_shift, n_ait = first_below(err, tol), first_below(err_t, tol), first_below(err_a, tol, 3)
    print(f"D steps to 1e-10: plain {n_plain}, shifted {n_shift}, aitken {n_ait}")

    # inverse power method via LU-like solve (numpy solve on a fixed matrix)
    li, _ = power(np.linalg.inv(A), z0, 30, u)  # small 4x4: inverse is fine here
    inv_est = [1 / l for l in li]
    print(f"D inverse power: 1/lambda after 5, 10, 20 steps {inv_est[4]:.8f} {inv_est[9]:.10f} {inv_est[19]:.12f}")
    # sign of beta: dominant eigenvalue negative
    An = H @ np.diag([-10.0, 8.0, 2.0, 0.5]) @ H
    _, zs_signed = power(An, z0, 41, u)
    z = np.array(z0)
    zs_abs = [z.copy()]
    for _ in range(41):
        w = An @ z
        z = w / np.max(np.abs(w))
        zs_abs.append(z.copy())
    d_signed = np.max(np.abs(zs_signed[41] - zs_signed[40]))
    d_abs = np.max(np.abs(zs_abs[41] - zs_abs[40]))
    print(f"D negative l1: change z40->z41 signed beta {d_signed:.2e}, |beta| {d_abs:.3f}")

    OUT["part_d"] = {
        "eigs": lam.tolist(), "bstar": bstar, "plain": err, "shifted": err_t, "aitken": err_a,
        "lams_first": lams[:6], "rates": {"plain": r_plain, "shifted": r_shift, "aitken": r_ait, "z": r_z},
        "steps_1e-10": {"plain": n_plain, "shifted": n_shift, "aitken": n_ait},
        "inverse": inv_est[:20], "signed_change": d_signed, "abs_change": d_abs,
    }


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    Path(__file__).with_name("eigen.json").write_text(json.dumps(OUT, indent=1), encoding="utf-8")
