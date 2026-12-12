"""Experiments for "Numerical Analysis, Week 11": the Rayleigh quotient, Householder
reflections, QR factorization, the QR method, and least squares.

Uses numpy (matrix products, SVD, a reference solver). Writes qr.json next to this file.

A. Power method on a 5x5 symmetric matrix: the usual estimate u^T w / u^T z with a fixed u,
   against the Rayleigh quotient (Az, z)/(z, z). Rates |l2/l1| and (l2/l1)^2.
B. Householder: one reflection on a small vector, the sign choice for alpha when d is
   almost a multiple of e1, and a full Householder QR of a random 6x6 matrix.
C. QR method on a 4x4 symmetric matrix: the off-diagonal entries shrink by about
   |l_{i+1}/l_i| per step. A rotation matrix (eigenvalues +-i) where it does not converge.
D. Least squares: fitting a degree-k polynomial to points on [0, 1]. QR vs normal equations,
   compared with a solution known in advance.

Run: python scripts/posts/numerical-analysis/week-11/qr.py
"""

import json
from pathlib import Path

import numpy as np

OUT = {}


def random_orthogonal(n, seed):
    rng = np.random.default_rng(seed)
    q, r = np.linalg.qr(rng.standard_normal((n, n)))
    return q * np.sign(np.diag(r))


# ---------- A. Rayleigh quotient ----------

lam = np.array([6.0, 5.0, 2.0, 1.0, -3.0])          # l2/l1 = 5/6
Qa = random_orthogonal(5, 11)
A = Qa @ np.diag(lam) @ Qa.T
A = (A + A.T) / 2
z = np.ones(5)
u = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
plain, rayleigh, below = [], [], True
for m in range(1, 161):
    w = A @ z
    plain.append(abs((u @ w) / (u @ z) - lam[0]))
    rq = (w @ z) / (z @ z)
    rayleigh.append(abs(rq - lam[0]))
    if rq > lam[0] + 1e-13:
        below = False
    k = np.argmax(np.abs(w))
    z = w / w[k]


def rate(err, a, b):
    return (err[b - 1] / err[a - 1]) ** (1.0 / (b - a))


OUT["part_a"] = {
    "eigenvalues": lam.tolist(),
    "plain": plain,
    "rayleigh": rayleigh,
    "rate_plain_40_80": rate(plain, 40, 80),
    "rate_rayleigh_20_60": rate(rayleigh, 20, 60),
    "theory_plain": 5 / 6,
    "theory_rayleigh": (5 / 6) ** 2,
    "rayleigh_always_below": below,
    "first_below_1e-8": {
        "plain": next((i + 1 for i, e in enumerate(plain) if e < 1e-8), None),
        "rayleigh": next((i + 1 for i, e in enumerate(rayleigh) if e < 1e-8), None),
    },
}

# ---------- B. Householder ----------


def house_vector(d, good_sign=True):
    """v with (I - 2 v v^T) d = (alpha, 0, ..., 0), using the steps from the notes."""
    beta = np.linalg.norm(d)
    s = 1.0 if d[0] >= 0 else -1.0
    alpha = -s * beta if good_sign else s * beta
    v1sq = 0.5 * (1.0 - d[0] / alpha)
    v = np.zeros_like(d)
    v[0] = np.sqrt(v1sq)
    p = -alpha * v[0]
    v[1:] = d[1:] / (2.0 * p)
    return alpha, v


d = np.array([2.0, -1.0, 2.0])
alpha, v = house_vector(d)
U = np.eye(3) - 2 * np.outer(v, v)
OUT["part_b_small"] = {
    "d": d.tolist(), "alpha": alpha, "v": v.tolist(), "U": U.tolist(), "Ud": (U @ d).tolist(),
    "U_sym": float(np.abs(U - U.T).max()), "UU_minus_I": float(np.abs(U @ U - np.eye(3)).max()),
}

signs = []
for eps in [1e-2, 1e-4, 1e-6, 1e-8]:
    d = np.array([1.0, eps, eps])
    row = {"eps": eps}
    for name, good in [("good", True), ("bad", False)]:
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha, v = house_vector(d, good)
        Ud = d - 2 * v * (v @ d)
        bad_v = not np.all(np.isfinite(v))
        # if 1 - d1/alpha rounds to 0, then p = 0 and v_j = d_j / (2p) divides by zero
        row[name] = None if bad_v else {"v_norm_minus_1": float(abs(np.linalg.norm(v) - 1.0)),
                                        "below_diag": float(np.abs(Ud[1:]).max())}
    signs.append(row)
OUT["part_b_sign"] = signs


def householder_qr(A):
    A = A.astype(float).copy()
    n = A.shape[0]
    Q = np.eye(n)
    for r in range(A.shape[1] if A.shape[1] < n else n - 1):
        d = A[r:, r]
        if np.linalg.norm(d[1:]) == 0:
            continue
        _, v = house_vector(d)
        w = np.zeros(n)
        w[r:] = v
        P = np.eye(n) - 2 * np.outer(w, w)
        A = P @ A
        Q = Q @ P
    return Q, A


rng = np.random.default_rng(7)
M = rng.standard_normal((6, 6))
Q, R = householder_qr(M)
D = np.diag(np.sign(np.diag(R)))
Q2, R2 = np.linalg.qr(M)
D2 = np.diag(np.sign(np.diag(R2)))
OUT["part_b_qr"] = {
    "orth": float(np.abs(Q.T @ Q - np.eye(6)).max()),
    "resid": float(np.abs(Q @ R - M).max()),
    "below": float(np.abs(np.tril(R, -1)).max()),
    "diag_R": np.diag(R).tolist(),
    "diag_R_numpy": np.diag(R2).tolist(),
    "match_after_signs_Q": float(np.abs(Q @ D - Q2 @ D2).max()),
    "match_after_signs_R": float(np.abs(D @ R - D2 @ R2).max()),
}

# ---------- C. QR method ----------

lamc = np.array([8.0, 4.0, 3.0, 1.0])
Qc = random_orthogonal(4, 3)
C = Qc @ np.diag(lamc) @ Qc.T
C = (C + C.T) / 2
Ak = C.copy()
history = []
for m in range(1, 41):
    q, r = np.linalg.qr(Ak)
    Ak = r @ q
    history.append({"m": m, "diag": np.diag(Ak).tolist(),
                    "sub": [float(abs(Ak[i + 1, i])) for i in range(3)]})


def sub_rate(i, a, b):
    return (history[b - 1]["sub"][i] / history[a - 1]["sub"][i]) ** (1.0 / (b - a))


OUT["part_c"] = {
    "eigenvalues": lamc.tolist(),
    "history": history,
    "rates_10_20": [sub_rate(i, 10, 20) for i in range(3)],
    "theory": [lamc[i + 1] / lamc[i] for i in range(3)],
    "eig_err_m40": float(np.abs(np.sort(np.diag(Ak))[::-1] - lamc).max()),
}
Rot = np.array([[0.0, 1.0], [-1.0, 0.0]])
Ak = Rot.copy()
seq = []
for m in range(4):
    q, r = np.linalg.qr(Ak)
    Ak = r @ q
    seq.append(np.round(Ak, 12).tolist())
OUT["part_c_rotation"] = seq

# ---------- D. Least squares ----------

ls = []
x_pts = np.linspace(0, 1, 40)
for deg in [3, 6, 9, 12, 15]:
    V = np.vander(x_pts, deg + 1, increasing=True)
    c_true = np.ones(deg + 1)
    # data that the polynomial fits exactly, so c_true is the least squares solution
    b = V @ c_true
    # QR: R c = Q^T b
    Qh, Rh = householder_qr(V)
    n = deg + 1
    c_qr = np.linalg.solve(np.triu(Rh[:n, :n]), (Qh.T @ b)[:n])
    # normal equations
    c_ne = np.linalg.solve(V.T @ V, V.T @ b)
    # generalized inverse from the SVD
    c_pinv = np.linalg.pinv(V) @ b
    s = np.linalg.svd(V, compute_uv=False)
    ls.append({
        "degree": deg,
        "cond_A": float(s[0] / s[-1]),
        "cond_AtA": float(np.linalg.cond(V.T @ V)),
        "err_qr": float(np.linalg.norm(c_qr - c_true) / np.linalg.norm(c_true)),
        "err_pinv": float(np.linalg.norm(c_pinv - c_true) / np.linalg.norm(c_true)),
        "err_normal": float(np.linalg.norm(c_ne - c_true) / np.linalg.norm(c_true)),
    })
OUT["part_d"] = ls

Path(__file__).with_name("qr.json").write_text(json.dumps(OUT, indent=1), encoding="utf-8")

if __name__ == "__main__":
    a = OUT["part_a"]
    print("A rates", a["rate_plain_40_80"], a["rate_rayleigh_20_60"], "below", a["rayleigh_always_below"], a["first_below_1e-8"])
    print("A sample", [(m, f"{a['plain'][m-1]:.3e}", f"{a['rayleigh'][m-1]:.3e}") for m in (1, 5, 10, 20, 40, 60, 80, 100, 120, 140, 160)])
    print("B small", json.dumps(OUT["part_b_small"]))
    print("B sign", json.dumps(OUT["part_b_sign"]))
    print("B qr", json.dumps(OUT["part_b_qr"]))
    c = OUT["part_c"]
    print("C rates", c["rates_10_20"], c["theory"], c["eig_err_m40"])
    for h in c["history"][:3] + [c["history"][9], c["history"][19], c["history"][39]]:
        print("  ", h["m"], [round(x, 6) for x in h["diag"]], [f"{s:.2e}" for s in h["sub"]])
    print("C rot", OUT["part_c_rotation"])
    for row in OUT["part_d"]:
        print("D", row)
