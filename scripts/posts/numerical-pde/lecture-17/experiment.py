"""Experiment for the Lecture 17 post: Burgers' equation and a Fourier view of numerical diffusion.

Standard library only. Writes experiment.json next to this file.

Part 1  Shock 1.5 -> 0 (and 1.5 -> 0.5): conservative upwind vs a non-conservative upwind for
        u_t + u u_x = 0. Rankine-Hugoniot speed (u_- + u_+)/2.
Part 2  Rarefaction 0.5 -> 1.5: the fan u = (x - x0)/t. L1 error under refinement.
Part 3  Transonic jump -1 -> 1: Godunov flux (opens the fan) vs a flux that only uses the
        Rankine-Hugoniot speed (keeps a stationary jump that breaks the entropy condition).
Part 4  Smooth periodic data u0 = 1 + 0.5 sin(2 pi x): breaking time 1/pi. Largest slope and
        largest jump between neighbor cells before and after the break.
Part 5  Upwind for q_t + q_x = 0 on a periodic grid: measured decay of single Fourier modes vs
        |g|^n and vs exp(-D w^2 t) with D = dx (1 - nu) / 2.

Run: python scripts/posts/numerical-pde/lecture-17/experiment.py
"""

import cmath
import json
import math
from pathlib import Path


def f(u):
    return 0.5 * u * u


def godunov_flux(ul, ur):
    if ul <= ur:  # rarefaction or constant
        if ul > 0:
            return f(ul)
        if ur < 0:
            return f(ur)
        return 0.0
    s = 0.5 * (ul + ur)  # shock
    return f(ul) if s > 0 else f(ur)


def rh_only_flux(ul, ur):
    """Upwind by the sign of the Rankine-Hugoniot speed. No entropy fix."""
    s = 0.5 * (ul + ur)
    return f(ul) if s >= 0 else f(ur)


def step_conservative(q, lam, flux):
    n = len(q)
    ext = [q[0]] + q + [q[-1]]  # copy the end values (outflow)
    F = [flux(ext[i], ext[i + 1]) for i in range(n + 1)]
    return [q[i] - lam * (F[i + 1] - F[i]) for i in range(n)]


def step_nonconservative(q, lam):
    """u_t + u u_x = 0 with a backward difference (all u >= 0 here)."""
    ext = [q[0]] + q
    return [q[i] - lam * q[i] * (q[i] - ext[i]) for i in range(len(q))]


def run_riemann(ul, ur, x0, N, T, cfl, kind):
    dx = 1.0 / N
    xs = [(i + 0.5) * dx for i in range(N)]
    q = [ul if x < x0 else ur for x in xs]
    smax = max(abs(ul), abs(ur))
    nsteps = math.ceil(T * smax / (cfl * dx))
    dt = T / nsteps
    lam = dt / dx
    for _ in range(nsteps):
        if kind == "cons":
            q = step_conservative(q, lam, godunov_flux)
        elif kind == "rh":
            q = step_conservative(q, lam, rh_only_flux)
        else:
            q = step_nonconservative(q, lam)
    return xs, q, dx


def cell_avg(func, a, b, m=40):
    h = (b - a) / m
    return sum(func(a + (k + 0.5) * h) for k in range(m)) / m


def exact_riemann(ul, ur, x0, t):
    if ul > ur:
        s = 0.5 * (ul + ur)
        return lambda x: ul if x < x0 + s * t else ur
    def u(x):
        xi = (x - x0) / t
        if xi <= ul:
            return ul
        if xi >= ur:
            return ur
        return xi
    return u


def jump_position(xs, q, level):
    for i in range(len(q) - 1):
        if (q[i] - level) * (q[i + 1] - level) <= 0 and q[i] != q[i + 1]:
            return xs[i] + (level - q[i]) / (q[i + 1] - q[i]) * (xs[i + 1] - xs[i])
    return None


def l1_error(xs, q, dx, ex):
    return sum(abs(q[i] - cell_avg(ex, xs[i] - dx / 2, xs[i] + dx / 2)) for i in range(len(q))) * dx


out = {}
GRIDS = [100, 200, 400, 800, 1600]
CFL = 0.5

# ---------------- Part 1: shocks ----------------
part1 = {}
for ul, ur, T in [(1.5, 0.0, 0.6), (1.5, 0.5, 0.6)]:
    key = f"{ul:g}->{ur:g}"
    x0 = 0.2
    ex = exact_riemann(ul, ur, x0, T)
    s = 0.5 * (ul + ur)
    level = 0.5 * (ul + ur)
    rows = []
    for N in GRIDS:
        r = {"N": N}
        for kind in ("cons", "noncons"):
            xs, q, dx = run_riemann(ul, ur, x0, N, T, CFL, kind)
            pos = jump_position(xs, q, level)
            mass = sum(q) * dx
            r[kind] = {"pos": pos, "speed": (pos - x0) / T if pos is not None else None,
                       "l1": l1_error(xs, q, dx, ex), "mass": mass}
        rows.append(r)
    # mass: exact amount in [0,1] at time T = initial + (flux in - flux out) * T
    mass0 = ul * x0 + ur * (1 - x0)
    exact_mass = mass0 + (f(ul) - f(ur)) * T
    part1[key] = {"T": T, "rh_speed": s, "exact_pos": x0 + s * T, "exact_mass": exact_mass, "rows": rows}
    if key == "1.5->0":
        xs, qc, dx = run_riemann(ul, ur, x0, 200, T, CFL, "cons")
        _, qn, _ = run_riemann(ul, ur, x0, 200, T, CFL, "noncons")
        part1["profile"] = {"x": xs, "cons": qc, "noncons": qn,
                            "exact": [cell_avg(ex, x - dx / 2, x + dx / 2) for x in xs]}
out["part1"] = part1

# ---------------- Part 2: rarefaction 0 -> 1 ----------------
rows = []
ex = exact_riemann(0.5, 1.5, 0.2, 0.4)
for N in GRIDS:
    xs, q, dx = run_riemann(0.5, 1.5, 0.2, N, 0.4, CFL, "cons")
    rows.append({"N": N, "l1": l1_error(xs, q, dx, ex), "maxerr": max(abs(q[i] - ex(xs[i])) for i in range(N))})
for a, b in zip(rows, rows[1:]):
    b["order"] = math.log2(a["l1"] / b["l1"])
out["part2"] = rows
for key in ("1.5->0", "1.5->0.5"):
    rr = part1[key]["rows"]
    for a, b in zip(rr, rr[1:]):
        b["cons"]["order"] = math.log2(a["cons"]["l1"] / b["cons"]["l1"])

# ---------------- Part 3: transonic -1 -> 1 ----------------
rows = []
ex = exact_riemann(-1.0, 1.0, 0.5, 0.25)
for N in GRIDS:
    r = {"N": N}
    for kind in ("cons", "rh"):
        xs, q, dx = run_riemann(-1.0, 1.0, 0.5, N, 0.25, CFL, kind)
        mid = q[N // 2 - 1: N // 2 + 1]
        r[kind] = {"l1": l1_error(xs, q, dx, ex), "mid": mid,
                   "cells_inside": sum(1 for v in q if -0.99 < v < 0.99)}
    rows.append(r)
out["part3"] = rows

# ---------------- Part 4: breaking ----------------
tb = 1 / math.pi


def run_periodic_burgers(N, times):
    dx = 1.0 / N
    q = [cell_avg(lambda x: 1 + 0.5 * math.sin(2 * math.pi * x), i * dx, (i + 1) * dx) for i in range(N)]
    t = 0.0
    res = {}
    for T in times:
        while t < T - 1e-14:
            dt = min(CFL * dx / max(abs(v) for v in q), T - t)
            lam = dt / dx
            F = [godunov_flux(q[i - 1], q[i]) for i in range(N)]  # F[i] at wall i-1/2, periodic
            q = [q[i] - lam * (F[(i + 1) % N] - F[i]) for i in range(N)]
            t += dt
        jumps = [abs(q[(i + 1) % N] - q[i]) for i in range(N)]
        drop6 = max(q[i] - q[(i + 6) % N] for i in range(N))  # largest drop over 6 cells
        res[f"{T:g}"] = {"max_slope": max(jumps) / dx, "max_jump": max(jumps), "drop6": drop6,
                         "mass": sum(q) * dx}
    return res


times = [0.1, 0.2, 0.3, 0.5]
rows = []
for N in [100, 200, 400, 800, 1600, 3200]:
    rows.append({"N": N, "t": run_periodic_burgers(N, times)})
exact_slope = {f"{t:g}": math.pi / (1 - math.pi * t) for t in times if t < tb}


def exact_shock_jump(t):
    """In the frame moving with speed 1 the data are 0.5 sin(2 pi x), and by symmetry the shock sits
    at x = 0.5. The characteristic from x0 < 0.5 that reaches it solves x0 + 0.5 t sin(2 pi x0) = 0.5.
    The jump is twice the value it carries. Bisection."""
    lo, hi = 0.25, 0.5 - 1e-15
    g = lambda x0: x0 + 0.5 * t * math.sin(2 * math.pi * x0) - 0.5
    if g(lo) >= 0:
        lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 2 * 0.5 * math.sin(2 * math.pi * lo)


out["part4"] = {"tb": tb, "exact_slope": exact_slope, "exact_jump_0.5": exact_shock_jump(0.5), "rows": rows}

# ---------------- Part 5: Fourier modes and upwind ----------------
N, nu = 100, 0.5
dx = 1.0 / N
dt = nu * dx
D = dx * (1 - nu) / 2


def upwind_mode(k, periods):
    nsteps = round(periods / dt)
    q = [math.sin(2 * math.pi * k * (i + 0.5) * dx) for i in range(N)]
    for _ in range(nsteps):
        q = [q[i] - nu * (q[i] - q[i - 1]) for i in range(N)]
    # amplitude of mode k by a discrete Fourier sum
    c = sum(q[i] * cmath.exp(-2j * math.pi * k * (i + 0.5) * dx) for i in range(N)) * 2 / N
    return abs(c), nsteps


rows = []
for k in range(1, 26):
    amp, nsteps = upwind_mode(k, 1)
    theta = 2 * math.pi * k * dx
    g = 1 - nu + nu * cmath.exp(-1j * theta)
    w = 2 * math.pi * k
    rows.append({"k": k, "measured": amp, "g_pow": abs(g) ** nsteps, "pde": math.exp(-D * w * w * 1.0)})
long = []
for periods in [1, 5, 10, 20]:
    amp, nsteps = upwind_mode(1, periods)
    long.append({"periods": periods, "measured": amp, "pde": math.exp(-D * (2 * math.pi) ** 2 * periods)})
out["part5"] = {"N": N, "nu": nu, "D": D, "modes": rows, "long": long}

Path(__file__).with_name("experiment.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def show():
    print("Part 1")
    for key in ("1.5->0", "1.5->0.5"):
        p = part1[key]
        print(key, "RH speed", p["rh_speed"], "exact pos", p["exact_pos"], "exact mass", p["exact_mass"])
        for r in p["rows"]:
            c, n = r["cons"], r["noncons"]
            print(f"  N={r['N']:5d} cons pos {c['pos']:.4f} l1 {c['l1']:.3e} ord {c.get('order', 0):.2f} mass {c['mass']:.6f} | "
                  f"noncons pos {n['pos']:.4f} speed {n['speed']:.4f} l1 {n['l1']:.3e} mass {n['mass']:.6f}")
    print("Part 2")
    for r in out["part2"]:
        print(f"  N={r['N']:5d} l1 {r['l1']:.3e} ord {r.get('order', 0):.2f} max {r['maxerr']:.3e}")
    print("Part 3")
    for r in out["part3"]:
        print(f"  N={r['N']:5d} godunov l1 {r['cons']['l1']:.3e} inside {r['cons']['cells_inside']} | "
              f"rh l1 {r['rh']['l1']:.3e} mid {r['rh']['mid']} inside {r['rh']['cells_inside']}")
    print("Part 4 tb", tb, exact_slope, "exact jump t=0.5", out["part4"]["exact_jump_0.5"])
    for r in out["part4"]["rows"]:
        print(f"  N={r['N']:5d} " + " ".join(f"t={t}: slope {v['max_slope']:.2f} jump {v['max_jump']:.4f} drop6 {v['drop6']:.4f} mass {v['mass']:.12f}" for t, v in r["t"].items()))
    print("Part 5 D", D)
    for r in rows:
        print(f"  k={r['k']:2d} meas {r['measured']:.4e} g^n {r['g_pow']:.4e} pde {r['pde']:.4e}")
    for r in long:
        print("  long", r)


if __name__ == "__main__":
    show()
