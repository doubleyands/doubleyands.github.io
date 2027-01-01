"""Draw one thumbnail per post: a simple line drawing of the post's main idea.

Writes src/thumbnails/<post id>.svg (1200 x 630). The build turns each SVG into
a PNG for the post cards and the link preview (src/lib/thumbnail.ts).
No text in the drawings: it would be too small on a card.

Run from the repository root: python scripts/thumbnails/make.py
"""

import math
from pathlib import Path

W, H = 1200, 630
BG = "#f5f5f7"
INK = "#1d1d1f"
GRAY = "#aeaeb2"
FAINT = "#dcdce1"
BLUE = "#0066cc"
WHITE = "#ffffff"

OUT = Path("src/thumbnails")


# ---------- helpers ----------

def svg(*parts):
    body = "\n".join(parts)
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">\n'
        f'<rect width="{W}" height="{H}" fill="{BG}"/>\n{body}\n</svg>\n'
    )


def polyline(points, color=INK, width=6, dash=None):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in points)
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    return (
        f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}" '
        f'stroke-linecap="round" stroke-linejoin="round"{extra}/>'
    )


def line(x1, y1, x2, y2, color=INK, width=6, dash=None):
    return polyline([(x1, y1), (x2, y2)], color, width, dash)


def dot(x, y, r=10, fill=INK, stroke=BG, width=4):
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>'


def arrow(x1, y1, x2, y2, color=BLUE, width=5, head=18):
    a = math.atan2(y2 - y1, x2 - x1)
    left = (x2 - head * math.cos(a - 0.45), y2 - head * math.sin(a - 0.45))
    right = (x2 - head * math.cos(a + 0.45), y2 - head * math.sin(a + 0.45))
    return line(x1, y1, x2, y2, color, width) + polyline([left, (x2, y2), right], color, width)


def mapper(x0, x1, y0, y1, left, right, top, bottom):
    """Data box [x0, x1] x [y0, y1] onto the pixel box (y up)."""
    def f(x, y):
        return (
            left + (x - x0) / (x1 - x0) * (right - left),
            bottom - (y - y0) / (y1 - y0) * (bottom - top),
        )
    return f


def sample(fn, a, b, n=400):
    return [(a + (b - a) * k / n, fn(a + (b - a) * k / n)) for k in range(n + 1)]


# ---------- one drawing per post ----------

def rootfinding():
    """Week 1: fixed-point iteration for x = cos x, drawn as a cobweb."""
    P = mapper(0, 1.25, 0, 1.05, 170, 1030, 70, 560)
    parts = [polyline([P(0, 0), P(1.05, 1.05)], GRAY, 4)]
    parts.append(polyline([P(x, y) for x, y in sample(math.cos, 0, 1.25)], INK, 6))
    x = 0.2
    web = [P(x, x)]
    for _ in range(14):
        y = math.cos(x)
        web += [P(x, y), P(y, y)]
        x = y
    parts.append(polyline(web, BLUE, 4))
    root = 0.7390851332
    parts.append(dot(*P(root, root), r=13))
    return svg(*parts)


def outward_normals():
    """Lecture 1: a region, its boundary, and the outward normal vectors."""
    cx, cy, rx, ry = 600, 315, 310, 165

    def r(t):
        s = 1 + 0.10 * math.cos(3 * t) + 0.07 * math.sin(2 * t + 0.6)
        return cx + rx * s * math.cos(t), cy + ry * s * math.sin(t)

    n = 600
    pts = [r(2 * math.pi * k / n) for k in range(n + 1)]
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + " Z"
    parts = [f'<path d="{d}" fill="{WHITE}" stroke="{INK}" stroke-width="6" stroke-linejoin="round"/>']
    for k in range(12):
        t = 2 * math.pi * (k + 0.3) / 12
        x, y = r(t)
        xa, ya = r(t - 1e-4)
        xb, yb = r(t + 1e-4)
        tx, ty = xb - xa, yb - ya
        norm = math.hypot(tx, ty)
        # The curve runs counterclockwise on screen (y down), so (ty, -tx) points out.
        nx, ny = ty / norm, -tx / norm
        parts.append(arrow(x, y, x + 78 * nx, y + 78 * ny))
        parts.append(dot(x, y, r=7, fill=BLUE, stroke=WHITE, width=3))
    return svg(*parts)


def two_point_bvp():
    """Lecture 2: a 1D grid, the solution at the nodes, and the 3-point stencil."""
    P = mapper(0, 1, 0, 1.15, 170, 1030, 70, 470)
    u = lambda x: 0.25 + 0.35 * x + 0.55 * math.sin(math.pi * x)
    m = 10
    nodes = [k / m for k in range(m + 1)]
    base = 545
    parts = [line(150, base, 1050, base, GRAY, 4)]
    for k, x in enumerate(nodes):
        px, py = P(x, u(x))
        parts.append(line(px, py, px, base, FAINT, 3))
        parts.append(line(px, base - 12, px, base + 12, GRAY, 4))
    parts.append(polyline([P(x, y) for x, y in sample(u, 0, 1)], INK, 6))
    stencil = {5, 6, 7}
    for k, x in enumerate(nodes):
        px, py = P(x, u(x))
        if k in stencil:
            parts.append(dot(px, py, r=14, fill=BLUE))
        elif k in (0, m):
            parts.append(dot(px, py, r=12, fill=INK))
        else:
            parts.append(dot(px, py, r=9, fill=WHITE, stroke=INK, width=4))
    xa, xb = P(nodes[5], 0)[0], P(nodes[7], 0)[0]
    parts.append(polyline([(xa, base), (xb, base)], BLUE, 8))
    for k in stencil:
        parts.append(dot(P(nodes[k], 0)[0], base, r=9, fill=BLUE))
    return svg(*parts)


def runge():
    """Week 2: Runge's function and its degree-10 interpolant on equal nodes."""
    f = lambda x: 1 / (1 + 25 * x * x)
    nodes = [-1 + 2 * k / 10 for k in range(11)]

    def p(x):
        total = 0.0
        for i, xi in enumerate(nodes):
            li = 1.0
            for j, xj in enumerate(nodes):
                if j != i:
                    li *= (x - xj) / (xi - xj)
            total += f(xi) * li
        return total

    P = mapper(-1.05, 1.05, -0.45, 2.05, 150, 1050, 60, 570)
    parts = [line(*P(-1.05, 0), *P(1.05, 0), FAINT, 3)]
    parts.append(polyline([P(x, y) for x, y in sample(p, -1, 1, 800)], BLUE, 5))
    parts.append(polyline([P(x, y) for x, y in sample(f, -1, 1)], INK, 6))
    for x in nodes:
        parts.append(dot(*P(x, f(x)), r=10))
    return svg(*parts)


def five_point_stencil():
    """Lecture 3: a 2D grid with boundary nodes and the 5-point stencil."""
    cols, rows, h = 9, 5, 100
    x0, y0 = 200, 115
    parts = []
    for j in range(rows):
        parts.append(line(x0, y0 + j * h, x0 + (cols - 1) * h, y0 + j * h, FAINT, 3))
    for i in range(cols):
        parts.append(line(x0 + i * h, y0, x0 + i * h, y0 + (rows - 1) * h, FAINT, 3))
    ci, cj = 5, 2
    c = (x0 + ci * h, y0 + cj * h)
    for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
        parts.append(line(*c, c[0] + di * h, c[1] + dj * h, BLUE, 7))
    stencil = {(ci, cj), (ci - 1, cj), (ci + 1, cj), (ci, cj - 1), (ci, cj + 1)}
    for j in range(rows):
        for i in range(cols):
            x, y = x0 + i * h, y0 + j * h
            if (i, j) == (ci, cj):
                parts.append(dot(x, y, r=20, fill=BLUE))
            elif (i, j) in stencil:
                parts.append(dot(x, y, r=14, fill=BLUE))
            elif i in (0, cols - 1) or j in (0, rows - 1):
                parts.append(dot(x, y, r=10, fill=INK))
            else:
                parts.append(dot(x, y, r=9, fill=WHITE, stroke=GRAY, width=4))
    return svg(*parts)


def boundary_layer():
    """Lecture 4: -eps u'' + u' = 1 has a thin boundary layer at the outflow end."""
    eps = 0.04
    u = lambda x: x - (math.exp((x - 1) / eps) - math.exp(-1 / eps)) / (1 - math.exp(-1 / eps))
    P = mapper(0, 1, 0, 1.0, 190, 1010, 80, 440)
    left, right = P(0, 0)[0], P(1, 0)[0]
    layer = P(1 - 4 * eps, 0)[0]
    parts = [f'<rect x="{layer:.1f}" y="60" width="{right - layer:.1f}" height="400" fill="{FAINT}" opacity="0.6"/>']
    parts.append(line(left, P(0, 0)[1], right, P(0, 0)[1], GRAY, 4))
    parts.append(polyline([P(x, y) for x, y in sample(u, 0, 1, 1000)], INK, 6))
    parts.append(dot(*P(0, 0), r=12))
    parts.append(dot(*P(1, 0), r=12))
    for k in range(5):
        xs = left + 30 + k * 170
        parts.append(arrow(xs, 535, xs + 110, 535, BLUE, 6, 22))
    return svg(*parts)


def cubic_spline():
    """Week 3: a natural cubic spline, one piece per interval, through its knots."""
    xs = [0, 1, 2, 3, 4, 5, 6]
    ys = [0.45, 0.85, 0.25, 0.55, 0.95, 0.3, 0.6]
    n = len(xs) - 1
    hs = [xs[i + 1] - xs[i] for i in range(n)]
    # Natural spline: solve the tridiagonal system for the second derivatives M.
    a = [0.0] * (n + 1)
    b = [1.0] * (n + 1)
    c = [0.0] * (n + 1)
    d = [0.0] * (n + 1)
    for i in range(1, n):
        a[i], b[i], c[i] = hs[i - 1] / 6, (hs[i - 1] + hs[i]) / 3, hs[i] / 6
        d[i] = (ys[i + 1] - ys[i]) / hs[i] - (ys[i] - ys[i - 1]) / hs[i - 1]
    for i in range(1, n + 1):
        w = a[i] / b[i - 1]
        b[i] -= w * c[i - 1]
        d[i] -= w * d[i - 1]
    M = [0.0] * (n + 1)
    M[n] = d[n] / b[n]
    for i in range(n - 1, -1, -1):
        M[i] = (d[i] - c[i] * M[i + 1]) / b[i]

    def s(i, x):
        h = hs[i]
        t0, t1 = xs[i + 1] - x, x - xs[i]
        return (
            M[i] * t0 ** 3 / (6 * h) + M[i + 1] * t1 ** 3 / (6 * h)
            + (ys[i] / h - M[i] * h / 6) * t0 + (ys[i + 1] / h - M[i + 1] * h / 6) * t1
        )

    P = mapper(-0.2, 6.2, 0, 1.1, 150, 1050, 60, 470)
    base = 545
    parts = [line(150, base, 1050, base, GRAY, 4)]
    for i in range(n):
        piece = sample(lambda x, i=i: s(i, x), xs[i], xs[i + 1], 120)
        parts.append(polyline([P(x, y) for x, y in piece], BLUE if i % 2 else INK, 6))
    for x, y in zip(xs, ys):
        px, py = P(x, y)
        parts.append(line(px, py + 18, px, base, FAINT, 3))
        parts.append(line(px, base - 12, px, base + 12, GRAY, 4))
        parts.append(dot(px, py, r=12))
    return svg(*parts)


def convergence_order():
    """Lecture 5: error against h on log scales. A straight line whose slope is the order."""
    # log h from -6 (left) to 0 (right). Straight with slope 2 for small h, flat at the start.
    def logE(t):
        return 2 * t - math.log(1 + math.exp(2.2 * (t + 1.2))) / 1.1

    P = mapper(-6.3, 0.3, -12.8, -1.0, 200, 1040, 80, 480)
    left, bottom = 150, 540
    parts = [
        polyline([(left, 70), (left, bottom), (1080, bottom)], GRAY, 4),
    ]
    # Slope triangle under the straight part: run 2, rise 4
    a, b = -5.0, -3.0
    pa, pb = P(a, logE(a)), P(b, logE(b))
    corner = (pb[0], pa[1])
    parts.append(polyline([pa, corner, pb], BLUE, 5))
    parts.append(polyline([P(x, y) for x, y in sample(logE, -6, 0, 300)], INK, 6))
    for k in range(7):
        t = -6 + k
        parts.append(dot(*P(t, logE(t)), r=12))
    return svg(*parts)


def integral_view():
    """Lecture 6: one time step as an area. The left rectangle (Forward Euler) and the trapezoid."""
    fn = lambda t: 0.35 + 0.5 * t ** 2
    P = mapper(-0.15, 1.15, 0, 1.0, 150, 1050, 70, 520)
    a, b = 0.15, 0.85
    (xa, ya), (xb, yb) = P(a, fn(a)), P(b, fn(b))
    base = P(0, 0)[1]
    parts = [f'<path d="M{xa:.1f},{base:.1f} L{xa:.1f},{ya:.1f} L{xb:.1f},{yb:.1f} L{xb:.1f},{base:.1f} Z" fill="{FAINT}" opacity="0.7"/>']
    parts.append(polyline([(xa, base), (xa, ya), (xb, ya), (xb, base)], GRAY, 5, "14 12"))
    parts.append(polyline([(xa, ya), (xb, yb)], BLUE, 6))
    parts.append(line(xb, base, xb, yb, BLUE, 6))
    parts.append(line(xa, base, xa, ya, BLUE, 6))
    parts.append(line(150, base, 1050, base, GRAY, 4))
    parts.append(polyline([P(x, y) for x, y in sample(fn, -0.1, 1.1, 300)], INK, 6))
    parts.append(dot(xa, ya, r=12))
    parts.append(dot(xb, yb, r=12))
    return svg(*parts)


def gauss_quadrature():
    """Week 4: 3-point Gauss rule as rectangles. Widths are the weights, heights are f at the inner nodes."""
    fn = lambda x: 0.55 + 0.3 * math.sin(2.2 * x + 0.4) + 0.12 * x * x
    P = mapper(-1.15, 1.15, 0, 1.05, 150, 1050, 70, 520)
    base = P(0, 0)[1]
    r = math.sqrt(0.6)
    nodes = [-r, 0.0, r]
    weights = [5 / 9, 8 / 9, 5 / 9]
    parts = []
    left = -1.0
    for x, w in zip(nodes, weights):
        (xl, yt), (xr, _) = P(left, fn(x)), P(left + w, fn(x))
        parts.append(f'<rect x="{xl:.1f}" y="{yt:.1f}" width="{xr - xl:.1f}" height="{base - yt:.1f}" fill="{FAINT}" opacity="0.7"/>')
        parts.append(polyline([(xl, base), (xl, yt), (xr, yt), (xr, base)], GRAY, 4))
        left += w
    parts.append(line(150, base, 1050, base, GRAY, 4))
    parts.append(polyline([P(x, y) for x, y in sample(fn, -1.1, 1.1, 300)], INK, 6))
    for x in nodes:
        px, py = P(x, fn(x))
        parts.append(line(px, base, px, py, BLUE, 6))
        parts.append(dot(px, py, r=12, fill=BLUE))
    for x in (-1.0, 1.0):
        px, _ = P(x, 0)
        parts.append(line(px, base - 14, px, base + 14, INK, 5))
    return svg(*parts)


def rk2_midpoint():
    """Lecture 7: RK2. Half an Euler step to the middle (gray), then the full step with the slope found there (blue)."""
    lam, u0 = 1.2, 0.5
    fn = lambda t: u0 * math.exp(lam * t)
    P = mapper(-0.1, 1.1, 0.3, 1.9, 150, 1050, 70, 560)
    ustar = u0 + 0.5 * lam * u0
    u1 = u0 + lam * ustar
    x0, y0 = P(0, u0)
    xs, ys = P(0.5, ustar)
    x1, y1 = P(1, u1)
    base = P(0, 0.3)[1]
    parts = [line(P(0.5, 0.3)[0], base, xs, ys, FAINT, 4, "10 12")]
    parts.append(line(P(1, 0.3)[0], base, P(1, 0.3)[0], P(1, fn(1))[1], FAINT, 4, "10 12"))
    parts.append(polyline([P(t, u) for t, u in sample(fn, -0.05, 1.08, 300)], INK, 6))
    parts.append(line(x0, y0, xs, ys, GRAY, 5, "14 12"))
    # slope at the middle guess, drawn as a short segment through U*
    dx = 0.16
    parts.append(line(*P(0.5 - dx, ustar - dx * lam * ustar), *P(0.5 + dx, ustar + dx * lam * ustar), GRAY, 5))
    parts.append(line(x0, y0, x1, y1, BLUE, 6))
    parts.append(dot(xs, ys, r=11, fill=GRAY))
    parts.append(dot(x0, y0, r=12))
    parts.append(dot(x1, y1, r=12, fill=BLUE))
    return svg(*parts)

def tangent_exp():
    """Lecture 8: the key step of the convergence proof, 1 + x <= e^x. The tangent line (blue) stays under e^x."""
    P = mapper(-2.2, 1.4, -0.9, 3.6, 150, 1050, 70, 560)
    parts = [line(*P(-2.2, 0), *P(1.4, 0), GRAY, 4)]
    parts.append(line(*P(0, -0.9), *P(0, 3.6), GRAY, 4))
    # gap between the two curves, lightly filled
    top = [P(x, math.exp(x)) for x, _ in sample(math.exp, -1.9, 1.25, 200)]
    bottom = [P(x, 1 + x) for x, _ in sample(math.exp, 1.25, -1.9, 200)]
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in top + bottom) + " Z"
    parts.append(f'<path d="{d}" fill="{FAINT}" opacity="0.7"/>')
    parts.append(polyline([P(x, 1 + x) for x in (-1.9, 1.3)], BLUE, 6))
    parts.append(polyline([P(x, y) for x, y in sample(math.exp, -2.1, 1.27, 300)], INK, 6))
    parts.append(dot(*P(0, 1), r=12))
    return svg(*parts)


def stability_disk():
    """Lecture 9: stability regions in the complex z plane. Forward Euler's disk (blue), Backward Euler's circle (gray dashes)."""
    P = mapper(-2.75, 2.75, -1.45, 1.45, 150, 1050, 70, 560)
    cx, cy = P(0, 0)
    r = P(1, 0)[0] - cx
    parts = [line(*P(-2.75, 0), *P(2.75, 0), GRAY, 4)]
    parts.append(line(*P(0, -1.45), *P(0, 1.45), GRAY, 4))
    fx, fy = P(-1, 0)
    parts.append(f'<circle cx="{fx:.1f}" cy="{fy:.1f}" r="{r:.1f}" fill="{BLUE}" fill-opacity="0.12" stroke="{BLUE}" stroke-width="6"/>')
    bx, by = P(1, 0)
    parts.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="{r:.1f}" fill="none" stroke="{GRAY}" stroke-width="5" stroke-dasharray="14 12"/>')
    parts.append(dot(cx, cy, r=12))
    parts.append(dot(*P(-2, 0), r=10, fill=BLUE))
    return svg(*parts)


def perturbed_fan():
    """Week 5: an ill-conditioned IVP. Tiny changes of y(0) (gray) leave the true solution (blue) fast."""
    lam = 6.0
    P = mapper(-0.05, 1.05, -0.2, 1.4, 150, 1050, 70, 560)
    true = lambda x: math.exp(-x)
    parts = [line(*P(0, -0.2), *P(0, 1.4), GRAY, 4)]
    parts.append(line(*P(-0.05, 0), *P(1.05, 0), GRAY, 4))
    for eps in (-3e-3, -1e-3, -3e-4, 3e-4, 1e-3, 3e-3):
        fn = lambda x, e=eps: true(x) + e * math.exp(lam * x)
        pts = [(x, y) for x, y in sample(fn, 0, 1.0, 400) if -0.18 <= y <= 1.38]
        parts.append(polyline([P(x, y) for x, y in pts], GRAY, 5))
    parts.append(polyline([P(x, y) for x, y in sample(true, 0, 1.0, 300)], BLUE, 7))
    parts.append(dot(*P(0, 1), r=12))
    return svg(*parts)


def grid_eigenvectors():
    """Lecture 10: eigenvectors of the second-difference matrix. The smoothest mode sin(pi x) (black) and the sawtooth mode p = N (blue) on the grid."""
    n = 11  # interior points
    h = 1 / (n + 1)
    P = mapper(-0.02, 1.02, -1.15, 1.15, 150, 1050, 70, 560)
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline([P(x, y) for x, y in sample(lambda x: math.sin(math.pi * x), 0, 1, 300)], INK, 6))
    saw = [(j * h, math.sin(n * math.pi * j * h)) for j in range(n + 2)]
    parts.append(polyline([P(x, y) for x, y in saw], BLUE, 5))
    for x, y in saw[1:-1]:
        parts.append(dot(*P(x, y), r=9, fill=BLUE))
        parts.append(dot(*P(x, math.sin(math.pi * x)), r=9))
    parts.append(dot(*P(0, 0), r=11, fill=GRAY))
    parts.append(dot(*P(1, 0), r=11, fill=GRAY))
    return svg(*parts)


def conductors_in_box():
    """NeuralOperator FNO post: conductors in a grounded box. Two on (blue), one off (white), and level lines of
    the potential around the on conductors."""
    def rect(x, y, w, h, rx=0, fill="none", stroke=INK, width=6):
        return (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
                f'stroke="{stroke}" stroke-width="{width}"/>')
    on = [(470, 200, 200, 40), (640, 372, 80, 80)]
    parts = []
    for x, y, w, h in on:
        for d in (28, 58):
            parts.append(rect(x - d, y - d, w + 2 * d, h + 2 * d, rx=d, stroke=GRAY, width=3))
    parts += [rect(x, y, w, h, rx=4, fill=BLUE, stroke=BLUE) for x, y, w, h in on]
    parts.append(rect(420, 475, 150, 26, rx=4, fill=WHITE))
    parts.append(rect(360, 75, 480, 480))
    return svg(*parts)


def deeponet_tiles():
    """DeepONet review: a row of branch outputs times a column of trunk outputs (blue) gives one value."""
    def tile(x, y, fill, stroke=INK):
        return f'<rect x="{x}" y="{y}" width="84" height="84" rx="12" fill="{fill}" stroke="{stroke}" stroke-width="6"/>'
    parts = [tile(190 + 100 * k, 273, WHITE) for k in range(3)]
    parts += [line(543, 290, 593, 340, GRAY, 7), line(593, 290, 543, 340, GRAY, 7)]
    parts += [tile(650, 173 + 100 * k, BLUE, BLUE) for k in range(3)]
    parts += [line(794, 302, 854, 302, GRAY, 7), line(794, 328, 854, 328, GRAY, 7)]
    parts.append(tile(914, 273, INK))
    return svg(*parts)


def pinn_decay():
    """PINN Problem 1: the decay curve exp(-2t), the residual points on the t axis (blue), the start value u(0) = 1."""
    P = mapper(0, 3, -0.12, 1.08, 150, 1050, 80, 540)
    parts = [line(*P(0, 0), *P(3, 0), GRAY, 4), line(*P(0, -0.12), *P(0, 1.08), GRAY, 4)]
    parts.append(polyline([P(t, math.exp(-2 * t)) for t, _ in sample(lambda t: 0, 0, 3, 300)], INK, 6))
    for k in range(24):
        t = 3 * (k + 0.5) / 24
        parts.append(line(*P(t, 0), *P(t, math.exp(-2 * t)), FAINT, 3))
        parts.append(dot(*P(t, 0), r=7, fill=BLUE, stroke=BG, width=3))
    parts.append(dot(*P(0, 1), r=14))
    return svg(*parts)


def pinn_poisson_1d():
    """PINN Problem 2: the two-scale solution sin(2 pi x) + 0.1 sin(10 pi x) (black), its slow part (gray dashes),
    the residual points on the x axis (blue) and the two boundary values u(0) = u(1) = 0."""
    P = mapper(0, 1, -1.25, 1.25, 150, 1050, 70, 560)
    u = lambda x: math.sin(2 * math.pi * x) + 0.1 * math.sin(10 * math.pi * x)
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline([P(k / 400, math.sin(2 * math.pi * k / 400)) for k in range(401)], GRAY, 5, dash="14 12"))
    parts.append(polyline([P(k / 400, u(k / 400)) for k in range(401)], INK, 6))
    for k in range(24):
        parts.append(dot(*P((k + 0.5) / 24, 0), r=7, fill=BLUE, stroke=BG, width=3))
    parts += [dot(*P(0, 0), r=14), dot(*P(1, 0), r=14)]
    return svg(*parts)


def pinn_oscillator():
    """PINN Problem 3: the damped oscillation exp(-2t)(cos wt + 2/w sin wt) (black) inside its envelope
    +-exp(-2t) (gray dashes), the residual points on the t axis (blue) and the initial value u(0) = 1."""
    P = mapper(0, 1, -1.15, 1.15, 150, 1050, 70, 560)
    w = math.sqrt(396)
    u = lambda t: math.exp(-2 * t) * (math.cos(w * t) + 2 / w * math.sin(w * t))
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    for sign in (1, -1):
        parts.append(polyline([P(k / 400, sign * math.exp(-2 * k / 400)) for k in range(401)], GRAY, 5, dash="14 12"))
    parts.append(polyline([P(k / 600, u(k / 600)) for k in range(601)], INK, 6))
    for k in range(24):
        parts.append(dot(*P((k + 0.5) / 24, 0), r=7, fill=BLUE, stroke=BG, width=3))
    parts.append(dot(*P(0, 1), r=14))
    return svg(*parts)


def pinn_boundary_layer():
    """PINN Problem 4: the solution of -0.01 u'' + u' = 1 (black), the line u = x it follows (gray dashes),
    the residual points on the x axis (blue) and the two boundary values u(0) = u(1) = 0."""
    P = mapper(0, 1, -0.08, 1.08, 150, 1050, 70, 560)
    eps = 0.04  # wider than the post's 0.01 so the layer is visible at thumbnail size
    u = lambda x: x - (math.exp((x - 1) / eps) - math.exp(-1 / eps)) / (1 - math.exp(-1 / eps))
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline([P(0, 0), P(1, 1)], GRAY, 5, dash="14 12"))
    parts.append(polyline([P(k / 800, u(k / 800)) for k in range(801)], INK, 6))
    for k in range(24):
        parts.append(dot(*P((k + 0.5) / 24, 0), r=7, fill=BLUE, stroke=BG, width=3))
    parts.append(dot(*P(0, 0), r=14))
    parts.append(dot(*P(1, 0), r=14))
    return svg(*parts)


def pinn_heat():
    """PINN Problem 5: the heat equation u_t = 0.1 u_xx. The start sin(pi x) + 0.5 sin(3 pi x) (black),
    the solution at later times (gray), the last one a single bump (blue), and the two cold walls."""
    P = mapper(0, 1, -0.08, 1.15, 150, 1050, 70, 560)
    u = lambda x, t: (math.exp(-0.1 * math.pi ** 2 * t) * math.sin(math.pi * x)
                      + 0.5 * math.exp(-0.9 * math.pi ** 2 * t) * math.sin(3 * math.pi * x))
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    for t in (0.08, 0.2, 0.45):
        parts.append(polyline([P(k / 400, u(k / 400, t)) for k in range(401)], GRAY, 5))
    parts.append(polyline([P(k / 400, u(k / 400, 1.0)) for k in range(401)], BLUE, 6))
    parts.append(polyline([P(k / 400, u(k / 400, 0)) for k in range(401)], INK, 6))
    parts.append(dot(*P(0, 0), r=14))
    parts.append(dot(*P(1, 0), r=14))
    return svg(*parts)


def pinn_advection():
    """PINN Problem 6: advection u_t + 30 u_x = 0 on a periodic domain. The start sin(x) (black), the same wave
    moved to the right (gray, then blue), a gray arrow for the motion, and the two periodic ends (dots)."""
    P = mapper(0, 2 * math.pi, -1.25, 1.6, 150, 1050, 70, 560)
    curve = lambda shift: [P(2 * math.pi * k / 400, math.sin(2 * math.pi * k / 400 - shift)) for k in range(401)]
    parts = [line(*P(0, 0), *P(2 * math.pi, 0), GRAY, 4)]
    parts.append(polyline(curve(0.8), GRAY, 5))
    parts.append(polyline(curve(1.6), BLUE, 6))
    parts.append(polyline(curve(0), INK, 6))
    x0, x1, y = 2.2, 4.0, 1.42  # arrow above the waves
    parts.append(line(*P(x0, y), *P(x1, y), GRAY, 5))
    parts.append(polyline([P(x1 - 0.25, y + 0.12), P(x1, y), P(x1 - 0.25, y - 0.12)], GRAY, 5))
    parts.append(dot(*P(0, 0), r=14))
    parts.append(dot(*P(2 * math.pi, 0), r=14))
    return svg(*parts)


def pinn_wave():
    """PINN Problem 7: the wave equation on a string with fixed ends. The start sin(pi x) + 0.5 sin(4 pi x) (black),
    two later shapes of the same string (gray at t = 0.125, blue at t = 0.5), and the two fixed ends (dots)."""
    P = mapper(0, 1, -1.6, 1.6, 150, 1050, 70, 560)
    u = lambda x, t: math.sin(math.pi * x) * math.cos(2 * math.pi * t) + 0.5 * math.sin(4 * math.pi * x) * math.cos(8 * math.pi * t)
    curve = lambda t: [P(k / 400, u(k / 400, t)) for k in range(401)]
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline(curve(0.125), GRAY, 5))
    parts.append(polyline(curve(0.5), BLUE, 6))
    parts.append(polyline(curve(0), INK, 6))
    parts.append(dot(*P(0, 0), r=14))
    parts.append(dot(*P(1, 0), r=14))
    return svg(*parts)


def pinn_fisher_kpp():
    """PINN Problem 8: Fisher-KPP, a front u = (1 + exp(x / sqrt 6 - 5 t / 6))^-2 that moves into u = 0. The front at
    t = 0 (black), t = 2.5 (gray) and t = 5 (blue), a gray arrow for the motion, and the two end values (dots)."""
    P = mapper(-10, 20, -0.12, 1.25, 150, 1050, 70, 560)
    u = lambda x, t: (1 + math.exp(x / math.sqrt(6) - 5 * t / 6)) ** -2
    curve = lambda t: [P(-10 + 30 * k / 400, u(-10 + 30 * k / 400, t)) for k in range(401)]
    parts = [line(*P(-10, 0), *P(20, 0), GRAY, 4)]
    parts.append(polyline(curve(2.5), GRAY, 5))
    parts.append(polyline(curve(5), BLUE, 6))
    parts.append(polyline(curve(0), INK, 6))
    x0, x1, y = 1.0, 9.0, 1.13  # arrow above the fronts
    parts.append(line(*P(x0, y), *P(x1, y), GRAY, 5))
    parts.append(polyline([P(x1 - 1.0, y + 0.06), P(x1, y), P(x1 - 1.0, y - 0.06)], GRAY, 5))
    parts.append(dot(*P(-10, 1), r=14))
    parts.append(dot(*P(20, 0), r=14))
    return svg(*parts)


def pinn_poisson_2d():
    """PINN Problem 9: 2D Poisson on the unit square, u = sin(pi x) sin(pi y) + 0.1 sin(4 pi x) sin(4 pi y). Level
    curves of u (black and gray, wavy from the ripple) inside the square, and the four walls u = 0 in blue."""
    P = mapper(0, 1, 0, 1, 360, 840, 75, 555)  # same scale on both axes
    u = lambda x, y: math.sin(math.pi * x) * math.sin(math.pi * y) + 0.1 * math.sin(4 * math.pi * x) * math.sin(4 * math.pi * y)
    parts = []
    for c, color, width in [(0.15, GRAY, 5), (0.45, INK, 6), (0.8, GRAY, 5)]:
        pts = []
        for k in range(721):  # march out from the center along each ray to the first u = c
            phi = 2 * math.pi * k / 720
            d = (math.cos(phi), math.sin(phi))
            rho = 0.0
            while u(0.5 + (rho + 0.001) * d[0], 0.5 + (rho + 0.001) * d[1]) > c:
                rho += 0.001
            pts.append(P(0.5 + rho * d[0], 0.5 + rho * d[1]))
        parts.append(polyline(pts, color, width))
    corners = [P(0, 0), P(1, 0), P(1, 1), P(0, 1), P(0, 0)]
    parts.append(polyline(corners, BLUE, 7))
    return svg(*parts)


def pinn_l_shape():
    """PINN Problem 10: Laplace on the L-shape [-1, 1]^2 without the bottom-right quarter, u = r^(2/3) sin(2 theta / 3).
    Level curves of u (gray) bend sharply around the inner corner; the two edges that meet there (u = 0) in blue,
    the other four edges in black."""
    P = mapper(-1, 1, -1, 1, 360, 840, 75, 555)  # same scale on both axes
    inside = lambda x, y: -1 <= x <= 1 and -1 <= y <= 1 and not (x > 0 and y < 0)
    parts = []
    for c in (0.25, 0.55, 0.85):
        pts = []
        for k in range(1, 1200):
            t = 1.5 * math.pi * k / 1200
            r = (c / math.sin(2 * t / 3)) ** 1.5
            x, y = r * math.cos(t), r * math.sin(t)
            if inside(x, y):
                pts.append(P(x, y))
            elif pts:
                parts.append(polyline(pts, GRAY, 5))
                pts = []
        if pts:
            parts.append(polyline(pts, GRAY, 5))
    parts.append(polyline([P(1, 0), P(1, 1), P(-1, 1), P(-1, -1), P(0, -1)], INK, 6))
    parts.append(polyline([P(0, -1), P(0, 0), P(1, 0)], BLUE, 7))
    return svg(*parts)


def pinn_klein_gordon():
    """PINN Problem 12: Klein-Gordon, u = x cos(5 pi t) + (x t)^3. The shape in x at t = 0 (black, a straight line),
    t = 0.2 (gray, the line upside down) and t = 0.8 (blue, bent up by the cubic part), all from the fixed end x = 0 (dot)."""
    P = mapper(0, 1, -1.15, 1.6, 180, 1020, 70, 560)
    u = lambda x, t: x * math.cos(5 * math.pi * t) + (x * t) ** 3
    curve = lambda t: [P(k / 200, u(k / 200, t)) for k in range(201)]
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline(curve(0.2), GRAY, 5))
    parts.append(polyline(curve(0.8), BLUE, 6))
    parts.append(polyline(curve(0), INK, 6))
    parts.append(dot(*P(0, 0), r=14))
    return svg(*parts)


def pinn_kdv():
    """PINN Problem 13: KdV soliton u = 2 sech^2(x - 4t + 4). The same bump at t = 0, 1 (gray) and t = 2 (blue),
    moving right without changing shape, over the line u = 0 (black)."""
    P = mapper(-8, 8, -0.1, 2.15, 120, 1080, 90, 540)
    u = lambda x, t: 2 / math.cosh(x - 4 * t + 4) ** 2
    curve = lambda t: [P(-8 + 16 * k / 400, u(-8 + 16 * k / 400, t)) for k in range(401)]
    parts = [polyline(curve(0), GRAY, 5), polyline(curve(1), GRAY, 5), polyline(curve(2), BLUE, 7)]
    parts.append(line(*P(-8, 0), *P(8, 0), INK, 5))  # last, so the flat tails do not cover it
    return svg(*parts)


def pinn_schrodinger():
    """PINN Problem 14: NLS soliton h = 1.5 sech(1.5 x) e^{i x} at one time. The envelope +|h| and -|h| (black)
    and the real part Re h, a wave inside the envelope (blue), over the line h = 0 (gray)."""
    P = mapper(-4.5, 4.5, -1.6, 1.6, 120, 1080, 75, 555)
    amp = lambda x: 1.5 / math.cosh(1.5 * x)
    xs = [-4.5 + 9 * k / 600 for k in range(601)]
    parts = [line(*P(-4.5, 0), *P(4.5, 0), GRAY, 4),
             polyline([P(x, amp(x)) for x in xs], INK, 5), polyline([P(x, -amp(x)) for x in xs], INK, 5),
             polyline([P(x, amp(x) * math.cos(2 * x + 0.6)) for x in xs], BLUE, 7)]
    return svg(*parts)


def pinn_sine_gordon():
    """PINN Problem 15: sine-Gordon breather u = 4 arctan(0.75 sin(0.8 t) / cosh(0.6 x)). It stays in place and
    swings up and down: the shapes at a quarter period (blue, up) and three quarters (black, down), and a smaller
    one in between (gray), over the line u = 0 (gray)."""
    P = mapper(-10, 10, -2.7, 2.7, 120, 1080, 75, 555)
    u = lambda x, s: 4 * math.atan(0.75 * s / math.cosh(0.6 * x))
    xs = [-10 + 20 * k / 400 for k in range(401)]
    parts = [line(*P(-10, 0), *P(10, 0), GRAY, 4),
             polyline([P(x, u(x, 0.45)) for x in xs], GRAY, 5),
             polyline([P(x, u(x, -1)) for x in xs], INK, 5),
             polyline([P(x, u(x, 1)) for x in xs], BLUE, 7)]
    return svg(*parts)


def pinn_variable_diffusion():
    """PINN Problem 17: diffusion on the unit square with k = 1 + 0.9 sin 2 pi x sin 2 pi y. Level curves of k around
    its two high spots (blue, k = 1.5) and two low spots (gray, k = 0.5), and the level curve u = 0.5 of the
    solution sin pi x sin pi y (black) through all four."""
    pi = math.pi
    k = lambda x, y: 1 + 0.9 * math.sin(2 * pi * x) * math.sin(2 * pi * y)
    u = lambda x, y: math.sin(pi * x) * math.sin(pi * y)
    P = mapper(0, 1, 0, 1, 360, 840, 75, 555)  # same scale on both axes

    def ring(f, cx, cy):  # march out from (cx, cy) along each ray to the first point where f changes sign
        pts = []
        for n in range(721):
            phi = 2 * math.pi * n / 720
            rho = 0.0
            while f(cx + (rho + 0.0005) * math.cos(phi), cy + (rho + 0.0005) * math.sin(phi)) > 0:
                rho += 0.0005
            pts.append(P(cx + rho * math.cos(phi), cy + rho * math.sin(phi)))
        return pts

    parts = [polyline([P(0, 0), P(1, 0), P(1, 1), P(0, 1), P(0, 0)], INK, 5)]
    for cx, cy in [(0.25, 0.75), (0.75, 0.25)]:
        parts.append(polyline(ring(lambda x, y: 0.5 - k(x, y), cx, cy), GRAY, 5))
    for cx, cy in [(0.25, 0.25), (0.75, 0.75)]:
        parts.append(polyline(ring(lambda x, y: k(x, y) - 1.5, cx, cy), BLUE, 7))
    parts.append(polyline(ring(lambda x, y: u(x, y) - 0.5, 0.5, 0.5), INK, 6))
    return svg(*parts)


def pinn_beam():
    """PINN Problem 18: a cantilever beam under a uniform load, u = x^2 (6 - 4x + x^2) / 24. The wall at x = 0 (black,
    with gray hatching), the unloaded beam (gray, dashed), the bent beam (blue, drawn larger than real), and short
    gray arrows for the load from above."""
    P = mapper(0, 1, -0.16, 0.08, 260, 1020, 90, 540)  # u is drawn downward
    u = lambda x: x * x * (6 - 4 * x + x * x) / 24
    parts = [line(*P(0, -0.15), *P(0, 0.07), INK, 8)]
    for k in range(7):  # hatching behind the wall
        y = -0.14 + 0.03 * k
        parts.append(line(*P(0, y), *P(-0.08, y - 0.025), GRAY, 4))
    parts.append(line(*P(0, 0), *P(1, 0), GRAY, 5, dash="14 12"))
    for k in range(1, 10):  # the uniform load
        x = k / 10
        parts.append(arrow(*P(x, 0.07), *P(x, 0.015), GRAY, 4, 14))
    parts.append(polyline([P(k / 200, -u(k / 200)) for k in range(201)], BLUE, 8))
    return svg(*parts)


def pinn_taylor_green():
    """PINN Problem 23: the Taylor-Green vortex. Four vortex cells on the square (0, 2 pi)^2, split by gray
    lines; the closed blue loops are level lines of the stream function sin x sin y. The pattern keeps its
    shape in time and only shrinks."""
    L = 2 * math.pi
    P = mapper(0, L, 0, L, 360, 840, 75, 555)
    n = 200
    g = [L * i / n for i in range(n + 1)]
    f = [[math.sin(x) * math.sin(y) for y in g] for x in g]
    parts = [line(*P(0, 0), *P(L, 0), GRAY, 4), line(*P(0, L), *P(L, L), GRAY, 4),
             line(*P(0, 0), *P(0, L), GRAY, 4), line(*P(L, 0), *P(L, L), GRAY, 4),
             line(*P(math.pi, 0), *P(math.pi, L), GRAY, 4), line(*P(0, math.pi), *P(L, math.pi), GRAY, 4)]
    for c in (0.2013, 0.5013, 0.8013, -0.2013, -0.5013, -0.8013):  # off the grid values, no gaps
        segs = []  # marching squares, one segment per cell crossing
        for i in range(n):
            for j in range(n):
                corners = [(g[i], g[j], f[i][j]), (g[i + 1], g[j], f[i + 1][j]),
                           (g[i + 1], g[j + 1], f[i + 1][j + 1]), (g[i], g[j + 1], f[i][j + 1])]
                cut = []
                for (xa, ya, fa), (xb, yb, fb) in zip(corners, corners[1:] + corners[:1]):
                    if (fa - c) * (fb - c) < 0:
                        t = (c - fa) / (fb - fa)
                        cut.append((xa + t * (xb - xa), ya + t * (yb - ya)))
                if len(cut) == 2:
                    segs.append(cut)
        d = " ".join("M{:.1f},{:.1f}L{:.1f},{:.1f}".format(*P(*a), *P(*b)) for a, b in segs)
        parts.append(f'<path d="{d}" fill="none" stroke="{BLUE}" stroke-width="6" stroke-linecap="round"/>')
    return svg(*parts)


def pinn_lotka_volterra():
    """PINN Problem 25: Lotka-Volterra. The closed orbit of x' = 2/3 x - 4/3 x y, y' = x y - y from
    x = y = 1 in the (prey, predator) plane (blue), traced with RK4, and the start point (black).
    The gray lines are the axes; the line y = 0 is the wrong solution some runs fall onto."""
    P = mapper(0, 2.0, 0, 1.12, 250, 950, 75, 555)
    f = lambda x, y: (2 / 3 * x - 4 / 3 * x * y, x * y - y)
    x, y, h, pts = 1.0, 1.0, 0.005, []
    for _ in range(1700):  # a bit more than one period (about 8.0)
        pts.append(P(x, y))
        k1 = f(x, y); k2 = f(x + h / 2 * k1[0], y + h / 2 * k1[1])
        k3 = f(x + h / 2 * k2[0], y + h / 2 * k2[1]); k4 = f(x + h * k3[0], y + h * k3[1])
        x += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    return svg(line(*P(0, 0), *P(2.0, 0), GRAY, 5), line(*P(0, 0), *P(0, 1.12), GRAY, 5),
               polyline(pts, BLUE, 7), dot(*P(1, 1), 12))


def pinn_elasticity():
    """PINN Problem 24: 2D linear elasticity. The gray square is the plate before it moves; its edges are
    held fixed. The blue lines are a grid on the plate, moved by the exact displacement
    u1 = sin(pi x) sin(pi y), u2 = 0.5 sin(2 pi x) sin(pi y) (scaled by 0.12 to see it)."""
    P = mapper(0, 1, 0, 1, 360, 840, 75, 555)
    a, n = 0.12, 120
    move = lambda x, y: (x + a * math.sin(math.pi * x) * math.sin(math.pi * y),
                         y + a * 0.5 * math.sin(2 * math.pi * x) * math.sin(math.pi * y))
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4), line(*P(0, 1), *P(1, 1), GRAY, 4),
             line(*P(0, 0), *P(0, 1), GRAY, 4), line(*P(1, 0), *P(1, 1), GRAY, 4)]
    for k in range(1, 8):
        c = k / 8
        for curve in ([move(c, j / n) for j in range(n + 1)], [move(i / n, c) for i in range(n + 1)]):
            d = " ".join(f"{'M' if i == 0 else 'L'}{P(*q)[0]:.1f},{P(*q)[1]:.1f}" for i, q in enumerate(curve))
            parts.append(f'<path d="{d}" fill="none" stroke="{BLUE}" stroke-width="5" stroke-linecap="round"/>')
    return svg(*parts)


def pinn_kovasznay():
    """PINN Problem 22: Kovasznay flow behind a grid at Re = 20. Level lines of the exact stream function
    psi = y - exp(lam x) sin(2 pi y) / (2 pi) (blue): near the left edge the lines turn back
    at y = 0 and y = 1 (behind the grid bars), and they straighten out to the right as the wake fades."""
    lam = 10 - math.sqrt(100 + 4 * math.pi ** 2)
    x0, x1, y0, y1 = -0.5, 1.0, -0.3, 1.3
    P = mapper(x0, x1, y0, y1, 150, 1050, 75, 555)
    psi = lambda x, y: y - math.exp(lam * x) * math.sin(2 * math.pi * y) / (2 * math.pi)
    nx, ny = 240, 256
    gx = [x0 + (x1 - x0) * i / nx for i in range(nx + 1)]
    gy = [y0 + (y1 - y0) * j / ny for j in range(ny + 1)]
    f = [[psi(x, y) for y in gy] for x in gx]
    parts = []
    for c in [k / 8 - 3 / 16 for k in range(12)] + [-0.03, 0.03, 0.97, 1.03]:  # off the lines y = 0, 1/2, 1
        segs = []  # marching squares, one segment per cell crossing
        for i in range(nx):
            for j in range(ny):
                corners = [(gx[i], gy[j], f[i][j]), (gx[i + 1], gy[j], f[i + 1][j]),
                           (gx[i + 1], gy[j + 1], f[i + 1][j + 1]), (gx[i], gy[j + 1], f[i][j + 1])]
                cut = []
                for (xa, ya, fa), (xb, yb, fb) in zip(corners, corners[1:] + corners[:1]):
                    if (fa - c) * (fb - c) < 0:
                        t = (c - fa) / (fb - fa)
                        cut.append((xa + t * (xb - xa), ya + t * (yb - ya)))
                if len(cut) == 2:
                    segs.append(cut)
        if segs:
            d = " ".join("M{:.1f},{:.1f}L{:.1f},{:.1f}".format(*P(*a), *P(*b)) for a, b in segs)
            parts.append(f'<path d="{d}" fill="none" stroke="{BLUE}" stroke-width="6" stroke-linecap="round"/>')
    return svg(*parts)


def pinn_poiseuille():
    """PINN Problem 21: Stokes flow in a 2 x 1 channel. The two walls (black), the inlet and the outlet (gray
    dashed); the parabolic velocity profile u = 4y(1 - y) (blue), with arrows from a gray base line, drawn twice
    along the channel because the profile is the same at every x."""
    P = mapper(0, 2, 0, 1, 180, 1020, 105, 525)
    parts = [line(*P(0, 0), *P(2, 0), INK, 7), line(*P(0, 1), *P(2, 1), INK, 7),
             line(*P(0, 0), *P(0, 1), GRAY, 4, dash="14 12"), line(*P(2, 0), *P(2, 1), GRAY, 4, dash="14 12")]
    u = lambda y: 4 * y * (1 - y)
    for x0 in (0.3, 1.2):
        parts.append(line(*P(x0, 0), *P(x0, 1), GRAY, 4))
        for y in (0.15, 0.32, 0.5, 0.68, 0.85):
            parts.append(arrow(*P(x0, y), *P(x0 + 0.55 * u(y), y), BLUE, 5, 16))
        parts.append(polyline([P(x0 + 0.55 * u(k / 100), k / 100) for k in range(101)], BLUE, 7))
    return svg(*parts)


def pinn_inverse_oscillator():
    """PINN Problem 20: find the damping and the stiffness of the oscillator from data. Black dots are the data;
    the curve with the true mu = 4, k = 400 goes through them (blue); the starting guess mu = 1, k = 100 swings
    too slowly (gray), and u = 0 (the gray axis) solves the equation for every mu and k."""
    P = mapper(0, 1, -1.15, 1.15, 150, 1050, 70, 560)

    def osc(mu, k):
        d = mu / 2
        w = math.sqrt(k - d * d)
        return lambda t: math.exp(-d * t) * (math.cos(w * t) + d / w * math.sin(w * t))

    true, guess = osc(4, 400), osc(1, 100)
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline([P(q / 600, guess(q / 600)) for q in range(601)], GRAY, 5))
    parts.append(polyline([P(q / 600, true(q / 600)) for q in range(601)], BLUE, 6))
    for q in range(14):
        t = (q + 0.3) / 14
        parts.append(dot(*P(t, true(t)), r=12))
    return svg(*parts)


def pinn_inverse_heat():
    """PINN Problem 19: find the diffusivity kappa from data. Black dots are the data, u(x, 0.15) for kappa = 0.1.
    The curve with the right kappa goes through them (blue); curves with too large a kappa decay too much (gray)."""
    P = mapper(0, 1, -0.08, 1.0, 150, 1050, 70, 560)
    u = lambda x, k, t=0.15: (math.exp(-k * math.pi ** 2 * t) * math.sin(math.pi * x)
                              + 0.5 * math.exp(-9 * k * math.pi ** 2 * t) * math.sin(3 * math.pi * x))
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    for k in (1.0, 0.4):
        parts.append(polyline([P(q / 400, u(q / 400, k)) for q in range(401)], GRAY, 5))
    parts.append(polyline([P(q / 400, u(q / 400, 0.1)) for q in range(401)], BLUE, 6))
    for x in (0.07, 0.16, 0.27, 0.36, 0.45, 0.55, 0.63, 0.74, 0.83, 0.93):
        parts.append(dot(*P(x, u(x, 0.1)), r=13))
    return svg(*parts)


def pinn_eikonal():
    """PINN Problem 16: eikonal travel time from a point source in the unit square, speed c = 1 + y. Wave fronts
    T = 0.1, 0.2 (gray), 0.3 (black) and 0.45 (blue) around the source (dot); they stretch upward, where the wave is
    faster, and the outer ones are cut by the square."""
    sx, sy = 0.5, 0.25
    T = lambda x, y: math.acosh(1 + ((x - sx) ** 2 + (y - sy) ** 2) / (2 * (1 + sy) * (1 + y)))
    P = mapper(0, 1, 0, 1, 360, 840, 75, 555)  # same scale on both axes
    parts = [polyline([P(0, 0), P(1, 0), P(1, 1), P(0, 1), P(0, 0)], INK, 5)]
    for c, color, width in [(0.1, GRAY, 5), (0.2, GRAY, 5), (0.3, INK, 6), (0.45, BLUE, 7)]:
        run = []
        for k in range(1441):  # march out from the source along each ray to the first T = c
            phi = 2 * math.pi * k / 1440
            d = (math.cos(phi), math.sin(phi))
            rho = 0.0
            while T(sx + (rho + 0.001) * d[0], sy + (rho + 0.001) * d[1]) < c:
                rho += 0.001
            x, y = sx + rho * d[0], sy + rho * d[1]
            if 0 <= x <= 1 and 0 <= y <= 1:
                run.append(P(x, y))
            elif run:
                parts.append(polyline(run, color, width))
                run = []
        if run:
            parts.append(polyline(run, color, width))
    parts.append(dot(*P(sx, sy), r=12, fill=BLUE))
    return svg(*parts)


def pinn_heat_2d():
    """PINN Problem 11: 2D heat on the unit square, u_t = 0.1 (u_xx + u_yy). Three time slices t = 0, 0.5, 1 side by
    side; in each, the level curves u = 0.12, 0.35 (black) and 0.7 shrink or vanish as u decays (the last one blue)."""
    a, pi = 0.1, math.pi
    u = lambda x, y, t: (math.exp(-2 * a * pi ** 2 * t) * math.sin(pi * x) * math.sin(pi * y)
                         + 0.5 * math.exp(-8 * a * pi ** 2 * t) * math.sin(2 * pi * x) * math.sin(2 * pi * y))
    parts = []
    for n, t in enumerate((0.0, 0.5, 1.0)):
        x0 = 105 + n * 345
        P = mapper(0, 1, 0, 1, x0, x0 + 300, 165, 465)  # same scale on both axes
        for c, color, width in [(0.12, GRAY, 5), (0.35, INK, 6), (0.7, GRAY, 5)]:
            if u(0.5, 0.5, t) <= c:
                continue
            if t == 1.0:
                color, width = BLUE, 7
            pts = []
            for k in range(721):  # march out from the center along each ray to the first u = c
                phi = 2 * math.pi * k / 720
                d = (math.cos(phi), math.sin(phi))
                rho = 0.0
                while rho < 0.7 and u(0.5 + (rho + 0.001) * d[0], 0.5 + (rho + 0.001) * d[1], t) > c:
                    rho += 0.001
                pts.append(P(0.5 + rho * d[0], 0.5 + rho * d[1]))
            parts.append(polyline(pts, color, width))
        parts.append(polyline([P(0, 0), P(1, 0), P(1, 1), P(0, 1), P(0, 0)], INK, 5))
    return svg(*parts)


def rk4_region():
    """Week 6: the region of absolute stability of RK4, |P(z)| <= 1 with P(z) = 1 + z + z^2/2 + z^3/6 + z^4/24 (blue),
    and the smaller forward Euler disk (gray dashes) in the complex z plane."""
    P = mapper(-6.8, 4.6, -3.1, 3.1, 150, 1050, 70, 560)  # same scale on both axes, so the disk stays round
    p4 = lambda z: abs(1 + z + z * z / 2 + z ** 3 / 6 + z ** 4 / 24)
    boundary = []
    for k in range(721):  # march out from z = -1 along each ray to the first crossing |P| = 1
        phi = 2 * math.pi * k / 720
        d = complex(math.cos(phi), math.sin(phi))
        rho = 0.0
        while p4(-1 + (rho + 0.002) * d) <= 1:
            rho += 0.002
        z = -1 + rho * d
        boundary.append(P(z.real, z.imag))
    parts = [line(*P(-4.6, 0), *P(2.4, 0), GRAY, 4)]
    parts.append(line(*P(0, -3.1), *P(0, 3.1), GRAY, 4))
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in boundary) + " Z"
    parts.append(f'<path d="{d}" fill="{BLUE}" fill-opacity="0.12" stroke="{BLUE}" stroke-width="6" stroke-linejoin="round"/>')
    disk = [P(-1 + math.cos(t), math.sin(t)) for t in (2 * math.pi * k / 240 for k in range(241))]
    parts.append(polyline(disk, GRAY, 5, dash="14 12"))
    parts.append(dot(*P(0, 0), r=12))
    return svg(*parts)


def amplified_mode():
    """Lecture 11: von Neumann analysis. One Fourier mode on the grid at step n (black) and after one step (blue),
    the same shape multiplied by the amplification factor g. Gray ticks mark the grid points."""
    n = 16
    P = mapper(-0.02, 1.02, -1.2, 1.2, 150, 1050, 70, 560)
    g = 0.55
    wave = lambda x: math.cos(4 * math.pi * x)
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    for j in range(n + 1):
        parts.append(line(*P(j / n, -0.06), *P(j / n, 0.06), GRAY, 4))
    parts.append(polyline([P(x, y) for x, y in sample(wave, 0, 1, 300)], INK, 6))
    parts.append(polyline([P(x, g * y) for x, y in sample(wave, 0, 1, 300)], BLUE, 5))
    for j in range(n + 1):
        x = j / n
        parts.append(dot(*P(x, wave(x)), r=9))
        parts.append(dot(*P(x, g * wave(x)), r=9, fill=BLUE))
    return svg(*parts)


def pushed_ellipse():
    """Lecture 12: artificial diffusion. The eigenvalues of the central advection matrix sit on the imaginary axis (gray),
    outside the Forward Euler disk (black) except at 0. Diffusion pushes them left onto an ellipse inside the disk (blue)."""
    P = mapper(-2.25, 0.55, -1.12, 1.12, 260, 940, 60, 570)
    nu, c = 0.85, 0.85
    parts = [line(*P(-2.25, 0), *P(0.55, 0), GRAY, 4), line(*P(0, -1.12), *P(0, 1.12), GRAY, 4)]
    parts.append(polyline([P(-1 + math.cos(t), math.sin(t)) for t in [2 * math.pi * i / 240 for i in range(241)]], INK, 6))
    parts.append(polyline([P(-c + c * math.cos(t), -nu * math.sin(t)) for t in [2 * math.pi * i / 240 for i in range(241)]], BLUE, 5))
    m = 8
    pts = []
    for p in range(m):
        th = 2 * math.pi * p / m
        pts.append((-c + c * math.cos(th), -nu * math.sin(th), math.cos(th)))
    for x, y, cs in pts:
        if cs < 0.01:  # one arrow per height, to the far point of the ellipse
            parts.append(arrow(*P(-0.06, y), *P(x + 0.08, y), GRAY, 4, 16))
    for x, y, _ in pts:
        parts.append(dot(*P(0, y), r=10, fill=GRAY))
        parts.append(dot(*P(x, y), r=10, fill=BLUE))
    return svg(*parts)


def lu_factors():
    """Week 7: LU decomposition. A lower triangular block (blue) times an upper triangular block (black)
    gives a full square (gray grid). The x and = signs are drawn with lines, no text."""
    size, top = 260, 185
    xs = [110, 470, 830]
    parts = []
    # L: lower triangle filled
    x = xs[0]
    parts.append(f'<rect x="{x}" y="{top}" width="{size}" height="{size}" fill="none" stroke="{GRAY}" stroke-width="4"/>')
    parts.append(f'<path d="M{x},{top} L{x},{top + size} L{x + size},{top + size} Z" fill="{BLUE}" fill-opacity="0.15" stroke="{BLUE}" stroke-width="6" stroke-linejoin="round"/>')
    # U: upper triangle filled
    x = xs[1]
    parts.append(f'<rect x="{x}" y="{top}" width="{size}" height="{size}" fill="none" stroke="{GRAY}" stroke-width="4"/>')
    parts.append(f'<path d="M{x},{top} L{x + size},{top} L{x + size},{top + size} Z" fill="{INK}" fill-opacity="0.08" stroke="{INK}" stroke-width="6" stroke-linejoin="round"/>')
    # A: full square with a grid of entries
    x = xs[2]
    for k in range(1, 4):
        t = size * k / 4
        parts.append(line(x + t, top, x + t, top + size, FAINT, 3))
        parts.append(line(x, top + t, x + size, top + t, FAINT, 3))
    parts.append(f'<rect x="{x}" y="{top}" width="{size}" height="{size}" fill="none" stroke="{INK}" stroke-width="6"/>')
    # x between L and U, = between U and A
    cx, cy, r = (xs[0] + size + xs[1]) / 2, top + size / 2, 26
    parts.append(line(cx - r, cy - r, cx + r, cy + r, INK, 6))
    parts.append(line(cx - r, cy + r, cx + r, cy - r, INK, 6))
    cx = (xs[1] + size + xs[2]) / 2
    parts.append(line(cx - 32, cy - 14, cx + 32, cy - 14, INK, 6))
    parts.append(line(cx - 32, cy + 14, cx + 32, cy + 14, INK, 6))
    return svg(*parts)


def cell_averages():
    """Lecture 13: finite volumes. A smooth profile (gray) is replaced by one average per cell (black bars).
    Neighbor cells talk only through their interfaces: blue arrows are the fluxes through the walls."""
    P = mapper(0, 1, 0, 1.15, 120, 1080, 70, 560)
    q = lambda x: 0.18 + 0.75 * math.exp(-30 * (x - 0.45) ** 2)
    n = 8
    parts = [line(*P(0, 0), *P(1, 0), GRAY, 4)]
    parts.append(polyline([P(x, y) for x, y in sample(q, 0, 1)], GRAY, 5))
    for i in range(n + 1):
        x = i / n
        parts.append(line(*P(x, 0), *P(x, 1.02), FAINT, 4))
    for i in range(n):
        a, b = i / n, (i + 1) / n
        avg = sum(q(a + (b - a) * (k + 0.5) / 50) for k in range(50)) / 50
        parts.append(line(*P(a + 0.012, avg), *P(b - 0.012, avg), INK, 7))
    for i in range(1, n):
        x = i / n
        parts.append(arrow(*P(x - 0.035, 1.07), *P(x + 0.035, 1.07), BLUE, 5, 16))
    return svg(*parts)


def cfl_triangle():
    """Lecture 14: the CFL condition. Grid points (gray) in the x-t plane, the numerical domain of
    dependence of the upwind scheme (blue triangle) and the characteristic through the top point
    (black). The foot of the characteristic lies inside the triangle."""
    nx, nt = 9, 4
    P = mapper(0, nx - 1, 0, nt, 160, 1040, 90, 540)
    apex_i = nx - 2
    parts = [line(*P(0, 0), *P(nx - 1, 0), GRAY, 4)]
    tri = [P(apex_i, nt), P(apex_i - nt, 0), P(apex_i, 0)]
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in tri) + " Z"
    parts.append(f'<path d="{d}" fill="{BLUE}" fill-opacity="0.10" stroke="{BLUE}" stroke-width="6" stroke-linejoin="round"/>')
    nu = 0.75
    foot = apex_i - nu * nt
    parts.append(line(*P(foot, 0), *P(apex_i, nt), INK, 7))
    for n in range(nt + 1):
        for i in range(nx):
            inside = apex_i - (nt - n) <= i <= apex_i
            parts.append(dot(*P(i, n), 9, BLUE if inside else GRAY))
    parts.append(dot(*P(foot, 0), 13, INK))
    parts.append(dot(*P(apex_i, nt), 13, INK))
    return svg(*parts)


def limited_slopes():
    """Lecture 15: piecewise linear reconstruction. One average per cell (gray dots at the centers),
    a line through each average (black). Next to the jump and at the peak the minmod slope is zero,
    so those cells stay flat (blue)."""
    P = mapper(0, 10, 0, 1.15, 120, 1080, 80, 550)
    Q = [0.12, 0.26, 0.45, 0.66, 0.85, 0.72, 0.72, 0.14, 0.14, 0.14]
    mm = lambda a, b: 0.0 if a * b <= 0 else (a if abs(a) < abs(b) else b)
    parts = [line(*P(0, 0), *P(10, 0), GRAY, 4)]
    for i in range(11):
        parts.append(line(*P(i, 0), *P(i, 1.05), FAINT, 4))
    for i, q in enumerate(Q):
        back = q - Q[i - 1] if i > 0 else 0.0
        fwd = Q[i + 1] - q if i < len(Q) - 1 else 0.0
        s = mm(back, fwd)
        flat = s == 0.0 and 0 < i < 7
        parts.append(line(*P(i + 0.06, q - 0.44 * s), *P(i + 0.94, q + 0.44 * s), BLUE if flat else INK, 7))
        parts.append(dot(*P(i + 0.5, q), 10, GRAY))
    return svg(*parts)


def cg_vs_descent():
    """Week 8: level sets of a quadratic with a 2x2 SPD matrix (gray ellipses). Steepest descent zigzags
    toward the minimum (gray dashed); conjugate gradient gets there in two steps (blue)."""
    a, c, th = 1.0, 6.0, 0.28  # eigenvalues and rotation of the matrix
    co, si = math.cos(th), math.sin(th)
    A = [[a * co * co + c * si * si, (a - c) * co * si], [(a - c) * co * si, a * si * si + c * co * co]]
    mv = lambda v: [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]
    dt = lambda u, v: u[0] * v[0] + u[1] * v[1]
    P = mapper(-3.35, 3.35, -1.82, 1.82, 130, 1070, 60, 570)
    parts = []
    for level in (0.5, 1.6, 3.4, 5.8):
        pts = []
        for k in range(241):
            t = 2 * math.pi * k / 240
            u, v = math.sqrt(2 * level / a) * math.cos(t), math.sqrt(2 * level / c) * math.sin(t)
            pts.append(P(co * u - si * v, si * u + co * v))
        parts.append(polyline(pts, FAINT, 4))
    x0 = [-2.9, 0.25]
    # steepest descent with exact line search, b = 0, minimum at the origin
    x, path = x0[:], [P(*x0)]
    for _ in range(12):
        r = [-g for g in mv(x)]
        al = dt(r, r) / dt(r, mv(r))
        x = [x[0] + al * r[0], x[1] + al * r[1]]
        path.append(P(*x))
    parts.append(polyline(path, GRAY, 5, "12 10"))
    # conjugate gradient: two steps
    x = x0[:]
    r = [-g for g in mv(x)]
    p = r[:]
    cg = [P(*x)]
    for _ in range(2):
        Ap = mv(p)
        al = dt(r, r) / dt(p, Ap)
        x = [x[0] + al * p[0], x[1] + al * p[1]]
        rn = [r[0] - al * Ap[0], r[1] - al * Ap[1]]
        be = dt(rn, rn) / dt(r, r)
        p = [rn[0] + be * p[0], rn[1] + be * p[1]]
        r = rn
        cg.append(P(*x))
    parts.append(polyline(cg, BLUE, 7))
    parts.append(dot(*cg[1], r=9, fill=BLUE))
    parts.append(dot(*P(*x0), r=11, fill=INK))
    parts.append(dot(*P(0, 0), r=12, fill=BLUE))
    return svg(*parts)


def tvd_region():
    """Lecture 16: the flux-limiter function phi(theta). Axes (gray), the TVD region
    0 <= phi <= min(2 theta, 2) (light blue fill), the line phi = 1 of Lax-Wendroff (gray dashes,
    it leaves the region near theta = 0), and the MC limiter (blue) inside the region,
    through the point (1, 1)."""
    P = mapper(-0.6, 4.0, -0.25, 2.5, 140, 1060, 80, 550)
    parts = [line(*P(-0.6, 0), *P(4.0, 0), GRAY, 4), line(*P(0, -0.25), *P(0, 2.5), GRAY, 4)]
    region = [P(0, 0), P(1, 2), P(4.0, 2), P(4.0, 0)]
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in region) + " Z"
    parts.append(f'<path d="{d}" fill="{BLUE}" fill-opacity="0.08" stroke="{GRAY}" stroke-width="4" stroke-linejoin="round"/>')
    parts.append(polyline([P(-0.6, 1), P(4.0, 1)], GRAY, 5, dash="14 12"))
    mc = [P(-0.6, 0), P(0, 0), P(1 / 3, 2 / 3), P(3, 2), P(4.0, 2)]
    parts.append(polyline(mc, BLUE, 8))
    parts.append(dot(*P(1, 1), 13, INK))
    return svg(*parts)


def line_search():
    """Week 9: f along one search direction, g(alpha) = f(xi + alpha d), is an upward parabola.
    The level f(xi) (gray dashes), the descent part 0 < alpha < 2 alpha* below it (blue),
    the start (black dot), and the best step alpha* at the bottom (blue dot)."""
    P = mapper(-0.35, 2.35, -1.25, 0.62, 140, 1060, 70, 560)
    g = lambda a: a * a - 2 * a  # g(0) = 0, minimum -1 at a = 1, back to 0 at a = 2
    parts = [line(*P(-0.35, -1.25), *P(2.35, -1.25), FAINT, 4)]
    parts.append(polyline([P(-0.35, 0), P(2.35, 0)], GRAY, 5, "14 12"))
    parts.append(line(*P(1, -1.25), *P(1, -1), FAINT, 4))
    left = [P(-0.25 + 0.25 * k / 30, g(-0.25 + 0.25 * k / 30)) for k in range(31)]
    mid = [P(2 * k / 120, g(2 * k / 120)) for k in range(121)]
    right = [P(2 + 0.25 * k / 30, g(2 + 0.25 * k / 30)) for k in range(31)]
    parts.append(polyline(left, INK, 7))
    parts.append(polyline(right, INK, 7))
    parts.append(polyline(mid, BLUE, 8))
    parts.append(dot(*P(2, 0), 10, GRAY))
    parts.append(dot(*P(0, 0), 13, INK))
    parts.append(dot(*P(1, -1), 13, BLUE))
    return svg(*parts)


def burgers_characteristics():
    """Lecture 17: characteristics of Burgers' equation in the x-t plane. Data u0 = 0, then 1 on
    [-1.2, 0.6], then 0. Vertical lines where u = 0 (gray), lines of slope 1 where u = 1 (black),
    a fan opening from x = -1.2 (black, speeds 0..1), and the shock x = 0.6 + t/2 (blue) where the
    fast lines from the left run into the vertical lines from the right."""
    T = 1.6
    P = mapper(-2.2, 2.2, 0, T, 120, 1080, 70, 560)
    parts = [line(*P(-2.2, 0), *P(2.2, 0), GRAY, 4)]
    shock = lambda t: 0.6 + t / 2
    for x0 in (-2.0, -1.65):
        parts.append(line(*P(x0, 0), *P(x0, T), GRAY, 5))
    for k in range(7):  # fan from x = -1.2
        c = k / 6
        parts.append(line(*P(-1.2, 0), *P(-1.2 + c * T, T), INK, 5))
    for x0 in (-0.75, -0.3, 0.15):  # speed 1, until the shock (or the top)
        t_hit = min(T, (0.6 - x0) / 0.5)
        parts.append(line(*P(x0, 0), *P(x0 + t_hit, t_hit), INK, 5))
    for x0 in (1.0, 1.4, 1.8):  # speed 0, until the shock
        t_hit = min(T, (x0 - 0.6) * 2)
        parts.append(line(*P(x0, 0), *P(x0, t_hit), GRAY, 5))
    parts.append(line(*P(0.6, 0), *P(shock(T), T), BLUE, 9))
    parts.append(dot(*P(-1.2, 0), 12, INK))
    parts.append(dot(*P(0.6, 0), 12, BLUE))
    return svg(*parts)


def orthogonal_mesh():
    """Lecture 18: an admissible orthogonal triangle mesh. Gray lattice of acute triangles (nodes moved a
    little), one center per cell at the circumcenter (gray dots). One shared edge K|L in black, and the blue
    segment between the two centers, which crosses that edge at a right angle (two-point flux)."""
    rows, cols = 2, 6
    h = 240.0
    top = H / 2 + rows * h * math.sqrt(3) / 4
    def node(i, j):
        wob = 18.0 * math.sin(1.7 * i + 2.3 * j) if 0 < j < rows else 0.0
        wob_y = 12.0 * math.cos(2.1 * i - 1.3 * j) if 0 < j < rows else 0.0
        return (W / 2 + (i - 3) * h + 0.5 * (j - 1) * h + wob, top - j * h * math.sqrt(3) / 2 + wob_y)
    def cc(a, b, c):
        d = 2 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
        aa, bb, c2 = a[0] ** 2 + a[1] ** 2, b[0] ** 2 + b[1] ** 2, c[0] ** 2 + c[1] ** 2
        return ((aa * (b[1] - c[1]) + bb * (c[1] - a[1]) + c2 * (a[1] - b[1])) / d,
                (aa * (c[0] - b[0]) + bb * (a[0] - c[0]) + c2 * (b[0] - a[0])) / d)
    tris = []
    for j in range(rows):
        for i in range(cols):
            tris.append((node(i, j), node(i + 1, j), node(i, j + 1)))
            if i < cols - 1:
                tris.append((node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)))
    inside = lambda p: 60 <= p[0] <= W - 60 and 60 <= p[1] <= H - 60
    tris = [t for t in tris if all(inside(p) for p in t)]
    parts = []
    for a, b, c in tris:
        parts.append(polyline([a, b, c, a], GRAY, 4))
    centers = [cc(*t) for t in tris]
    for x, y in centers:
        parts.append(dot(x, y, 7, GRAY, BG, 3))
    # the highlighted pair: the two triangles that share the edge node(4,0)-node(3,1) edge
    K = (node(3, 0), node(4, 0), node(3, 1))
    L = (node(4, 0), node(4, 1), node(3, 1))
    xK, xL = cc(*K), cc(*L)
    parts.append(polyline([*K, K[0]], INK, 5))
    parts.append(polyline([*L, L[0]], INK, 5))
    parts.append(line(*node(4, 0), *node(3, 1), INK, 9))
    parts.append(line(*xK, *xL, BLUE, 8))
    parts.append(dot(*xK, 13, BLUE))
    parts.append(dot(*xL, 13, BLUE))
    return svg(*parts)


def gerschgorin_discs():
    """Week 10: Gerschgorin discs in the complex plane. The real axis (gray), two overlapping
    discs (black) that share two eigenvalues, one disc on its own (blue) with exactly one
    eigenvalue, and the eigenvalues as dots."""
    P = mapper(-4.6, 4.6, -2.4, 2.4, 60, 1140, 60, 570)
    sx = (P(1, 0)[0] - P(0, 0)[0])
    parts = [line(*P(-4.6, 0), *P(4.6, 0), GRAY, 4)]
    def disc(cx, r, color, fill_opacity):
        x, y = P(cx, 0)
        return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r * sx:.1f}" fill="{color}" fill-opacity="{fill_opacity}" '
                f'stroke="{color}" stroke-width="7"/>')
    parts.append(disc(-2.4, 1.9, INK, 0.0))
    parts.append(disc(0.3, 1.5, INK, 0.0))
    parts.append(disc(3.3, 1.15, BLUE, 0.08))
    for z in (-2.9, -0.2):
        parts.append(dot(*P(z, 0), 13, INK))
    parts.append(dot(*P(3.5, 0), 13, BLUE))
    return svg(*parts)


def hat_functions():
    """Lecture 19: piecewise linear finite elements. A row of nodes on the base line, the hat functions
    (gray, one of them blue), and a piecewise linear function built from them (black), which is straight
    between nodes and bends only at the nodes."""
    P = mapper(0, 8, -0.15, 3.2, 90, 1110, 70, 560)
    parts = [line(*P(0, 0), *P(8, 0), GRAY, 4)]
    for j in range(1, 8):
        color, width = (BLUE, 8) if j == 3 else (GRAY, 4)
        parts.append(polyline([P(j - 1, 0), P(j, 1), P(j + 1, 0)], color, width))
    vals = [0, 1.7, 2.6, 2.0, 2.4, 3.0, 2.3, 1.6, 0]
    parts.append(polyline([P(j, v) for j, v in enumerate(vals)], INK, 7))
    for j, v in enumerate(vals):
        parts.append(dot(*P(j, v), 11, INK))
        parts.append(dot(*P(j, 0), 8, GRAY, BG, 3))
    parts.append(dot(*P(3, 1), 12, BLUE))
    return svg(*parts)


def householder_mirror():
    """Week 11: a Householder reflection. A mirror line through the origin (black), a vector x
    (black arrow), and its mirror image Ux (blue arrow) lying on the first axis (gray).
    The gray dashes join the two tips; they cross the mirror at a right angle."""
    P = mapper(-1.45, 1.45, -0.62, 1.0, 140, 1060, 70, 560)
    t = math.radians(55)
    x = (math.cos(t), math.sin(t))
    ux = (-1.0, 0.0)
    m = (x[0] + ux[0], x[1] + ux[1])
    mn = math.hypot(*m)
    m = (m[0] / mn, m[1] / mn)
    parts = [line(*P(-1.45, 0), *P(1.45, 0), GRAY, 4)]
    parts.append(line(*P(-0.6 * m[0], -0.6 * m[1]), *P(1.0 * m[0], 1.0 * m[1]), INK, 7))
    parts.append(polyline([P(*x), P(*ux)], GRAY, 5, "14 12"))
    parts.append(arrow(*P(0, 0), *P(*x), INK, 7, 26))
    parts.append(arrow(*P(0, 0), *P(*ux), BLUE, 7, 26))
    parts.append(dot(*P(0, 0), 12, INK))
    return svg(*parts)


DRAWINGS = {
    "2026-10-03-numerical-analysis-week-1": rootfinding,
    "2026-10-06-numerical-pde-lecture-1": outward_normals,
    "2026-10-08-numerical-pde-lecture-2": two_point_bvp,
    "2026-10-10-numerical-analysis-week-2": runge,
    "2026-10-13-numerical-pde-lecture-3": five_point_stencil,
    "2026-10-15-numerical-pde-lecture-4": boundary_layer,
    "2026-10-17-numerical-analysis-week-3": cubic_spline,
    "2026-10-20-numerical-pde-lecture-5": convergence_order,
    "2026-10-22-numerical-pde-lecture-6": integral_view,
    "2026-10-24-numerical-analysis-week-4": gauss_quadrature,
    "2026-10-27-numerical-pde-lecture-7": rk2_midpoint,
    "2026-10-29-numerical-pde-lecture-8": tangent_exp,
    "2026-10-31-numerical-analysis-week-5": perturbed_fan,
    "2026-11-03-numerical-pde-lecture-9": stability_disk,
    "2026-11-05-numerical-pde-lecture-10": grid_eigenvectors,
    "2026-11-05-neural-operator-fno": conductors_in_box,
    "2026-11-06-pinn-01-decay": pinn_decay,
    "2026-11-07-numerical-analysis-week-6": rk4_region,
    "2026-11-09-pinn-02-poisson-1d": pinn_poisson_1d,
    "2026-11-10-numerical-pde-lecture-11": amplified_mode,
    "2026-11-11-pinn-03-oscillator": pinn_oscillator,
    "2026-11-12-numerical-pde-lecture-12": pushed_ellipse,
    "2026-11-17-numerical-pde-lecture-13": cell_averages,
    "2026-11-13-pinn-04-boundary-layer": pinn_boundary_layer,
    "2026-11-14-numerical-analysis-week-7": lu_factors,
    "2026-11-21-numerical-analysis-week-8": cg_vs_descent,
    "2026-11-16-pinn-05-heat": pinn_heat,
    "2026-11-18-pinn-06-advection": pinn_advection,
    "2026-11-20-pinn-07-wave": pinn_wave,
    "2026-11-23-pinn-08-fisher-kpp": pinn_fisher_kpp,
    "2026-11-25-pinn-09-poisson-2d": pinn_poisson_2d,
    "2026-11-27-pinn-10-l-shape": pinn_l_shape,
    "2026-11-30-pinn-11-heat-2d": pinn_heat_2d,
    "2026-12-02-pinn-12-klein-gordon": pinn_klein_gordon,
    "2026-12-04-pinn-13-kdv": pinn_kdv,
    "2026-11-19-numerical-pde-lecture-14": cfl_triangle,
    "2026-11-24-numerical-pde-lecture-15": limited_slopes,
    "2026-11-26-numerical-pde-lecture-16": tvd_region,
    "2026-11-28-numerical-analysis-week-9": line_search,
    "2026-12-01-numerical-pde-lecture-17": burgers_characteristics,
    "2026-12-03-numerical-pde-lecture-18": orthogonal_mesh,
    "2026-12-05-numerical-analysis-week-10": gerschgorin_discs,
    "2026-12-07-pinn-14-schrodinger": pinn_schrodinger,
    "2026-12-09-pinn-15-sine-gordon": pinn_sine_gordon,
    "2026-12-11-pinn-16-eikonal": pinn_eikonal,
    "2026-12-14-pinn-17-variable-diffusion": pinn_variable_diffusion,
    "2026-12-16-pinn-18-beam": pinn_beam,
    "2026-12-18-pinn-19-inverse-heat": pinn_inverse_heat,
    "2026-12-21-pinn-20-inverse-oscillator": pinn_inverse_oscillator,
    "2026-12-23-pinn-21-poiseuille": pinn_poiseuille,
    "2026-12-25-pinn-22-kovasznay": pinn_kovasznay,
    "2026-12-28-pinn-23-taylor-green": pinn_taylor_green,
    "2026-12-30-pinn-24-elasticity": pinn_elasticity,
    "2027-01-01-pinn-25-lotka-volterra": pinn_lotka_volterra,
    "2026-12-08-numerical-pde-lecture-19": hat_functions,
    "2026-12-12-numerical-analysis-week-11": householder_mirror,
    "2027-01-02-deeponet-review": deeponet_tiles,
}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for post_id, draw in DRAWINGS.items():
        (OUT / f"{post_id}.svg").write_text(draw(), encoding="utf-8")
        print(f"wrote {OUT / post_id}.svg")
