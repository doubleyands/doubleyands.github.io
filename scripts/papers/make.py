"""Line drawings for the papers on the home page, in the same style as the post thumbnails.

Writes public/papers/<name>.svg (1200 x 630). Run from the repository root:
python scripts/papers/make.py
"""

import math
import random
from pathlib import Path

W, H = 1200, 630
BG = "#f5f5f7"
INK = "#1d1d1f"
GRAY = "#aeaeb2"
FAINT = "#dcdce1"
BLUE = "#0066cc"
OUT = Path("public/papers")


def svg(*parts):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">\n'
        f'<rect width="{W}" height="{H}" fill="{BG}"/>\n' + "\n".join(parts) + "\n</svg>\n"
    )


def path(points, color=INK, width=6):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in points)
    return (
        f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
    )


def dot(x, y, r, fill):
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}"/>'


def arrow(x1, y, x2, color=BLUE, width=5, head=18):
    return path([(x1, y), (x2, y)], color, width) + path(
        [(x2 - head, y - head * 0.6), (x2, y), (x2 - head, y + head * 0.6)], color, width
    )


# Physics-Informed Perceiver IO: many collocation points -> a few latent tokens -> any query point
def pip_io():
    rng = random.Random(3)
    inputs = [(rng.uniform(110, 400), rng.uniform(110, 520)) for _ in range(70)]
    latents = [(600, 175 + 56 * i) for i in range(6)]
    queries = [(800 + 300 * t, 315 - 170 * math.sin(2 * math.pi * t) * math.exp(-1.2 * t)) for t in
               [i / 60 for i in range(61)]]
    picks = queries[::10]
    parts = []
    for i, (x, y) in enumerate(inputs):
        lx, ly = latents[i % len(latents)]
        parts.append(path([(x, y), (lx, ly)], FAINT, 2))
    for lx, ly in latents:
        for qx, qy in picks:
            parts.append(path([(lx, ly), (qx, qy)], "#9cc3ea", 2))
    parts.append(path(queries, INK, 6))
    parts += [dot(x, y, 7, GRAY) for x, y in inputs]
    parts += [dot(x, y, 15, BLUE) for x, y in latents]
    parts += [dot(x, y, 9, BLUE) for x, y in picks]
    return svg(*parts)


# MPU-PINN: train on a coarse set of points, then pass the weights to finer sets
def mpu_pinn():
    parts = []
    size = 250
    lefts = [95, 475, 855]
    top = (H - size) / 2
    for k, (left, n) in enumerate(zip(lefts, [4, 8, 16])):
        parts.append(
            f'<rect x="{left}" y="{top}" width="{size}" height="{size}" fill="none" '
            f'stroke="{INK}" stroke-width="5" rx="4"/>'
        )
        step = size / (n + 1)
        r = [9, 6, 4][k]
        for i in range(1, n + 1):
            for j in range(1, n + 1):
                parts.append(dot(left + i * step, top + j * step, r, BLUE if k == 0 else GRAY))
    parts.append(arrow(lefts[0] + size + 30, H / 2, lefts[1] - 30))
    parts.append(arrow(lefts[1] + size + 30, H / 2, lefts[2] - 30))
    return svg(*parts)


# Slope limiter embedding: a sharp transition without the overshoot
def limiter():
    xs = [i / 400 for i in range(401)]
    left, right, top, bottom = 120, 1080, 130, 500

    def px(x, y):
        return left + (right - left) * x, bottom - (bottom - top) * y

    exact = [px(x, 0.5 + 0.5 * math.tanh((x - 0.5) * 80)) for x in xs]

    def wiggly(x):
        s = 0.5 + 0.5 * math.tanh((x - 0.5) * 30)
        d = x - 0.5
        return s + 0.16 * math.sin(40 * d) * math.exp(-abs(d) * 9) * (1 if d > 0 else -1) * -1

    over = [px(x, wiggly(x)) for x in xs]
    return svg(
        path([(left, bottom + 40), (right, bottom + 40)], FAINT, 4),
        path(over, GRAY, 5),
        path(exact, BLUE, 7),
    )


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for name, draw in [("pip-io", pip_io), ("mpu-pinn", mpu_pinn), ("slope-limiter", limiter)]:
        (OUT / f"{name}.svg").write_text(draw(), encoding="utf-8")
        print(OUT / f"{name}.svg")
