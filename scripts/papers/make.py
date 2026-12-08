"""Line drawing for a paper that has no public figure yet (the one under revision).
The other papers use Fig. 1 of the paper itself (public/papers/*.webp).

Writes public/papers/<name>.svg (1200 x 630). Run from the repository root:
python scripts/papers/make.py
"""

import math
from pathlib import Path

W, H = 1200, 630
BG = "#ffffff"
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
    for name, draw in [("slope-limiter", limiter)]:
        (OUT / f"{name}.svg").write_text(draw(), encoding="utf-8")
        print(OUT / f"{name}.svg")
