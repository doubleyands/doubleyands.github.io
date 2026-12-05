"""Builds the chart for the post from eigen.json (Part D: power method, error of the eigenvalue estimate).

Writes one HTML block (legend, SVG, hover script, data table) with no blank
lines to figure.html, so it can sit directly inside the Markdown post.
Same layout as scripts/posts/numerical-analysis/figure.py.

Run: python scripts/posts/numerical-analysis/week-10/figure.py   (writes figure.html next to this file)
"""

import json
import math
from html import escape
from pathlib import Path

data = json.loads(Path(__file__).with_name("eigen.json").read_text(encoding="utf-8"))["part_d"]
LAST_IT = 120
ms = list(range(1, LAST_IT + 1))
# Aitken needs three estimates, so its first value is at m = 3
aitken = [None, None] + data["aitken"]

# Categorical slots 1-3 of the validated reference palette, in fixed order


def cut(values):
    """Stop a series at the first value below 1e-12: after that it is only rounding noise."""
    out = []
    for v in values:
        out.append(v)
        if v is not None and v < 1e-12:
            break
    return out


SERIES = [
    ("power method", cut(data["plain"][:LAST_IT]), "#2a78d6"),
    ("with translation b* = 4.25", cut(data["shifted"][:LAST_IT]), "#eb6834"),
    ("power method + Aitken", cut(aitken[:LAST_IT]), "#1baf7a"),
]
SHORT = ["power method", "translation", "Aitken"]
NAMES = [s[0] for s in SERIES]
COLORS = [s[2] for s in SERIES]

W, H = 680, 400
LEFT, RIGHT, TOP, BOTTOM = 64, 560, 30, 340
Y_TOP, Y_BOTTOM = 2, -14


def px(m):
    return LEFT + (RIGHT - LEFT) * (m - 1) / (LAST_IT - 1)


def py(v):
    value = min(max(math.log10(v), Y_BOTTOM), Y_TOP) if v > 0 else Y_BOTTOM
    return TOP + (BOTTOM - TOP) * (Y_TOP - value) / (Y_TOP - Y_BOTTOM)


def sci(value):
    if value is None:
        return "–"
    if 0.01 <= value < 1000:
        return f"{value:.3g}"
    mantissa, exponent = f"{value:.2e}".split("e")
    return f"{mantissa}e{int(exponent)}"


def power_label(exponent):
    if exponent == 0:
        return "1"
    return f'10<tspan dy="-0.5em" font-size="75%">{"−" if exponent < 0 else ""}{abs(exponent)}</tspan>'


svg = []
svg.append(
    f'<svg viewBox="0 0 {W} {H}" role="img" tabindex="0" '
    f'aria-label="Error of the dominant eigenvalue estimate against the step number m, on a log scale, for a 4 by 4 symmetric matrix with eigenvalues 10, 8, 2 and 0.5. The plain power method falls by a factor 0.8 per step and is at about 5e-11 after 120 steps. With the translation b star equal to 4.25 it falls by about 0.65 per step and reaches 1e-12 after 73 steps. Aitken extrapolation jumps around for the first dozen steps, then falls by about 0.64 per step." '
    f'class="viz-plot">'
)
for exponent in range(Y_TOP, Y_BOTTOM - 1, -2):
    y = py(10.0**exponent)
    svg.append(f'<line x1="{LEFT}" x2="{RIGHT}" y1="{y:.1f}" y2="{y:.1f}" class="viz-grid"/>')
    svg.append(f'<text x="{LEFT - 10}" y="{y + 4:.1f}" text-anchor="end" class="viz-tick">{power_label(exponent)}</text>')
for m in [1] + list(range(20, LAST_IT + 1, 20)):
    svg.append(f'<text x="{px(m):.1f}" y="{BOTTOM + 22}" text-anchor="middle" class="viz-tick">{m}</text>')
svg.append(f'<text x="{(LEFT + RIGHT) / 2:.1f}" y="{BOTTOM + 48}" text-anchor="middle" class="viz-axis-title">Step m</text>')
svg.append(f'<text x="{LEFT}" y="{TOP - 16}" class="viz-axis-title">Error |λ₁⁽ᵐ⁾ − λ₁|</text>')

ends = {}
for name, values, color in SERIES:
    points = [(px(m), py(v)) for m, v in zip(ms, values) if v is not None]
    path = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(points))
    svg.append(f'<path d="{path}" fill="none" stroke="{color}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>')
    x, y = points[-1]
    svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}" stroke="#ffffff" stroke-width="2"/>')
    ends[name] = (x, y)

# Direct labels at the end of each line
# (translation and Aitken end close together, so one label goes below and one above)
for name, label, dy in zip(NAMES, ["plain", "translation", "Aitken"], [0, 14, -10]):
    x, y = ends[name]
    svg.append(f'<text x="{x + 10:.1f}" y="{y + 4 + dy:.1f}" class="viz-label">{label}</text>')

svg.append(f'<line x1="0" x2="0" y1="{TOP}" y2="{BOTTOM}" class="viz-crosshair" visibility="hidden"/>')
svg.append("</svg>")

rows = [[sci(values[i]) if i < len(values) else "rounding" for _, values, _ in SERIES] for i in range(len(ms))]
TABLE_M = [1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 100, 120]
legend = "".join(
    f'<span class="viz-key"><span class="viz-swatch" style="background:{color}"></span>{escape(name)}</span>'
    for name, _, color in SERIES
)
table_head = "<tr><th>m</th>" + "".join(f"<th>{escape(name)}</th>" for name in NAMES) + "</tr>"
table_body = "".join(
    "<tr><td>" + str(m) + "</td>" + "".join(f"<td>{v}</td>" for v in rows[ms.index(m)]) + "</tr>" for m in TABLE_M
)

script = (
    "<script>(() => {"
    "const fig = document.currentScript.closest('figure');"
    "const svg = fig.querySelector('svg');"
    "const line = svg.querySelector('.viz-crosshair');"
    "const tip = fig.querySelector('.viz-tooltip');"
    f"const names = {json.dumps(SHORT, ensure_ascii=False)}; const colors = {json.dumps(COLORS)};"
    f"const rows = {json.dumps(rows)}; const ms = {json.dumps(ms)};"
    f"const width = {W}, last = ms.length - 1;"
    f"const xs = {json.dumps([round(px(m), 1) for m in ms])};"
    "let current = -1;"
    "const show = (k) => {"
    " k = Math.max(0, Math.min(last, k)); current = k;"
    " const x = xs[k];"
    " line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible');"
    " tip.replaceChildren();"
    " const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = 'm = ' + ms[k]; tip.append(head);"
    " names.forEach((name, i) => {"
    "  const row = document.createElement('div'); row.className = 'viz-tooltip-row';"
    "  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];"
    "  const value = document.createElement('strong'); value.textContent = rows[k][i];"
    "  const label = document.createElement('span'); label.textContent = name;"
    "  row.append(key, value, label); tip.append(row);"
    " });"
    " const box = svg.getBoundingClientRect(), frame = fig.getBoundingClientRect();"
    " const xp = box.left - frame.left + x * box.width / width;"
    " tip.hidden = false;"
    " const room = frame.width - tip.offsetWidth - 8;"
    " tip.style.left = Math.max(0, Math.min(room, xp + 12)) + 'px';"
    " tip.style.top = (box.top - frame.top + 8) + 'px';"
    "};"
    "const hide = () => { line.setAttribute('visibility', 'hidden'); tip.hidden = true; current = -1; };"
    "svg.addEventListener('pointermove', (event) => {"
    " const box = svg.getBoundingClientRect();"
    " const x = (event.clientX - box.left) * width / box.width;"
    " let best = 0; xs.forEach((v, i) => { if (Math.abs(v - x) < Math.abs(xs[best] - x)) best = i; }); show(best);"
    "});"
    "svg.addEventListener('pointerleave', hide);"
    "svg.addEventListener('focus', () => show(current < 0 ? 0 : current));"
    "svg.addEventListener('blur', hide);"
    "svg.addEventListener('keydown', (event) => {"
    " if (event.key === 'ArrowRight') { show(current + 1); event.preventDefault(); }"
    " if (event.key === 'ArrowLeft') { show(current - 1); event.preventDefault(); }"
    " if (event.key === 'Escape') hide();"
    "});"
    "})();</script>"
)

parts = [
    '<figure class="viz">',
    f'<div class="viz-legend">{legend}</div>',
    '<div class="viz-frame">',
    "".join(svg),
    '<div class="viz-tooltip" hidden></div>',
    "</div>",
    "<figcaption>Error of the estimate of the largest eigenvalue (λ₁ = 10) for a 4 × 4 symmetric matrix with eigenvalues 10, 8, 2, 0.5, start z⁽⁰⁾ = (1, 1, 1, 1), on a log scale. "
    "A line stops when the error drops below 10<sup>−12</sup>; after that only rounding is left (\"rounding\" in the table). Aitken needs three estimates, so it starts at m = 3. "
    "Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>",
    "<details class=\"viz-table\"><summary>Show the numbers</summary>"
    f"<table><thead>{table_head}</thead><tbody>{table_body}</tbody></table></details>",
    script,
    "</figure>",
]
Path(__file__).with_name("figure.html").write_text("\n".join(parts) + "\n", encoding="utf-8")
