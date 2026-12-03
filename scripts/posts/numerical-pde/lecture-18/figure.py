"""Builds the two charts for the Lecture 18 post from experiment.json.

Chart 1 (part 1a): 1D, -u'' = f with a jump in f at x = 1/3. Largest error at the cell centers vs the
number of cells N, for the point value f(x_i) and for the cell average on the right side (log-log).
Chart 2 (part 2): 2D two-point flux scheme on a perturbed triangle mesh of a rhombus. L2 error vs the
number of divisions n per side, cell centers at the circumcenter or at the centroid (log-log).
Writes HTML blocks with no blank lines to figure.html (one block per chart, separated by a line
"<!-- chart 2 -->"), so each can sit directly inside the Markdown post.
Same layout as scripts/posts/numerical-analysis/figure.py.

Run: python scripts/posts/numerical-pde/lecture-18/figure.py
"""

import json
import math
from html import escape
from pathlib import Path

data = json.loads(Path(__file__).with_name("experiment.json").read_text(encoding="utf-8"))

W, H = 680, 400
LEFT, RIGHT, TOP, BOTTOM = 64, 560, 30, 340
GRAY = "#8e8e93"


def chart(*, xs, series, colors, dashed, x_range, y_range, y_ticks, x_ticks, x_title, y_title,
          aria, caption, labels, head_fmt, val_fmt, table_every, y_map=lambda v: v, markers=False, x_map=lambda x: x, x_tick_text=None):
    x_lo, x_hi = x_range
    y_lo, y_hi = y_range

    def px(x):
        return LEFT + (RIGHT - LEFT) * (x_map(x) - x_lo) / (x_hi - x_lo)

    def py(v):
        return TOP + (BOTTOM - TOP) * (y_hi - y_map(v)) / (y_hi - y_lo)

    names = list(series)
    svg = [f'<svg viewBox="0 0 {W} {H}" role="img" tabindex="0" aria-label="{escape(aria)}" class="viz-plot">']
    for value, text in y_ticks:
        y = py(value)
        svg.append(f'<line x1="{LEFT}" x2="{RIGHT}" y1="{y:.1f}" y2="{y:.1f}" class="viz-grid"/>')
        svg.append(f'<text x="{LEFT - 10}" y="{y + 4:.1f}" text-anchor="end" class="viz-tick">{text}</text>')
    for x in x_ticks:
        text = x_tick_text(x) if x_tick_text else f"{x:g}"
        svg.append(f'<text x="{px(x):.1f}" y="{BOTTOM + 22}" text-anchor="middle" class="viz-tick">{text}</text>')
    svg.append(f'<text x="{(LEFT + RIGHT) / 2:.1f}" y="{BOTTOM + 48}" text-anchor="middle" class="viz-axis-title">{escape(x_title)}</text>')
    svg.append(f'<text x="{LEFT}" y="{TOP - 16}" class="viz-axis-title">{escape(y_title)}</text>')
    for name in names:
        path = " ".join(f"{'M' if n == 0 else 'L'}{px(x):.1f},{py(v):.1f}" for n, (x, v) in enumerate(zip(xs, series[name])))
        if name in dashed:
            svg.append(f'<path d="{path}" fill="none" stroke="{colors[name]}" stroke-width="1.5" stroke-dasharray="4 4"/>')
        else:
            svg.append(f'<path d="{path}" fill="none" stroke="{colors[name]}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>')
            if markers:
                for x, v in zip(xs, series[name]):
                    svg.append(f'<circle cx="{px(x):.1f}" cy="{py(v):.1f}" r="3" fill="{colors[name]}"/>')
    for name, (x, y, anchor) in labels.items():
        svg.append(f'<text x="{px(x):.1f}" y="{py(y):.1f}" text-anchor="{anchor}" class="viz-label">{escape(name)}</text>')
    svg.append(f'<line x1="0" x2="0" y1="{TOP}" y2="{BOTTOM}" class="viz-crosshair" visibility="hidden"/>')
    svg.append("</svg>")

    rows = [[val_fmt(series[name][i]) for name in names] for i in range(len(xs))]
    heads = [head_fmt(x) for x in xs]
    script = (
        "<script>(() => {"
        "const fig = document.currentScript.closest('figure');"
        "const svg = fig.querySelector('svg');"
        "const line = svg.querySelector('.viz-crosshair');"
        "const tip = fig.querySelector('.viz-tooltip');"
        f"const names = {json.dumps(names)}; const colors = {json.dumps([colors[n] for n in names])};"
        f"const rows = {json.dumps(rows)}; const heads = {json.dumps(heads)};"
        f"const xs = {json.dumps([round(px(x), 1) for x in xs])}; const steps = {len(xs) - 1}, width = {W};"
        "let current = -1;"
        "const show = (n) => {"
        " n = Math.max(0, Math.min(steps, n)); current = n;"
        " const x = xs[n];"
        " line.setAttribute('x1', x); line.setAttribute('x2', x); line.setAttribute('visibility', 'visible');"
        " tip.replaceChildren();"
        " const head = document.createElement('div'); head.className = 'viz-tooltip-head'; head.textContent = heads[n]; tip.append(head);"
        " names.forEach((name, i) => {"
        "  const row = document.createElement('div'); row.className = 'viz-tooltip-row';"
        "  const key = document.createElement('span'); key.className = 'viz-swatch'; key.style.background = colors[i];"
        "  const value = document.createElement('strong'); value.textContent = rows[n][i];"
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
    legend = "".join(
        f'<span class="viz-key"><span class="viz-swatch" style="background:{colors[n]}"></span>{escape(n)}</span>' for n in names)
    table_head = f"<tr><th>{escape(x_title)}</th>" + "".join(f"<th>{escape(n)}</th>" for n in names) + "</tr>"
    table_body = "".join(
        f"<tr><td>{escape(head_fmt(xs[i]).split('= ')[-1])}</td>" + "".join(f"<td>{v}</td>" for v in rows[i]) + "</tr>"
        for i in range(len(xs)) if i % table_every == 0)
    parts = [
        '<figure class="viz">',
        f'<div class="viz-legend">{legend}</div>',
        '<div class="viz-frame">',
        "".join(svg),
        '<div class="viz-tooltip" hidden></div>',
        "</div>",
        f"<figcaption>{caption} Hover over the chart, or focus it and use the arrow keys, to read the values.</figcaption>",
        "<details class=\"viz-table\"><summary>Show the numbers</summary>"
        f"<table><thead>{table_head}</thead><tbody>{table_body}</tbody></table></details>",
        script,
        "</figure>",
    ]
    return "\n".join(parts)



def pow10(e):
    return "1" if e == 0 else "10" + str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


# ---- chart 1 ----
rows = data["part1"]["jump"]["rows"]
Ns = [r["N"] for r in rows]
c1 = chart(
    xs=Ns,
    series={"point value f(xᵢ)": [r["point"]["max_err"] for r in rows],
            "cell average": [r["average"]["max_err"] for r in rows]},
    colors={"point value f(xᵢ)": "#2a78d6", "cell average": "#eb6834"},
    dashed=set(),
    x_range=(math.log2(8), math.log2(800)), x_map=lambda x: math.log2(x), x_ticks=Ns,
    y_range=(-7, -1.7), y_map=lambda v: math.log10(v),
    y_ticks=[(10.0 ** e, pow10(e)) for e in range(-7, -1)],
    x_title="N (number of cells)", y_title="largest error at the cell centers, log scale",
    aria="Largest error for -u'' = f with a jump in f at x = 1/3. With the point value on the right side the error falls like 1/N, "
         "from 6.9e-3 at N = 10 to 1.2e-4 at N = 640. With the cell average it falls like 1/N squared, from 1.2e-3 to 3.1e-7.",
    caption="−u″ = f on (0, 1) with u = 0 at both ends, f = 1 for x < 1/3 and 0 after. Both runs use the same matrix. "
            "Only the right side differs: the value of f at the cell center (blue, finite differences) or the average of f over the cell (orange, finite volumes). Log scale on both axes.",
    labels={"point value f(xᵢ)": (200, 10 ** -2.8, "start"), "cell average": (150, 10 ** -5.75, "end")},
    head_fmt=lambda n: f"N = {n}", val_fmt=lambda v: f"{v:.3e}", table_every=1, markers=True,
)

# ---- chart 2 ----
cc, ce = data["part2"]["circumcenter"], data["part2"]["centroid"]
ns = [r["n"] for r in cc]
c2 = chart(
    xs=ns,
    series={"circumcenter": [r["l2_err"] for r in cc], "centroid": [r["l2_err"] for r in ce]},
    colors={"circumcenter": "#2a78d6", "centroid": "#eb6834"},
    dashed=set(),
    x_range=(math.log2(6.5), math.log2(80)), x_map=lambda x: math.log2(x), x_ticks=ns,
    x_tick_text=lambda n: f"{n} ({2 * n * n} cells)",
    y_range=(-4.3, -1.7), y_map=lambda v: math.log10(v),
    y_ticks=[(10.0 ** e, pow10(e)) for e in range(-4, -1)],
    x_title="n (divisions per side)", y_title="L² error at the cell centers, log scale",
    aria="L2 error of the two-point flux scheme on a perturbed triangle mesh. With circumcenters the error falls by four each time n doubles, "
         "from 6.4e-3 at n = 8 to 1.0e-4 at n = 64. With centroids it falls only by about two, from 1.0e-2 to 8.8e-4.",
    caption="−Δu = f on a rhombus (angles 60° and 120°) with u = 0 on the boundary and a polynomial exact solution with max u = 1. "
            "The mesh is a triangle lattice with the inner nodes moved at random by up to 10% of h; all angles stay below 78°. "
            "Same two-point flux formula, two choices of the cell center. Log scale on both axes.",
    labels={"circumcenter": (40, 10 ** -3.85, "end"), "centroid": (40, 10 ** -2.75, "start")},
    head_fmt=lambda n: f"n = {n}", val_fmt=lambda v: f"{v:.3e}", table_every=1, markers=True,
)

Path(__file__).with_name("figure.html").write_text(c1 + "\n<!-- chart 2 -->\n" + c2 + "\n", encoding="utf-8")
