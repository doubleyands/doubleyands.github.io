"""Builds the chart for the Lecture 19 post from experiment.json.

Part 2 of the experiment: 1D linear finite elements for -u'' = f with the same stiffness matrix and four
right sides (exact FE load, point value = finite differences, cell average = finite volumes, FE load with
Simpson's rule). Largest error at the nodes vs the number of elements N (log-log).
Writes one HTML block with no blank lines to figure.html, so it can sit directly inside the Markdown post.
Same layout as scripts/posts/numerical-analysis/figure.py.

Run: python scripts/posts/numerical-pde/lecture-19/figure.py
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


# ---- chart ----
Ns = data["Ns"]
p2 = data["part2"]
names = {"fe_exact": "FE load, exact integral", "fd_point": "point value (FD)",
         "fv_average": "cell average (FV)", "fe_simpson": "FE load, Simpson"}
order = ["fd_point", "fv_average", "fe_simpson", "fe_exact"]
palette = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
c1 = chart(
    xs=Ns,
    series={names[k]: p2[k] for k in order},
    colors={names[k]: c for k, c in zip(order, palette)},
    dashed=set(),
    x_range=(math.log2(3.4), math.log2(300)), x_map=lambda x: math.log2(x), x_ticks=Ns,
    y_range=(-16, 0), y_map=lambda v: math.log10(v),
    y_ticks=[(10.0 ** e, pow10(e)) for e in range(-16, 1, 2)],
    x_title="N (number of elements)", y_title="largest error at the nodes, log scale",
    aria="Largest nodal error for -u'' = f with u = e^(2x) sin(pi x), same tridiagonal matrix, four right sides. "
         "Point value and cell average fall like 1/N squared, from 1.4e-1 and 6.7e-2 at N = 4 to 3.3e-5 and 1.6e-5 at N = 256. "
         "The finite element load with Simpson's rule falls like 1/N to the fourth, from 3.3e-3 to 2.0e-10. "
         "With the exact finite element load the nodal error is at round-off level, 1e-15 to 1e-13.",
    caption="−u″ = f on (0, 1), u = 0 at both ends, exact solution u = e<sup>2x</sup> sin(πx). All four runs use the same matrix (1/h)·tridiag(−1, 2, −1). "
            "Only the right side b<sub>j</sub> differs. With the exact finite element load the nodal values are exact up to round-off. Log scale on both axes.",
    labels={names["fd_point"]: (64, 10 ** -2.4, "start"), names["fv_average"]: (32, 10 ** -4.1, "end"),
            names["fe_simpson"]: (32, 10 ** -7.4, "end"), names["fe_exact"]: (16, 10 ** -12.0, "start")},
    head_fmt=lambda n: f"N = {n}", val_fmt=lambda v: f"{v:.3e}", table_every=1, markers=True,
)

Path(__file__).with_name("figure.html").write_text(c1 + "\n", encoding="utf-8")
