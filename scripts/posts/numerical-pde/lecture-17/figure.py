"""Builds the two charts for the Lecture 17 post from experiment.json.

Chart 1 (part 1): Burgers' equation, jump 1.5 -> 0 at x = 0.2, time 0.6, 200 cells. Conservative upwind,
non-conservative upwind, and the exact cell averages (gray dashed).
Chart 2 (part 5): upwind for q_t + q_x = 0, 100 cells, nu = 0.5. Amplitude of a single Fourier mode
after one period, measured vs exp(-D w^2 t), on a log scale.
Writes HTML blocks with no blank lines to figure.html (one block per chart, separated by a line
"<!-- chart 2 -->"), so each can sit directly inside the Markdown post.
Same layout as scripts/posts/numerical-analysis/figure.py.

Run: python scripts/posts/numerical-pde/lecture-17/figure.py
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
          aria, caption, labels, head_fmt, val_fmt, table_every, y_map=lambda v: v, markers=False):
    x_lo, x_hi = x_range
    y_lo, y_hi = y_range

    def px(x):
        return LEFT + (RIGHT - LEFT) * (x - x_lo) / (x_hi - x_lo)

    def py(v):
        return TOP + (BOTTOM - TOP) * (y_hi - y_map(v)) / (y_hi - y_lo)

    names = list(series)
    svg = [f'<svg viewBox="0 0 {W} {H}" role="img" tabindex="0" aria-label="{escape(aria)}" class="viz-plot">']
    for value, text in y_ticks:
        y = py(value)
        svg.append(f'<line x1="{LEFT}" x2="{RIGHT}" y1="{y:.1f}" y2="{y:.1f}" class="viz-grid"/>')
        svg.append(f'<text x="{LEFT - 10}" y="{y + 4:.1f}" text-anchor="end" class="viz-tick">{text}</text>')
    for x in x_ticks:
        svg.append(f'<text x="{px(x):.1f}" y="{BOTTOM + 22}" text-anchor="middle" class="viz-tick">{x:g}</text>')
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


# ---- chart 1 ----
p = data["part1"]["profile"]
c1 = chart(
    xs=p["x"],
    series={"conservative": p["cons"], "non-conservative": p["noncons"], "exact": p["exact"]},
    colors={"conservative": "#2a78d6", "non-conservative": "#eb6834", "exact": GRAY},
    dashed={"exact"},
    x_range=(0, 1), y_range=(-0.15, 1.75),
    y_ticks=[(1.5, "1.5"), (1.0, "1"), (0.5, "0.5"), (0.0, "0")],
    x_ticks=[0, 0.2, 0.4, 0.6, 0.8, 1],
    x_title="x", y_title="u at time 0.6, 200 cells (start: 1.5 for x < 0.2, 0 after)",
    aria="Burgers' equation at time 0.6, starting from a jump from 1.5 to 0 at x = 0.2. The exact shock has moved to x = 0.65. "
         "The conservative scheme puts the jump at 0.65, spread over a few cells. The non-conservative scheme keeps the jump at 0.2: it never moves.",
    caption="Burgers' equation u_t + (u²/2)_x = 0 with a jump from 1.5 to 0 at x = 0.2, at time 0.6 (200 cells, time step at CFL number 0.5). "
            "The dashed gray line is the exact solution: a shock with speed 0.75. The table shows every fifth cell.",
    labels={"conservative": (0.66, 1.58, "start"), "non-conservative": (0.22, 0.75, "start")},
    head_fmt=lambda x: f"x = {x:.4f}", val_fmt=lambda v: f"{v:.4f}", table_every=5,
)

# ---- chart 2 ----
m = [r for r in data["part5"]["modes"] if r["k"] <= 14]
ks = [r["k"] for r in m]
c2 = chart(
    xs=ks,
    series={"measured (upwind)": [r["measured"] for r in m], "exp(−Dω²t)": [r["pde"] for r in m]},
    colors={"measured (upwind)": "#2a78d6", "exp(−Dω²t)": "#eb6834"},
    dashed=set(),
    x_range=(0.5, 14.5), y_range=(-9.5, 0.3), y_map=lambda v: math.log10(v),
    y_ticks=[(10.0 ** -e, "1" if e == 0 else f"10⁻{str(e).translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))}") for e in range(0, 10, 2)],
    x_ticks=[1, 2, 4, 6, 8, 10, 12, 14],
    x_title="k (mode sin 2πkx)", y_title="amplitude after one period (start: 1), log scale",
    aria="Amplitude of the mode sin 2 pi k x after one period with upwind, 100 cells, nu 0.5. It falls from 0.91 at k = 1 to 0.21 at k = 4 and 0.0017 at k = 8. "
         "The prediction exp(-D omega squared t) with D = 0.0025 lies on top for small k and is slightly too large for large k.",
    caption="Upwind for q_t + q_x = 0 on a periodic grid with 100 cells and ν = 0.5. Each run starts with one mode sin 2πkx and goes once around (200 steps). "
            "The blue line is the measured amplitude. The orange line is exp(−Dω²t) with ω = 2πk, t = 1 and D = Δx(1 − ν)/2 = 0.0025.",
    labels={"measured (upwind)": (10.9, 10 ** -6.0, "end"), "exp(−Dω²t)": (11.2, 10 ** -4.6, "start")},
    head_fmt=lambda k: f"k = {k}", val_fmt=lambda v: f"{v:.3e}", table_every=1, markers=True,
)

Path(__file__).with_name("figure.html").write_text(c1 + "\n<!-- chart 2 -->\n" + c2 + "\n", encoding="utf-8")
