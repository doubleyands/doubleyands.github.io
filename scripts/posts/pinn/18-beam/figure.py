"""Numbers and charts for the Problem 18 post, from results/*.json (standard library only).

Prints the summary table and writes four HTML blocks (legend, SVG, hover script, data
table, no blank lines) that sit directly inside the Markdown post:
  fig-solution.html  the exact deflection u and its derivatives u'' (bending moment) and u''' (shear)
  fig-training.html  relative L2 error during training (median of 5 seeds) per weighting
  fig-error.html     pointwise error |u - exact| over x (seed 0)
  fig-weights.html   RBA and BRDR weights of the equation points (seed 0), divided by their mean
Copied from 04-boundary-layer/figure.py; the parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/18-beam/figure.py
"""

import json
import math
import statistics as st
from html import escape
from pathlib import Path

HERE = Path(__file__).parent
RES = HERE / "results"
METHODS = ["ntk", "rba", "brdr"]
LABEL = {"ntk": "NTK", "rba": "RBA", "brdr": "BRDR"}
COLOR = {"ntk": "#2a78d6", "rba": "#eb6834", "brdr": "#1baf7a"}  # fixed for the whole series
# PROBLEM: three gray series for the solution chart (the exact solution is gray and dashed in the series)
LABEL.update({"exact": "u", "u2": "u″", "u3": "u‴"})
COLOR.update({"exact": "#6e6e73", "u2": "#aeaeb2", "u3": "#8e8e93"})
DASH = {"exact": "6 4", "u3": "2 3"}
SEEDS = range(5)

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
x = [row[0] for row in ref["x"]]
u = [row[0] for row in ref["u"]]
u_rms = math.sqrt(st.mean(v * v for v in u))

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def decade(k):
    return {0: "1", 1: "10"}.get(k, "10" + str(k).translate(SUP))


def sci(v):
    if v == 0:
        return "0"
    e = math.floor(math.log10(abs(v)))
    return f"{v / 10 ** e:.2f}×10{str(e).translate(SUP)}" if not -2 <= e <= 2 else f"{v:.3g}"


# --- summary table ---
def adam_end(r):
    return [h for h in r["history"] if h["phase"] == "adam"][-1]


def first_below(r, level):
    return next((h["step"] for h in r["history"] if h["step"] > 0 and h["error"][0] < level), None)


def lbfgs_stall(r):
    """The first L-BFGS log after which the error no longer changes (to 3 digits)."""
    lb = [h for h in r["history"] if h["phase"] == "lbfgs"]
    last = f"{lb[-1]['error'][0]:.3g}"
    return next(h["step"] - r["train"]["adam"] for h in lb if f"{h['error'][0]:.3g}" == last)


summary = {}
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  # PROBLEM: Adam stalls for NTK; residuals and weights per term
                  "final": fin, "adam": ad,
                  "adam_best": [min((h["error"][0], h["step"]) for h in r["history"] if h["phase"] == "adam") for r in runs[m]],
                  "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                  "first_below_0.001": [first_below(r, 0.001) for r in runs[m]],
                  "mse_start": [r["history"][0]["mse"] for r in runs[m]],
                  "mse_adam_end": [adam_end(r)["mse"] for r in runs[m]],
                  "mse_final": [r["history"][-1]["mse"] for r in runs[m]],
                  "lbfgs_stall": [lbfgs_stall(r) for r in runs[m]],
                  "weights_1000": [r["history"][10]["weights"] for r in runs[m]],
                  "weights_end": [r["history"][-1]["weights"] for r in runs[m]]}
    s = summary[m]
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.0f}x  {s['status']}")
    for i in SEEDS:
        g = lambda d: {k: f"{v:.1e}" for k, v in d.items()}
        print(f"      s{i} final {s['final'][i]:.2e}  adam {s['adam'][i]:.2e}  best in Adam {s['adam_best'][i][0]:.2e}"
              f" at {s['adam_best'][i][1]}  <0.01 at {s['first_below_0.01'][i]}  <0.001 at {s['first_below_0.001'][i]}"
              f"  L-BFGS flat after {s['lbfgs_stall'][i]}")
        print(f"         mse start {g(s['mse_start'][i])}  Adam end {g(s['mse_adam_end'][i])}  final {g(s['mse_final'][i])}")
        print(f"         weights step 1000 {s['weights_1000'][i]}  end {s['weights_end'][i]}")
print(f"RMS of u on the test grid: {u_rms:.4f}, tip deflection {u[-1]:.4f}")
for a in METHODS:  # do the 5-seed ranges overlap?
    for b in METHODS:
        if a < b:
            sa, sb = summary[a], summary[b]
            print(f"{LABEL[a]}–{LABEL[b]} ranges overlap: {sa['min'] <= sb['max'] and sb['min'] <= sa['max']}")
(HERE / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")


# --- one line chart, same layout and hover as the earlier posts ---
def line_chart(xs, series, *, logy, y_range, x_ticks, y_ticks, x_title, y_title, aria, caption,
               heads, fmt, vlines=(), table_every=1):
    W, H = 680, 400
    L, R, T, B = 72, 560, 30, 340
    x0, x1 = xs[0], xs[-1]
    y0, y1 = (math.log10(y_range[0]), math.log10(y_range[1])) if logy else y_range

    def px(x):
        return L + (R - L) * (x - x0) / (x1 - x0)

    def py(v):
        v = math.log10(max(v, 1e-300)) if logy else v
        v = min(max(v, y0), y1)
        return T + (B - T) * (y1 - v) / (y1 - y0)

    svg = [f'<svg viewBox="0 0 {W} {H}" role="img" tabindex="0" aria-label="{escape(aria)}" class="viz-plot">']
    for v, text in y_ticks:
        y = py(v)
        svg.append(f'<line x1="{L}" x2="{R}" y1="{y:.1f}" y2="{y:.1f}" class="viz-grid"/>')
        svg.append(f'<text x="{L - 10}" y="{y + 4:.1f}" text-anchor="end" class="viz-tick">{text}</text>')
    for v, text in x_ticks:
        svg.append(f'<text x="{px(v):.1f}" y="{B + 22}" text-anchor="middle" class="viz-tick">{text}</text>')
    for v, text in vlines:
        x = px(v)
        svg.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{T}" y2="{B}" class="viz-leader" stroke-dasharray="4 4"/>')
        svg.append(f'<text x="{x + 6:.1f}" y="{T + 14}" class="viz-label">{escape(text)}</text>')
    svg.append(f'<text x="{(L + R) / 2:.1f}" y="{B + 48}" text-anchor="middle" class="viz-axis-title">{escape(x_title)}</text>')
    svg.append(f'<text x="{L}" y="{T - 16}" class="viz-axis-title">{escape(y_title)}</text>')
    names = list(series)
    for name in names:
        ys = series[name]
        path = " ".join(f"{'M' if i == 0 else 'L'}{px(x):.1f},{py(y):.1f}" for i, (x, y) in enumerate(zip(xs, ys)))
        svg.append(f'<path d="{path}" fill="none" stroke="{COLOR[name]}" stroke-width="2" '
                   f'stroke-linejoin="round" stroke-linecap="round"'
                   + (f' stroke-dasharray="{DASH[name]}"' if name in DASH else "") + "/>")
    # direct labels at the right end, pushed apart so they never overlap
    ys_label = sorted((py(series[n][-1]) + 4, n) for n in names)
    for i in range(1, len(ys_label)):
        if ys_label[i][0] - ys_label[i - 1][0] < 15:
            ys_label[i] = (ys_label[i - 1][0] + 15, ys_label[i][1])
    for y, name in ys_label:
        svg.append(f'<text x="{R + 10}" y="{y:.1f}" class="viz-label">{LABEL[name]}</text>')
    svg.append(f'<line x1="0" x2="0" y1="{T}" y2="{B}" class="viz-crosshair" visibility="hidden"/>')
    svg.append("</svg>")

    rows = [[fmt(series[n][i]) for n in names] for i in range(len(xs))]
    legend = "".join(f'<span class="viz-key"><span class="viz-swatch" style="background:{COLOR[n]}"></span>{LABEL[n]}</span>'
                     for n in names)
    table_head = "<tr><th></th>" + "".join(f"<th>{LABEL[n]}</th>" for n in names) + "</tr>"
    table_body = "".join(f"<tr><td>{escape(heads[i])}</td>" + "".join(f"<td>{v}</td>" for v in rows[i]) + "</tr>"
                         for i in range(0, len(xs), table_every))
    script = (
        "<script>(() => {"
        "const fig = document.currentScript.closest('figure');"
        "const svg = fig.querySelector('svg');"
        "const line = svg.querySelector('.viz-crosshair');"
        "const tip = fig.querySelector('.viz-tooltip');"
        f"const names = {json.dumps([LABEL[n] for n in names])}; const colors = {json.dumps([COLOR[n] for n in names])};"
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
    parts = ['<figure class="viz">', f'<div class="viz-legend">{legend}</div>', '<div class="viz-frame">', "".join(svg),
             '<div class="viz-tooltip" hidden></div>', "</div>", f"<figcaption>{escape(caption)}</figcaption>",
             f'<details class="viz-table"><summary>Show the numbers</summary><table><thead>{table_head}</thead>'
             f"<tbody>{table_body}</tbody></table></details>", script, "</figure>"]
    return "\n".join(parts) + "\n"


def log_ticks(lo, hi):
    return [(10.0 ** k, decade(k)) for k in range(round(math.log10(lo)), round(math.log10(hi)) + 1)]


# --- 1. the exact deflection, bending moment and shear ---  PROBLEM: cantilever beam
X_TICKS = [(v, f"{v:g}") for v in (0, 0.2, 0.4, 0.6, 0.8, 1)]
u2 = [(1 - v) ** 2 / 2 for v in x]  # u'' = (1 - x)^2 / 2
u3 = [v - 1 for v in x]  # u''' = x - 1
html = line_chart(
    x, {"u2": u2, "exact": u, "u3": u3}, logy=False, y_range=(-1, 0.5),
    x_ticks=X_TICKS, y_ticks=[(v, f"{v:g}") for v in (-1, -0.5, 0, 0.5)], x_title="x",
    y_title="Exact deflection u and its derivatives u″ and u‴",
    aria="The exact solution on [0, 1]. The deflection u, dashed, starts at 0 with zero slope at x = 0 and "
         "rises smoothly to 0.125 at x = 1. The second derivative u'' falls from 0.5 at x = 0 to 0 at x = 1. "
         "The third derivative u''' is a straight line from -1 at x = 0 to 0 at x = 1.",
    caption="The exact deflection u (dashed) and two of its derivatives: u″ = (1 − x)²/2 is the bending moment and "
            "u‴ = x − 1 is the shear force (with EI = 1). Both are 0 at the free end x = 1. The predictions of "
            "all three methods (seed 0) lie on the dashed line (the largest gap is 2.0×10⁻⁵), so they are not "
            "drawn. Hover or use the arrow keys to read the values.",
    heads=[f"x = {v:.3f}" for v in x], fmt=lambda v: f"{v:.4f}", table_every=50,
)
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")
gap = {m: max(abs(p - e) for p, e in zip(runs[m][0]["prediction"], u)) for m in METHODS}
print("largest gap, seed 0:", {m: f"{v:.2e}" for m, v in gap.items()})
assert max(gap.values()) < 2.05e-5

# --- 2. training curves: median over seeds at each logged step ---
steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
# Adam makes the error jump up and down; a rolling median over 11 logs (about 1,000 steps) shows the trend.
# The L-BFGS part is shown as it is.
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for m in METHODS:
    print(f"{LABEL[m]} smoothed median every 2k:", " ".join(f"{steps[i]}:{med[m][i]:.2g}" for i in range(0, len(steps), 20)),
          "| min", f"{min(med[m][:n_adam]):.2g}", "| end", f"{med[m][-1]:.2g}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria="Median relative L2 error of the PINN for the cantilever beam during training, on a log scale, for NTK, "
         "RBA and BRDR weighting. NTK stays between about 0.2 and 0.7 for all 20,000 Adam steps and then drops to "
         "about 1e-4 in the first 200 L-BFGS iterations. BRDR drops below 0.05 by step 4,000 and then slowly to "
         "about 2.5e-4 at the end of Adam. RBA stays near 0.8 until about step 7,000, then drops, and jumps "
         "between about 3e-5 and 0.07 for the rest of Adam. After L-BFGS, RBA and BRDR are near 2e-5 and NTK near 1e-4.",
    caption="Median over 5 seeds of the relative L2 error on 501 test points, logged every 100 steps. In the "
            "Adam part, the line is a rolling median over about 1,000 steps: the raw error jumps up and down "
            "from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, or "
            "focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 3. pointwise error of seed 0 over x ---
sgn = {m: [p - e for p, e in zip(runs[m][0]["prediction"], u)] for m in METHODS}
err = {m: [abs(v) for v in sgn[m]] for m in METHODS}
for m in METHODS:  # PROBLEM: the error is close to a fixed fraction of u
    e2 = [v * v for v in err[m]]
    i_max = max(range(len(x)), key=lambda i: err[m][i])
    ratio = [sgn[m][j] / u[j] for j in (50, 125, 250, 375, 450, 500)]
    print(f"{LABEL[m]} seed 0: max error {err[m][i_max]:.2e} at x = {x[i_max]:.3f}, tip {runs[m][0]['prediction'][-1]:.7f}"
          f" (error {sgn[m][-1]:.1e}), share of squared error in x > 0.5: "
          f"{sum(v for xi, v in zip(x, e2) if xi > 0.5) / sum(e2):.2f}, sign changes "
          f"{sum(1 for a, b in zip(sgn[m], sgn[m][1:]) if a * b < 0)}, (u_theta - u)/u at x = 0.1, 0.25, 0.5, 0.75, "
          f"0.9, 1: {', '.join(f'{v:.2e}' for v in ratio)}")
all_err = sorted(e for v in err.values() for e in v)
lo = 10.0 ** math.floor(math.log10(max(1e-12, all_err[len(all_err) // 20])))  # 5th percentile; deeper dips are cut
hi = 10.0 ** math.ceil(math.log10(all_err[-1]))
html = line_chart(
    x, err, logy=True, y_range=(lo, hi), x_ticks=X_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="x", y_title="Pointwise error |uθ(x) − u(x)|, seed 0",
    aria="Pointwise error of the trained PINN against the exact solution over x from 0 to 1, on a log scale, "
         "for NTK, RBA and BRDR weighting, seed 0. All three errors are near 0 at the clamped end x = 0 and grow "
         "smoothly toward the free end. At x = 1 they are 2.0e-5 for NTK, 7.0e-6 for RBA and 1.0e-6 for BRDR. "
         "NTK is highest over the whole beam and BRDR lowest.",
    caption="Error of the final network (seed 0) at the 501 test points. The bottom of the chart is cut at the "
            "5th percentile of all errors, so the values right next to x = 0 are below it. Hover or use the "
            "arrow keys to read the values.",
    heads=[f"x = {v:.3f}" for v in x], fmt=sci, table_every=50,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 4. point weights of RBA and BRDR, seed 0 ---
W_METHODS = ["rba", "brdr"]
pw = {}
for m in W_METHODS:
    p = runs[m][0]["point_weights"]["pde"]
    pairs = sorted(zip((q[0] for q in p["x"]), p["w"]))
    mean_w = st.mean(w for _, w in pairs)
    pw[m] = (pairs, mean_w)
xs_w = [a for a, _ in pw["rba"][0]]
assert xs_w == [a for a, _ in pw["brdr"][0]], "seed 0 uses the same points for every method"
wser = {m: [w / pw[m][1] for _, w in pw[m][0]] for m in W_METHODS}
for m in W_METHODS:  # PROBLEM: bins along the beam
    for a, b in [(0, 0.05), (0.05, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 0.95), (0.95, 1.0)]:
        ws = [w for xi, w in zip(xs_w, wser[m]) if a <= xi <= b]
        print(f"{LABEL[m]} weight / mean, x in [{a}, {b}]: {len(ws)} points, mean {st.mean(ws):.2f}, max {max(ws):.2f}")
hi_w = math.ceil(max(max(v) for v in wser.values()))
html = line_chart(
    xs_w, wser, logy=False, y_range=(0, hi_w), x_ticks=X_TICKS,
    y_ticks=[(v, f"{v:g}") for v in range(0, hi_w + 1, 2)], x_title="x",
    y_title="Weight of each equation point ÷ mean weight, seed 0",
    aria="Point weights of the equation residual at the end of training, seed 0, divided by their mean. RBA "
         "weights are highest next to the clamped end, about 2 on average for x below 0.05, and fall slowly to "
         "about 0.55 near the free end. BRDR does the opposite: about 0.25 next to the clamped end and about 1.5 "
         "to 1.7 on average for x above 0.6, with single points up to about 8.5 near the free end.",
    caption="The weight of each of the 1,024 equation points after training (seed 0), divided by the mean weight, "
            "with the points sorted by x. NTK has one weight for the whole term, so it is not shown. Hover or use "
            "the arrow keys to read the values.",
    heads=[f"x = {v:.4f}" for v in xs_w], fmt=lambda v: f"{v:.2f}", table_every=32,
)
(HERE / "fig-weights.html").write_text(html, encoding="utf-8")

print("wrote fig-solution.html, fig-training.html, fig-error.html, fig-weights.html")
