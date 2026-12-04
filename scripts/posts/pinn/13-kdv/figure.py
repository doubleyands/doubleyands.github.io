"""Numbers and charts for the Problem 13 post, from results/*.json (standard library only).

Prints the summary table and writes four HTML blocks (legend, SVG or color maps, hover script,
data table, no blank lines) that sit directly inside the Markdown post:
  fig-solution.html  color maps of the exact solution and the NTK prediction in the (x, t) plane
  fig-training.html  relative L2 error during training (median of 5 seeds) per weighting
  fig-error.html     color maps of |u - exact| in the (x, t) plane (seed 0), one per weighting
  fig-time.html      RMS over x of the error u - exact at each time t (seed 0)
  fig-weights.html   RBA and BRDR weights of the equation points (seed 0) against the distance to the soliton
Copied from 12-klein-gordon/figure.py; the parts marked PROBLEM are changed. The color maps use ../heatmap.py.

Run: python scripts/posts/pinn/13-kdv/figure.py
"""

import json
import math
import statistics as st
import sys
from html import escape
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent))
from heatmap import heatmap  # noqa: E402

RES = HERE / "results"
METHODS = ["ntk", "rba", "brdr"]
LABEL = {"ntk": "NTK", "rba": "RBA", "brdr": "BRDR"}
COLOR = {"ntk": "#2a78d6", "rba": "#eb6834", "brdr": "#1baf7a"}  # fixed for the whole series
DASH = {}
SEEDS = range(5)

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
X = ref["x"]  # (x, t) pairs, 'ij' order: x outer, t inner
u = [row[0] for row in ref["u"]]
nx, nt = ref["shape"]
xs_grid = [X[i * nt][0] for i in range(nx)]
ts_grid = [X[j][1] for j in range(nt)]
u_rms = math.sqrt(st.mean(v * v for v in u))


def at(field, i, j):  # value at x index i, t index j
    return field[i * nt + j]


SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def decade(k):
    return {0: "1", 1: "10"}.get(k, "10" + str(k).translate(SUP))


def sci(v):
    if v == 0:
        return "0"
    e = math.floor(math.log10(abs(v)))
    return f"{v / 10 ** e:.2f}×10{str(e).translate(SUP)}" if not -2 <= e <= 2 else f"{v:.3g}"


def rms(v):
    v = list(v)
    return math.sqrt(sum(a * a for a in v) / len(v))


# --- summary table ---
def adam_end(r):
    return [h for h in r["history"] if h["phase"] == "adam"][-1]


def first_below(r, level):
    return next((h["step"] for h in r["history"] if h["step"] > 0 and h["error"][0] < level), None)


def weight_ratio(r, term):
    """Mean weight of a term / mean weight of the equation term, at the end (NTK: one weight per term)."""
    w = r["history"][-1]["weights"]
    mean = (lambda v: v[0]) if isinstance(w["pde"], list) else (lambda v: v)
    return mean(w[term]) / mean(w["pde"])


summary = {}
CHECK = [0, 1000, 5000]  # PROBLEM: the start, early, and the middle of Adam
TERMS = ("pde", "ic", "bc")
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  # PROBLEM: when each run gets below some errors, the residual of each term, the weights
                  "final": fin, "adam": ad,
                  "first_below_0.5": [first_below(r, 0.5) for r in runs[m]],
                  "first_below_0.1": [first_below(r, 0.1) for r in runs[m]],
                  "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                  "mse_at": {s: [{"error": h["error"][0], **h["mse"]} for r in runs[m]
                                 for h in r["history"] if h["step"] == s] for s in CHECK},
                  "rms_residual_final": [{k: math.sqrt(v) for k, v in r["history"][-1]["mse"].items()} for r in runs[m]],
                  "weight_ratio": {k: [weight_ratio(r, k) for r in runs[m]] for k in TERMS[1:]}}
    s = summary[m]
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.1f}x  {s['status']}")
    for i in SEEDS:
        rr = s["rms_residual_final"][i]
        print(f"      s{i} final {s['final'][i]:.2e}  adam {s['adam'][i]:.2e}  error<0.5 at {s['first_below_0.5'][i]}"
              f"  <0.1 at {s['first_below_0.1'][i]}  <0.01 at {s['first_below_0.01'][i]}  residual rms "
              + "  ".join(f"{k} {rr[k]:.1e}" for k in TERMS)
              + "  weight/pde " + "  ".join(f"{k} {s['weight_ratio'][k][i]:.3g}" for k in TERMS[1:]))
    for k in TERMS:
        v = [rr[k] for rr in s["rms_residual_final"]]
        print(f"      final residual rms {k}: {min(v):.1e}-{max(v):.1e}")
    for k in TERMS[1:]:
        v = s["weight_ratio"][k]
        print(f"      final weight {k}/pde: {min(v):.3g}-{max(v):.3g}")
    for step in CHECK:
        q = s["mse_at"][step]
        print(f"      step {step}: error {min(a['error'] for a in q):.2f}-{max(a['error'] for a in q):.2f}  mse " +
              "  ".join(f"{k} {min(a[k] for a in q):.1e}-{max(a[k] for a in q):.1e}" for k in TERMS))
print(f"RMS of u on the test grid: {u_rms:.4f}")
# PROBLEM: the size of the terms in the equation
print(f"max u = {max(u):.4f}; exact soliton: height c/2 = 2, speed c = 4, width ~ 2/sqrt(c) = 1")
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



ARIA_TRAINING = (  # PROBLEM: written after reading the printed numbers (defined once only)
    "Median relative L2 error of the PINN for the KdV equation during training, on a log scale, for NTK, RBA and "
    "BRDR weighting. RBA and BRDR fall fastest and reach a few times 1e-3 near step 4,000, but they jump back up "
    "many times during Adam. BRDR stays lowest for most of Adam, near 1e-3 after step 10,000. NTK falls slowly "
    "and smoothly, to about 8e-3 at the end of Adam. After L-BFGS, NTK is about 2.3e-4, RBA about 3.9e-4 and BRDR "
    "about 8.6e-4.")
ARIA_ERROR = (
    "Three color maps of the error of the trained PINN in the plane of x and t, seed 0, on one log scale. In all "
    "three, an error of about 1e-4 fills the whole box in light vertical streaks. Thin light lines, where the "
    "error changes sign, follow the path of the soliton from x = -4 at t = 0 to x = 4 at t = 2. The NTK and RBA "
    "maps look alike, with largest errors of 9.3e-4 and 9.0e-4; the RBA one is far from the soliton, near x = 8.7. "
    "The BRDR map is darker on both sides of the soliton path in the upper half, and its largest error, 4.2e-3, "
    "is just behind the soliton near t = 1.8.")
ARIA_TIME = (
    "RMS over x of the error of the trained PINN at each time t from 0 to 2, on a log scale, seed 0. All three "
    "grow with t. NTK grows from 4.8e-5 at t = 0 to 2.8e-4 at t = 2, and RBA from 7.4e-5 to 3.1e-4. BRDR starts "
    "higher, at 2.5e-4, and grows to about 1.1e-3 at t = 2.")
ARIA_SOLUTION = (
    "Two color maps in the plane of x (across) and t (up): the exact solution and the NTK prediction of seed 0. "
    "Both show one dark blue straight line on a light background. The line starts at x = -4 at t = 0 and ends at "
    "x = 4 at t = 2. This is the soliton moving to the right. The two maps look the same.")
ARIA_WEIGHTS = (
    "Two lines: the final weight of the equation points, divided by its mean, against the distance to the soliton "
    "center, on a log scale, seed 0. RBA is about 3.2 next to the soliton and falls to about 0.4 far away. BRDR "
    "does the opposite: it is about 0.1 next to the soliton and rises to about 2.3 far away.")

pred = {m: runs[m][0]["prediction"] for m in METHODS}
err = {m: [abs(p - e) for p, e in zip(pred[m], u)] for m in METHODS}

# --- where the error is, seed 0 ---  PROBLEM
for m in METHODS:
    e = err[m]
    k = max(range(len(e)), key=lambda i: e[i])
    small = sum(v < 1e-4 for v in e) / len(e)
    sq = sum(v * v for v in e)
    near_t1 = sum(e[i] ** 2 for i in range(len(e)) if X[i][1] >= 1.8) / sq
    near_x1 = sum(e[i] ** 2 for i in range(len(e)) if abs(X[i][0] - 4 * X[i][1] + 4) <= 2) / sq
    print(f"{LABEL[m]} seed 0: max |error| {e[k]:.2e} at (x, t) = {X[k]}; share of points < 1e-4 {small:.1%}; "
          f"share of squared error with t >= 1.8 {near_t1:.0%}, within 2 of the soliton center {near_x1:.0%}")
    for name, kk, edges in [("x", 0, [-10, -6, -2, 2, 6, 10.01]), ("t", 1, [0, 0.4, 0.8, 1.2, 1.6, 2.01])]:
        band = [rms(e[i] for i in range(len(e)) if a <= X[i][kk] < b) for a, b in zip(edges, edges[1:])]
        print(f"      RMS error in 5 bands of {name}:", [f"{v:.1e}" for v in band])

# --- 1. exact solution and NTK prediction in the (x, t) plane ---  PROBLEM: u >= 0, blue sequential map
umax = max(u)
html = heatmap(
    [("Exact", u), ("NTK, seed 0", pred["ntk"])], xs=xs_grid, ys=ts_grid, cmap="blue",
    vrange=(0, umax), bar_ticks=[(v, f"{v:g}") for v in (0, 0.5, 1, 1.5, 2)],
    bar_title="u", x_title="x", y_title="t",
    aria=ARIA_SOLUTION,
    caption="The exact solution u (left) and the NTK prediction of seed 0 (right) on the 201 × 101 test grid. The "
            "horizontal axis is x and the vertical axis is t. Darker blue is a larger u; both maps use the same "
            "scale (0 to 2). The soliton is the dark line: it starts at x = −4 and moves right with speed 4, so it "
            "reaches x = 4 at t = 2. Hover, or focus the chart and use the arrow keys, to read the values.",
    fmt=lambda v: f"{v:.4f}", hover_every=2, axis_ticks=(-10, 0, 10), y_axis_ticks=(0, 1, 2))
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")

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
for k in (0, 1, 2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 190, n_adam - 1, n_adam, n_adam + 5, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median", {m: f"{med[m][k]:.2e}" for m in METHODS})
for m in METHODS:
    k = min(range(n_adam), key=lambda i: med[m][i])
    print(f"{LABEL[m]} lowest smoothed median in Adam {med[m][k]:.2e} at step {steps[k]}; "
          f"lowest raw error in Adam per seed", [f"{min(h['error'][0] for h in r['history'] if h['phase'] == 'adam'):.1e}" for r in runs[m]])
# PROBLEM: sudden jumps of the error during Adam (more than 10 times up from one log to the next)
for m in METHODS:
    n_jump, n_late = [], []
    for r in runs[m]:
        e = [h["error"][0] for h in r["history"] if h["phase"] == "adam"]
        sj = [h["step"] for h in r["history"] if h["phase"] == "adam"]
        jumps = [sj[i] for i in range(1, len(e)) if e[i] > 10 * e[i - 1]]
        n_jump.append(len(jumps))
        n_late.append(sum(v >= 10_000 for v in jumps))
    print(f"{LABEL[m]} jumps (x10 between logs) in Adam per seed {n_jump}, after step 10,000 {n_late}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error on the 201 × 101 test grid, logged every 100 steps. In "
            "the Adam part, the line is a rolling median over about 1,000 steps, because the raw error jumps up "
            "and down from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, "
            "or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 3. error maps, seed 0, one log scale for all three panels ---
pool = sorted(v for m in METHODS for v in err[m])
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
html = heatmap(
    [(LABEL[m], err[m]) for m in METHODS], xs=xs_grid, ys=ts_grid, cmap="orange", log=True,
    vrange=(e_lo, e_hi), bar_ticks=[(10.0 ** n, decade(n)) for n in range(k0, k1 + 1)],
    bar_title="|uθ − u|, seed 0 (log scale)", x_title="x", y_title="t",
    aria=ARIA_ERROR,
    caption="The error |uθ − u| of the final network (seed 0) on the 201 × 101 test grid, for each weighting. "
            "The horizontal axis is x and the vertical axis is t. All three maps use one log color scale; its low "
            "end is the 5th percentile of all values, and smaller errors get the lightest color. Darker is a larger "
            "error, and the thin light lines are where the error changes sign. Hover, or focus the chart and use the arrow keys, to read the values.",
    fmt=sci, hover_every=4, axis_ticks=(-10, 0, 10), y_axis_ticks=(0, 1, 2))
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 4. error of seed 0 over time: RMS over x at each t ---
err_t = {m: [rms(at(pred[m], i, j) - at(u, i, j) for i in range(nx)) for j in range(nt)] for m in METHODS}
for m in METHODS:
    e = err_t[m]
    print(f"{LABEL[m]} seed 0: RMS error at t = 0 {e[0]:.1e}, 0.5 {e[25]:.1e}, 1 {e[50]:.1e}, 1.5 {e[75]:.1e}, "
          f"2 {e[-1]:.1e}; max {max(e):.2e} at t = {ts_grid[e.index(max(e))]:.2f}, "
          f"min {min(e):.1e} at t = {ts_grid[e.index(min(e))]:.2f}")
    print("      every 0.1:", [f"{e[j]:.1e}" for j in range(0, nt, 10)])
    print(f"      ratio t=2 / t=0: {e[-1] / e[0]:.1f}; RMS of exact u at t = 2: {rms(at(u, i, nt - 1) for i in range(nx)):.3f}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in err_t.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in err_t.values())))
T_TICKS = [(v, f"{v:g}") for v in (0, 0.5, 1, 1.5, 2)]
html = line_chart(
    ts_grid, err_t, logy=True, y_range=(lo, hi), x_ticks=T_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="t", y_title="RMS over x of the error uθ(x, t) − u(x, t), seed 0",
    aria=ARIA_TIME,
    caption="The error of the final network (seed 0) at each of the 101 test times, as the RMS over the 201 test "
            "points in x. The first value (t = 0) is the error in the initial condition. Hover or use the arrow "
            "keys to read the values.",
    heads=[f"t = {v:.2f}" for v in ts_grid], fmt=sci, table_every=10,
)
(HERE / "fig-time.html").write_text(html, encoding="utf-8")

# --- the soliton of seed 0: peak height and position ---  PROBLEM
def peak(field, j):
    i = max(range(nx), key=lambda i: at(field, i, j))
    if 0 < i < nx - 1:  # parabola through the 3 grid values around the top
        a, b, c = at(field, i - 1, j), at(field, i, j), at(field, i + 1, j)
        d = 0.5 * (a - c) / (a - 2 * b + c)
        h = xs_grid[1] - xs_grid[0]
        return xs_grid[i] + d * h, b - 0.25 * (a - c) * d
    return xs_grid[i], at(field, i, j)
for m in METHODS:
    rs = [r for r in runs[m] if "prediction" in r]  # only seed 0 saves the prediction
    pk = [peak(r["prediction"], nt - 1) for r in rs]
    pk0 = [peak(r["prediction"], 0) for r in rs]
    pk1 = [peak(r["prediction"], nt // 2) for r in rs]
    print(f"{LABEL[m]} soliton peak at t = 2 (exact x = 4, height 2): position", [f"{a:.4f}" for a, _ in pk],
          "height", [f"{b:.4f}" for _, b in pk])
    print(f"      at t = 1 (exact x = 0):", [f"{a:.4f}/{b:.4f}" for a, b in pk1], " at t = 0:", [f"{a:.4f}/{b:.4f}" for a, b in pk0])
    lag = [peak(rs[0]["prediction"], j)[0] - (4 * ts_grid[j] - 4) for j in range(nt)]
    k = max(range(nt), key=lambda j: abs(lag[j]))
    print(f"      seed 0 peak position - exact, every t = 0.2:", [f"{lag[j]:+.4f}" for j in range(0, nt, 10)],
          f"largest {lag[k]:+.4f} at t = {ts_grid[k]:.2f}; times max |u_x| = 4 / (3 sqrt 3) * 2 = "
          f"{abs(lag[k]) * 8 / (3 * math.sqrt(3)):.1e}")
    top = [peak(rs[0]["prediction"], j)[1] - 2 for j in range(nt)]
    print(f"      seed 0 largest |peak height - 2| over all t: {max(abs(v) for v in top):.1e}; "
          f"share of equation points within 1 of the soliton center (first 2,000 saved):",
          f"{st.mean(abs(q[0] - 4 * q[1] + 4) < 1 for q in runs['rba'][0]['point_weights']['pde']['x']):.1%}")
    # error away from the soliton: |x - center| > 4
    for i_s, r in enumerate(rs):
        p = r["prediction"]
        far = rms(p[k] - u[k] for k in range(len(u)) if abs(X[k][0] - 4 * X[k][1] + 4) > 4)
        near = rms(p[k] - u[k] for k in range(len(u)) if abs(X[k][0] - 4 * X[k][1] + 4) <= 2)
        print(f"      s{i_s}: RMS error near soliton (|x - center| <= 2) {near:.1e}, far (> 4) {far:.1e}; min u {min(p):.2e}")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    mean_w = st.mean(pw["pde"]["w"])
    for term in pw:
        print(f"{LABEL[m]} seed 0 {term}: mean weight / equation mean {st.mean(pw[term]['w']) / mean_w:.2f}")
    p = pw["pde"]
    for name, k, edges in [("t", 1, [0, 0.4, 0.8, 1.2, 1.6, 2.01]), ("x", 0, [-10, -6, -2, 2, 6, 10.01])]:
        means = [st.mean(w / mean_w for q, w in zip(p["x"], p["w"]) if a <= q[k] < b) for a, b in zip(edges, edges[1:])]
        print(f"{LABEL[m]} seed 0 equation weight / mean, 5 bins in {name}:", [f"{v:.2f}" for v in means])

# --- 5. equation weights against the distance to the soliton center x = 4t - 4 ---  PROBLEM
EDGES = [0, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 14]
xs_w = [(a + b) / 2 for a, b in zip(EDGES, EDGES[1:])]
wser = {}
for m in ["rba", "brdr"]:
    p = runs[m][0]["point_weights"]["pde"]
    mean_w = st.mean(p["w"])
    wser[m] = [st.mean(w / mean_w for q, w in zip(p["x"], p["w"]) if a <= abs(q[0] - 4 * q[1] + 4) < b)
               for a, b in zip(EDGES, EDGES[1:])]
    counts = [sum(a <= abs(q[0] - 4 * q[1] + 4) < b for q in p["x"]) for a, b in zip(EDGES, EDGES[1:])]
    print(f"{LABEL[m]} seed 0 equation weight / mean by distance to soliton:", [f"{v:.2f}" for v in wser[m]], "points", counts)
    near = [w / mean_w for q, w in zip(p["x"], p["w"]) if abs(q[0] - 4 * q[1] + 4) < 1]
    far = [w / mean_w for q, w in zip(p["x"], p["w"]) if abs(q[0] - 4 * q[1] + 4) >= 4]
    print(f"      within 1: mean {st.mean(near):.2f}; 4 or more: mean {st.mean(far):.2f}; ratio {st.mean(near) / st.mean(far):.2f}")
html = line_chart(
    xs_w, wser, logy=True, y_range=(0.05, 5), x_ticks=[(v, f"{v:g}") for v in (0, 2, 4, 6, 8, 10, 12)],
    y_ticks=[(0.1, "0.1"), (0.3, "0.3"), (1, "1"), (3, "3")],
    x_title="Distance to the soliton center, |x − (4t − 4)|",
    y_title="Equation weight / its mean, seed 0",
    aria=ARIA_WEIGHTS,
    caption="The final weights of the equation points (seed 0, the first 2,000 of the 8,192 points), divided by "
            "their mean and averaged in bands of the distance to the soliton center x = 4t − 4. Each value sits at "
            "the middle of its band (0 to 0.5, 0.5 to 1, and so on). The vertical axis is a log scale. Hover or "
            "use the arrow keys to read the values.",
    heads=[f"{a:g} to {b:g}" for a, b in zip(EDGES, EDGES[1:])], fmt=lambda v: f"{v:.2f}",
)
(HERE / "fig-weights.html").write_text(html, encoding="utf-8")

assert not any("TBD" in (HERE / f).read_text(encoding="utf-8") for f in
           ("fig-solution.html", "fig-training.html", "fig-error.html", "fig-time.html", "fig-weights.html")), \
    "write the aria texts"
print("wrote fig-solution.html, fig-training.html, fig-error.html, fig-time.html, fig-weights.html")
