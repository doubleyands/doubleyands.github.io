"""Numbers and charts for the Problem 14 post, from results/*.json (standard library only).

The solution is complex, h = u + i w; the network has two outputs, u and w.
Prints the summary table and writes HTML blocks (legend, SVG or color maps, hover script,
data table, no blank lines) that sit directly inside the Markdown post:
  fig-solution.html  color maps of the exact u, the exact w and the NTK u (seed 0) in the (x, t) plane
  fig-training.html  relative L2 error of u during training (median of 5 seeds) per weighting
  fig-error.html     color maps of |h_theta - h| in the (x, t) plane (seed 0), one per weighting
  fig-time.html      RMS over x of |h_theta - h| at each time t (seed 0)
  fig-phase.html     phase error at the top of the soliton against t (seed 0)
  fig-weights.html   RBA and BRDR weights of the equation points (seed 0) against the distance to the soliton
Copied from 13-kdv/figure.py; the parts marked PROBLEM are changed. The color maps use ../heatmap.py.

Run: python scripts/posts/pinn/14-schrodinger/figure.py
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
u = [row[0] for row in ref["u"]]  # PROBLEM: real part; w is the imaginary part
w = [row[1] for row in ref["u"]]
amp = [math.hypot(a, b) for a, b in zip(u, w)]
nx, nt = ref["shape"]
xs_grid = [X[i * nt][0] for i in range(nx)]
ts_grid = [X[j][1] for j in range(nt)]
u_rms = math.sqrt(st.mean(v * v for v in amp))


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
    mean = (lambda v: v[0]) if isinstance(w["pde_re"], list) else (lambda v: v)
    return mean(w[term]) / mean(w["pde_re"])


summary = {}
CHECK = [0, 1000, 5000, 10000]  # PROBLEM: the start, early, and the middle of Adam
TERMS = ("pde_re", "pde_im", "ic", "bc")
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  # PROBLEM: when each run gets below some errors, the residual of each term, the weights
                  "final": fin, "adam": ad, "final_im": [r["error"][1] for r in runs[m]],
                  "adam_im": [adam_end(r)["error"][1] for r in runs[m]],
                  "loss_adam_end": [adam_end(r)["loss"] for r in runs[m]],
                  "loss_final": [r["history"][-1]["loss"] for r in runs[m]],
                  "first_below_0.5": [first_below(r, 0.5) for r in runs[m]],
                  "first_below_0.1": [first_below(r, 0.1) for r in runs[m]],
                  "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                  "mse_at": {s: [{"error": h["error"][0], **h["mse"]} for r in runs[m]
                                 for h in r["history"] if h["step"] == s] for s in CHECK},
                  "rms_residual_final": [{k: math.sqrt(v) for k, v in r["history"][-1]["mse"].items()} for r in runs[m]],
                  "weight_ratio": {k: [weight_ratio(r, k) for r in runs[m]] for k in TERMS[1:]}}
    s = summary[m]
    fi = s["final_im"]
    print(f"{LABEL[m]:5s} imaginary part: final {st.mean(fi):.2e} ± {st.stdev(fi):.1e} (min {min(fi):.2e}, max {max(fi):.2e}); "
          f"im / re per seed", [f"{a / b:.2f}" for a, b in zip(fi, fin)])
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.1f}x  {s['status']}")
    for i in SEEDS:
        rr = s["rms_residual_final"][i]
        print(f"      s{i} final {s['final'][i]:.2e}  adam {s['adam'][i]:.2e}  error<0.5 at {s['first_below_0.5'][i]}"
              f"  <0.1 at {s['first_below_0.1'][i]}  <0.01 at {s['first_below_0.01'][i]}"
              f"  loss adam end {s['loss_adam_end'][i]:.2e} final {s['loss_final'][i]:.2e}  residual rms "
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
# PROBLEM: the size of the solution
print(f"max |h| = {max(amp):.4f}; exact soliton: height a = 1.5, speed v = 1, phase speed (a^2 - v^2)/2 = 0.625")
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
    "Median relative L2 error of the real part u during training, on a log scale, for NTK, RBA and BRDR weighting. "
    "All three fall slowly during Adam. RBA is lowest for the first 10,000 steps, about 0.1 at step 10,000. BRDR "
    "falls below RBA after step 10,000, to about 0.014 at step 19,000. NTK is the slowest, about 0.08 at the end of "
    "Adam. L-BFGS cuts all three quickly. At the end, NTK is about 1.3e-3, BRDR about 1.6e-3 and RBA about 1.9e-3.")
ARIA_ERROR = (
    "Three color maps of the error of h in the plane of x and t, seed 0, on one log scale. In all three, the error "
    "is largest along the path of the soliton, the line from x = -2 at t = 0 to x = 2 at t = 4, and it grows "
    "toward the top. The NTK and RBA maps are dark near the top of this path, with largest errors of 6.2e-3 and "
    "5.6e-3 at t = 4. The BRDR map is much lighter; its largest error is 1.3e-3. Far from the path, all three have "
    "smaller errors, near 1e-4, in light vertical streaks.")
ARIA_TIME = (
    "RMS over x of the error of h at each time t from 0 to 4, on a log scale, seed 0. NTK and RBA start near 8e-5 "
    "at t = 0 and grow about 25 times, to 2.1e-3 at t = 4. BRDR starts a little higher, at 1.3e-4, and grows only "
    "3.4 times, to 4.4e-4.")
ARIA_SOLUTION = (
    "Three color maps in the plane of x (across) and t (up): the real part u and the imaginary part w of the exact "
    "solution, and the u of the NTK network, seed 0. Each map shows a band that runs from x = -2 at t = 0 to x = 2 "
    "at t = 4. Along the band, red and blue parts take turns; this is the turning phase. Outside the band, the "
    "maps are gray. The NTK map looks the same as the exact u.")
ARIA_PHASE = (
    "Phase error at the top of the soliton against t from 0 to 4, seed 0. All three start at zero. The NTK line "
    "goes down almost straight, to -0.0041 radians at t = 4. The RBA line stays near zero until t = 1 and then "
    "goes up, to +0.0036 at t = 4. The BRDR line stays close to zero and ends at -0.0008.")
ARIA_WEIGHTS = (
    "Two lines: the final weight of the equation points, divided by its mean, against the distance to the soliton "
    "center, on a log scale, seed 0. RBA is 2.0 next to the soliton and falls to about 0.6 far away. BRDR does the "
    "opposite: it is 0.3 next to the soliton and rises to about 1.5 far away.")

# PROBLEM: the prediction is stored as u, w of each test point in turn
pred = {m: [(runs[m][0]["prediction"][2 * k], runs[m][0]["prediction"][2 * k + 1]) for k in range(len(u))]
        for m in METHODS}
err = {m: [math.hypot(p[0] - a, p[1] - b) for p, a, b in zip(pred[m], u, w)] for m in METHODS}  # |h_theta - h|


def center(t):  # PROBLEM: the soliton center x = x0 + v t
    return -2.0 + t


# --- where the error is, seed 0 ---  PROBLEM
for m in METHODS:
    e = err[m]
    k = max(range(len(e)), key=lambda i: e[i])
    sq = sum(v * v for v in e)
    rel = math.sqrt(sq / sum(a * a for a in amp))
    e_amp = [abs(math.hypot(*p) - a) for p, a in zip(pred[m], amp)]
    rel_amp = math.sqrt(sum(v * v for v in e_amp) / sum(a * a for a in amp))
    near2 = sum(e[i] ** 2 for i in range(len(e)) if abs(X[i][0] - center(X[i][1])) <= 2) / sq
    late = sum(e[i] ** 2 for i in range(len(e)) if X[i][1] >= 3) / sq
    near = rms(e[i] for i in range(len(e)) if abs(X[i][0] - center(X[i][1])) <= 2)
    far = rms(e[i] for i in range(len(e)) if abs(X[i][0] - center(X[i][1])) > 4)
    print(f"{LABEL[m]} seed 0: relative L2 of h (complex) {rel:.2e}, of |h| only {rel_amp:.2e}; max |h error| {e[k]:.2e} "
          f"at (x, t) = {X[k]}; squared error within 2 of the center {near2:.0%}, with t >= 3 {late:.0%}; "
          f"RMS near (<= 2) {near:.1e}, far (> 4) {far:.1e}")

# --- 1. exact u, exact w and NTK u in the (x, t) plane ---  PROBLEM: signed fields, diverging map
hmax = max(amp)
html = heatmap(
    [("Exact u = Re h", u), ("Exact w = Im h", w), ("NTK u, seed 0", [p[0] for p in pred["ntk"]])],
    xs=xs_grid, ys=ts_grid, cmap="diverging",
    vrange=(-hmax, hmax), bar_ticks=[(v, f"{v:g}") for v in (-1.5, -1, -0.5, 0, 0.5, 1, 1.5)],
    bar_title="value", x_title="x", y_title="t",
    aria=ARIA_SOLUTION,
    caption="The real part u (left) and the imaginary part w (middle) of the exact solution, and the u of the NTK "
            "network, seed 0 (right), on the 241 × 101 test grid. The horizontal axis is x and the vertical axis "
            "is t. Red is positive, blue is negative and gray is zero; all three maps use the same scale (−1.5 to "
            "1.5). Hover, or focus the chart and use the arrow keys, to read the values.",
    fmt=lambda v: f"{v:.4f}", hover_every=4, axis_ticks=(-6, 0, 6), y_axis_ticks=(0, 2, 4))
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")

# --- 2. training curves: median over seeds at each logged step ---
steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 1, 2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 190, n_adam - 1, n_adam, n_adam + 1, n_adam + 5, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median", {m: f"{med[m][k]:.2e}" for m in METHODS})
for m in METHODS:
    n_jump = []
    for r in runs[m]:
        e = [h["error"][0] for h in r["history"] if h["phase"] == "adam"]
        n_jump.append(sum(e[i] > 10 * e[i - 1] for i in range(1, len(e))))
    print(f"{LABEL[m]} jumps (x10 between logs) in Adam per seed {n_jump}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error of u, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error of the real part u on the 241 × 101 test grid, logged "
            "every 100 steps (the imaginary part looks the same). In the Adam part, the line is a rolling median "
            "over about 1,000 steps. The dashed line marks the switch to L-BFGS. Hover over the chart, or focus it "
            "and use the arrow keys, to read the values.",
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
    bar_title="|hθ − h|, seed 0 (log scale)", x_title="x", y_title="t",
    aria=ARIA_ERROR,
    caption="The error |hθ − h| of the final network (seed 0) on the 241 × 101 test grid, for each weighting. "
            "This is the size of the complex difference, so it counts both u and w. The horizontal axis is x and "
            "the vertical axis is t. All three maps use one log color scale; its low end is the 5th percentile of "
            "all values. Darker is a larger error. Hover, or focus the chart and use the arrow keys, to read the values.",
    fmt=sci, hover_every=4, axis_ticks=(-6, 0, 6), y_axis_ticks=(0, 2, 4))
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 4. error of seed 0 over time: RMS over x at each t ---
err_t = {m: [rms(err[m][i * nt + j] for i in range(nx)) for j in range(nt)] for m in METHODS}
for m in METHODS:
    e = err_t[m]
    print(f"{LABEL[m]} seed 0: RMS error at t = 0 {e[0]:.1e}, 1 {e[25]:.1e}, 2 {e[50]:.1e}, 3 {e[75]:.1e}, "
          f"4 {e[-1]:.1e}; ratio t=4 / t=0 {e[-1] / e[0]:.1f}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in err_t.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in err_t.values())))
T_TICKS = [(v, f"{v:g}") for v in (0, 1, 2, 3, 4)]
html = line_chart(
    ts_grid, err_t, logy=True, y_range=(lo, hi), x_ticks=T_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="t", y_title="RMS over x of |hθ(x, t) − h(x, t)|, seed 0",
    aria=ARIA_TIME,
    caption="The error of the final network (seed 0) at each of the 101 test times, as the RMS over the 241 test "
            "points in x. The first value (t = 0) is the error in the initial condition. Hover or use the arrow "
            "keys to read the values.",
    heads=[f"t = {v:.2f}" for v in ts_grid], fmt=sci, table_every=10,
)
(HERE / "fig-time.html").write_text(html, encoding="utf-8")


# --- 5. the soliton of seed 0: height, position and phase at the top ---  PROBLEM
def peak(field, j):
    """Top of |h| in time row j: position and height (parabola through 3 grid values), and the phase there."""
    f = [math.hypot(*field[i * nt + j]) for i in range(nx)]
    i = max(range(nx), key=lambda i: f[i])
    a, b, c = f[i - 1], f[i], f[i + 1]
    d = 0.5 * (a - c) / (a - 2 * b + c)
    return xs_grid[i] + d * (xs_grid[1] - xs_grid[0]), b - 0.25 * (a - c) * d, i


def phase_error(field, i, j):
    k = i * nt + j
    d = math.atan2(field[k][1], field[k][0]) - math.atan2(w[k], u[k])
    return (d + math.pi) % (2 * math.pi) - math.pi


exact_pairs = list(zip(u, w))
phase = {}
for m in METHODS:
    pk = [peak(pred[m], j) for j in range(nt)]
    pos = [p[0] - center(ts_grid[j]) for j, p in enumerate(pk)]
    top = [p[1] - 1.5 for p in pk]
    phase[m] = [phase_error(pred[m], p[2], j) for j, p in enumerate(pk)]
    print(f"{LABEL[m]} seed 0: largest |position error| {max(map(abs, pos)):.1e}, largest |height error| "
          f"{max(map(abs, top)):.1e}, phase error at the top at t = 1, 2, 3, 4:",
          [f"{phase[m][j]:+.2e}" for j in (25, 50, 75, 100)],
          f"-> 1.5 x |phase error| at t = 4: {1.5 * abs(phase[m][-1]):.2e}")
    # the phase error at the top grows about linearly: slope from a straight-line fit
    tt, pp = ts_grid, phase[m]
    tm, pm = st.mean(tt), st.mean(pp)
    slope = sum((a - tm) * (b - pm) for a, b in zip(tt, pp)) / sum((a - tm) ** 2 for a in tt)
    print(f"      slope {slope:+.2e} rad per unit time (exact phase speed 0.625 -> relative {slope / 0.625:+.1e})")
lo_p = min(min(v) for v in phase.values())
hi_p = max(max(v) for v in phase.values())
print(f"phase error range {lo_p:.2e} to {hi_p:.2e}")
P_RANGE = (-0.005, 0.005)
html = line_chart(
    ts_grid, phase, logy=False, y_range=P_RANGE, x_ticks=T_TICKS,
    y_ticks=[(v, f"{v:+g}".replace("+0", "0").replace("-", "−")) for v in (-0.004, -0.002, 0, 0.002, 0.004)],
    x_title="t", y_title="Phase error at the top of the soliton (radians), seed 0",
    aria=ARIA_PHASE,
    caption="At each test time, I find the top of |hθ| and compare the phase (the angle of the complex number) "
            "there with the exact phase. Zero means the network has the right phase. Hover or use the arrow keys "
            "to read the values.",
    heads=[f"t = {v:.2f}" for v in ts_grid], fmt=lambda v: f"{v:+.5f}", table_every=10,
)
(HERE / "fig-phase.html").write_text(html, encoding="utf-8")

# --- 6. equation weights against the distance to the soliton center ---  PROBLEM
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    print(f"{LABEL[m]} seed 0 saved point weights:", {k: len(v["w"]) for k, v in pw.items()})
EDGES = [0, 0.5, 1, 1.5, 2, 3, 4, 6, 8]
xs_w = [(a + b) / 2 for a, b in zip(EDGES, EDGES[1:])]
wser = {}
for m in ["rba", "brdr"]:
    p = runs[m][0]["point_weights"]["pde_re"]
    mean_w = st.mean(p["w"])
    dist = [abs(q[0] - center(q[1])) for q in p["x"]]
    wser[m] = [st.mean(v / mean_w for d, v in zip(dist, p["w"]) if a <= d < b) for a, b in zip(EDGES, EDGES[1:])]
    counts = [sum(a <= d < b for d in dist) for a, b in zip(EDGES, EDGES[1:])]
    near = st.mean(v / mean_w for d, v in zip(dist, p["w"]) if d < 1)
    far = st.mean(v / mean_w for d, v in zip(dist, p["w"]) if d >= 4)
    print(f"{LABEL[m]} seed 0 equation (real part) weight / mean by distance:", [f"{v:.2f}" for v in wser[m]],
          "points", counts, f"within 1 {near:.2f}, 4 or more {far:.2f}; share within 1 {st.mean(d < 1 for d in dist):.1%}")
html = line_chart(
    xs_w, wser, logy=True, y_range=(0.2, 5), x_ticks=[(v, f"{v:g}") for v in (0, 2, 4, 6, 8)],
    y_ticks=[(0.3, "0.3"), (1, "1"), (3, "3")],
    x_title="Distance to the soliton center, |x − (t − 2)|",
    y_title="Equation weight / its mean, seed 0",
    aria=ARIA_WEIGHTS,
    caption="The final weights of the equation points for the real part (seed 0, the first 2,000 of the 8,192 "
            "points), divided by their mean and averaged in bands of the distance to the soliton center x = t − 2. "
            "Each value sits at the middle of its band. The vertical axis is a log scale. Hover or use the arrow "
            "keys to read the values.",
    heads=[f"{a:g} to {b:g}" for a, b in zip(EDGES, EDGES[1:])], fmt=lambda v: f"{v:.2f}",
)
(HERE / "fig-weights.html").write_text(html, encoding="utf-8")

FIGS = ("fig-solution.html", "fig-training.html", "fig-error.html", "fig-time.html", "fig-phase.html", "fig-weights.html")
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in FIGS), "write the aria texts"
print("wrote", ", ".join(FIGS))
