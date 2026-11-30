"""Numbers and charts for the Problem 11 post, from results/*.json (standard library only).

Prints the summary table and writes four HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  color maps of the exact solution and the NTK prediction (seed 0) at t = 0, 0.5, 1
  fig-training.html  relative L2 error during training (median of 5 seeds) per weighting
  fig-error.html     color maps of the error |u - exact| (seed 0) at t = 0 and t = 1, log scale
  fig-time.html      RMS error against time t (seed 0)
The line chart is copied from 10-l-shape/figure.py; the color maps come from ../heatmap.py.
The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/11-heat-2d/figure.py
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
X = ref["x"]  # PROBLEM: 41 x 41 x 11 grid of (x, y, t), 'ij' order: x outer, then y, then t
NX, NY, NT = ref["shape"]
u = [row[0] for row in ref["u"]]
GX = [X[i * NY * NT][0] for i in range(NX)]
GY = [X[j * NT][1] for j in range(NY)]
TS = [X[k][2] for k in range(NT)]
pred = {m: [p[0] if isinstance(p, list) else p for p in runs[m][0]["prediction"]] for m in METHODS}


def at(field, k):
    """The (x, y) slice of a field at time TS[k], 'ij' order."""
    return [field[(i * NY + j) * NT + k] for i in range(NX) for j in range(NY)]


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


def weight_ratio(r, term, h=-1):
    """Mean weight of a term / mean weight of the equation term (NTK: one weight per term)."""
    w = r["history"][h]["weights"]
    mean = (lambda v: v[0]) if isinstance(w["pde"], list) else (lambda v: v)
    return mean(w[term]) / mean(w["pde"])


summary = {}
CHECK = [0, 1000, 5000]  # PROBLEM: the start, early, and the middle of Adam
TERMS = ("pde", "ic", "bc")
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    adam_best = [min((h for h in r["history"] if h["phase"] == "adam"), key=lambda h: h["error"][0]) for r in runs[m]]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  "final": fin, "adam": ad,
                  "adam_best": [(h["step"], h["error"][0]) for h in adam_best],
                  "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                  "first_below_0.001": [first_below(r, 0.001) for r in runs[m]],
                  "mse_at": {s: [{"error": h["error"][0], **h["mse"]} for r in runs[m]
                                 for h in r["history"] if h["step"] == s] for s in CHECK},
                  "rms_residual_final": [{k: math.sqrt(v) for k, v in r["history"][-1]["mse"].items()} for r in runs[m]],
                  "rms_residual_adam": [{k: math.sqrt(v) for k, v in adam_end(r)["mse"].items()} for r in runs[m]],
                  "weight_ratio": {k: [weight_ratio(r, k) for r in runs[m]] for k in TERMS[1:]},
                  "weight_ratio_1000": {k: [weight_ratio(r, k, 10) for r in runs[m]] for k in TERMS[1:]}}
    s = summary[m]
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.1f}x  {s['status']}")
    for i in SEEDS:
        rr = s["rms_residual_final"][i]
        print(f"      s{i} final {s['final'][i]:.2e}  adam {s['adam'][i]:.2e}  best in Adam {s['adam_best'][i][1]:.2e}"
              f" at {s['adam_best'][i][0]}  <0.01 at {s['first_below_0.01'][i]}  <0.001 at {s['first_below_0.001'][i]}"
              "  residual rms " + "  ".join(f"{k} {rr[k]:.1e}" for k in TERMS)
              + "  weight/pde " + "  ".join(f"{k} {s['weight_ratio'][k][i]:.3g}" for k in TERMS[1:]))
    for key in ("rms_residual_adam", "rms_residual_final"):
        for k in TERMS:
            v = [rr[k] for rr in s[key]]
            print(f"      {key} {k}: {min(v):.1e}-{max(v):.1e}")
    for key in ("weight_ratio_1000", "weight_ratio"):
        for k in TERMS[1:]:
            v = s[key][k]
            print(f"      {key} {k}/pde: {min(v):.3g}-{max(v):.3g}")
    for step in CHECK:
        q = s["mse_at"][step]
        print(f"      step {step}: error {min(a['error'] for a in q):.3g}-{max(a['error'] for a in q):.3g}  mse " +
              "  ".join(f"{k} {min(a[k] for a in q):.1e}-{max(a[k] for a in q):.1e}" for k in TERMS))
print(f"u: max {max(u):.4f}, min {min(u):.4f}; RMS at each t:",
      [f"{rms(at(u, k)):.3g}" for k in range(NT)])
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



ARIA_TRAINING = (  # PROBLEM: written after reading the printed numbers
    "Median relative L2 error of the PINN for the 2D heat equation during training, on a log scale, for NTK, RBA "
    "and BRDR weighting. NTK is the lowest for the first 1,000 steps and reaches about 3e-3 near step 4,000, but "
    "then it goes back up and stays between about 3e-3 and 1.1e-2 until the end of Adam. RBA and BRDR keep "
    "falling and end Adam near 7e-4 and 1e-3. In the L-BFGS part, NTK drops fast to about 2.9e-4, RBA reaches "
    "about 2.9e-4 too, and BRDR stays near 8e-4.")
ARIA_ERROR = (
    "Six color maps of the error of seed 0, on one log color scale from about 3.5e-6 to 2.1e-3. The top row is "
    "t = 0 and the bottom row is t = 1, with one panel per weighting. At t = 0, the BRDR map is darker than NTK and "
    "RBA over the whole square. At t = 1, the darkest parts of all three maps are thin bands along the four walls. "
    "Thin light lines mark where the error changes sign.")
ARIA_TIME = (
    "RMS error of seed 0 over the square at each test time, on a log scale, for NTK, RBA and BRDR. NTK and RBA are "
    "about 1e-4 at t = 0, fall to about 4e-5 in the middle, and rise to about 1.2e-4 at t = 1. BRDR is higher at all "
    "times: 4.5e-4 at t = 0, about 1.4e-4 in the middle, and 2.1e-4 at t = 1.")


# --- where the error is, seed 0 ---  PROBLEM: by time, and near the walls
def wall_distance(x, y):
    return min(x, 1 - x, y, 1 - y)


err = {m: [abs(p - q) for p, q in zip(pred[m], u)] for m in METHODS}
for m in METHODS:
    e = [p - q for p, q in zip(pred[m], u)]
    sq = [sum(v * v for v in at(e, k)) for k in range(NT)]
    k = max(range(len(e)), key=lambda i: abs(e[i]))
    print(f"{LABEL[m]} seed 0: largest |error| {abs(e[k]):.2e} at (x, y, t) = {tuple(X[k])}; "
          "relative L2 at each t: " + " ".join(f"{rms(at(e, n)) / rms(at(u, n)):.1e}" for n in range(NT)))
    print("      RMS |error| at each t: " + " ".join(f"{rms(at(e, n)):.1e}" for n in range(NT)))
    print("      share of squared error at each t: " + " ".join(f"{v / sum(sq):.2f}" for v in sq))
    for n in (0, NT - 1):
        sl, pts = at(e, n), [(x, y) for x in GX for y in GY]
        near = [v for v, (x, y) in zip(sl, pts) if wall_distance(x, y) < 0.1]
        far = [v for v, (x, y) in zip(sl, pts) if wall_distance(x, y) >= 0.1]
        print(f"      t = {TS[n]}: RMS within 0.1 of a wall {rms(near):.1e} ({len(near)} pts), "
              f"inside {rms(far):.1e}; share of squared error near walls {sum(v * v for v in near) / sum(v * v for v in sl):.2f}")

# --- 1. exact solution and NTK prediction ---  PROBLEM: signed field, diverging map, three times
SHOW = [0, NT // 2, NT - 1]
umax = max(abs(v) for v in u)
blocks = []
for title, field, aria, caption in [
    ("Exact", u,
     "Three color maps of the exact solution on the unit square at t = 0, 0.5 and 1. At t = 0, there is a red "
     "ridge along the diagonal from (0, 0) to (1, 1), and two pale blue spots near (0.25, 0.75) and (0.75, 0.25). "
     "Later, the color fades toward gray as the solution decays, and only one round red bump in the middle is left.",
     "The exact solution u at t = 0, 0.5 and 1 on the 41 × 41 test grid. Red is positive, blue is negative, and "
     "gray is zero. The color scale is the same for all panels (± max |u|), so the fading shows the decay. Hover, "
     "or focus the chart and use the arrow keys, to read the values."),
    ("NTK", pred["ntk"],
     "Three color maps of the NTK prediction for seed 0 at t = 0, 0.5 and 1. They look the same as the exact "
     "solution above.",
     "The NTK prediction of seed 0 at the same times and on the same color scale. By eye, it is the same as the "
     "exact solution."),
]:
    blocks.append(heatmap(
        [(f"{title}, t = {TS[k]:g}", at(field, k)) for k in SHOW], xs=GX, ys=GY, cmap="diverging",
        vrange=(-umax, umax), bar_ticks=[(v, f"{v:g}") for v in (-1, -0.5, 0, 0.5, 1) if abs(v) <= umax],
        bar_title="u", aria=aria, caption=caption, fmt=lambda v: f"{v:.4f}"))
(HERE / "fig-solution.html").write_text("".join(blocks), encoding="utf-8")

# --- 2. training curves: median over seeds at each logged step ---
steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
# Adam makes the error jump up and down; a rolling median over 11 logs (about 1,000 steps) shows the trend.
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 190, n_adam - 1, n_adam, n_adam + 5, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median", {m: f"{med[m][k]:.2e}" for m in METHODS})
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error on the test points, logged every 100 steps. In the Adam "
            "part, the line is a rolling median over about 1,000 steps, because the raw error jumps up and down "
            "from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, or focus "
            "it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 3. error maps, seed 0, at t = 0 and t = 1, one log scale for all six panels ---
ends = [0, NT - 1]
pool = sorted(v for m in METHODS for k in ends for v in at(err[m], k))
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
blocks = []
for k in ends:
    blocks.append(heatmap(
        [(f"{LABEL[m]}, t = {TS[k]:g}", at(err[m], k)) for m in METHODS], xs=GX, ys=GY, cmap="orange", log=True,
        vrange=(e_lo, e_hi), bar_ticks=[(10.0 ** n, decade(n)) for n in range(k0, k1 + 1)],
        bar_title="|uθ − u|, seed 0 (log scale)",
        aria=ARIA_ERROR if k == 0 else "The same three error maps at the final time t = 1, on the same color scale.",
        caption=("The error |uθ − u| of the final network (seed 0) at t = 0, for each weighting." if k == 0 else
                 "The same at t = 1. All six maps use one log color scale; its low end is the 5th percentile of all "
                 "values, and smaller errors get the lightest color. Darker is a larger error. Hover, or focus the "
                 "chart and use the arrow keys, to read the values."),
        fmt=sci))
(HERE / "fig-error.html").write_text("".join(blocks), encoding="utf-8")

# --- 4. RMS error against time, seed 0 ---
by_t = {m: [rms(at(err[m], k)) for k in range(NT)] for m in METHODS}
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in by_t.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in by_t.values())))
html = line_chart(
    TS, by_t, logy=True, y_range=(lo, hi), x_ticks=[(v, f"{v:g}") for v in (0, 0.2, 0.4, 0.6, 0.8, 1)],
    y_ticks=log_ticks(lo, hi), x_title="Time t", y_title="RMS of |uθ − u| over the square, seed 0",
    aria=ARIA_TIME,
    caption="The error of the final network (seed 0), as the RMS over the 41 × 41 test points at each of the 11 "
            "test times. Hover or use the arrow keys to read the values.",
    heads=[f"t = {t:g}" for t in TS], fmt=sci,
)
(HERE / "fig-time.html").write_text(html, encoding="utf-8")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    mean_w = st.mean(pw["pde"]["w"])
    tt = [q[2] for q in pw["pde"]["x"]]
    edges = [0, 0.1, 0.3, 0.6, 1.0001]
    means = [st.mean([w / mean_w for t, w in zip(tt, pw["pde"]["w"]) if a <= t < b]) for a, b in zip(edges, edges[1:])]
    wd = [wall_distance(q[0], q[1]) for q in pw["pde"]["x"]]
    near = st.mean(w for d, w in zip(wd, pw["pde"]["w"]) if d < 0.05) / mean_w
    print(f"{LABEL[m]} seed 0 equation weight / mean, by t {edges}: {[f'{v:.2f}' for v in means]}; within 0.05 of a "
          f"wall {near:.2f}; min-max {min(pw['pde']['w']) / mean_w:.2f}-{max(pw['pde']['w']) / mean_w:.2f}")
    for term in ("ic", "bc"):
        w = pw[term]["w"]
        print(f"      {term}: mean / equation mean {st.mean(w) / mean_w:.3g}, min-max / equation mean "
              f"{min(w) / mean_w:.2f}-{max(w) / mean_w:.2f}")
    bt = [q[2] for q in pw["bc"]["x"]]
    print("      bc weight / equation mean by t: " + " ".join(
        f"{st.mean([w for t, w in zip(bt, pw['bc']['w']) if a <= t < b]) / mean_w:.2f}" for a, b in zip(edges, edges[1:])))

assert "TBD" not in (ARIA_TRAINING + ARIA_ERROR + ARIA_TIME), "write the aria texts"
print("wrote fig-solution.html, fig-training.html, fig-error.html, fig-time.html")
