"""Numbers and charts for the Problem 16 post, from results/*.json (standard library only).

Prints the summary table and writes five HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  color maps of the exact travel time and the three predictions (seed 0)
  fig-cut.html       T along the line y = 0.25 through the source: exact and the three predictions (seed 0)
  fig-training.html  relative L2 error during training (median of 5 seeds) per weighting
  fig-residual.html  mean squared equation residual during training (median of 5 seeds)
  fig-error.html     color maps of the error |T - exact| (seed 0), log scale, one per weighting
The line chart is copied from 10-l-shape/figure.py; the color maps come from ../heatmap.py.
The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/16-eikonal/figure.py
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
LABEL.update({"exact": "exact T"})
COLOR.update({"exact": "#6e6e73"})
DASH = {"exact": "6 4"}
SEEDS = range(5)

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
X = ref["x"]  # PROBLEM: 101 x 101 grid on the unit square, 'ij' order (x outer, y inner)
u = [row[0] for row in ref["u"]]
N = 101
G = [k / 100 for k in range(N)]
assert len(X) == N * N and abs(X[N + 1][0] - 0.01) < 1e-12 and abs(X[N + 1][1] - 0.01) < 1e-12
pred = {m: [p[0] if isinstance(p, list) else p for p in runs[m][0]["prediction"]] for m in METHODS}
SRC = (0.5, 0.25)
IS, JS = 50, 25  # grid index of the source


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


summary = {}
TERMS = ("pde", "source")
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    best = [min((h for h in r["history"] if h["step"] > 0), key=lambda h: h["error"][0]) for r in runs[m]]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  "final": fin, "adam": ad, "start": [r["history"][0]["error"][0] for r in runs[m]],
                  "best": [(h["step"], h["error"][0]) for h in best],
                  "mse_start": [r["history"][0]["mse"] for r in runs[m]],
                  "mse_adam": [adam_end(r)["mse"] for r in runs[m]],
                  "mse_final": [r["history"][-1]["mse"] for r in runs[m]]}
    s = summary[m]
    print(f"{LABEL[m]:5s} final {s['mean']:.3f} ± {s['std']:.3f} (min {s['min']:.3f}, max {s['max']:.3f})"
          f"   after Adam: median {s['adam_median']:.3f} (min {s['adam_min']:.3f}, max {s['adam_max']:.3f})  {s['status']}")
    for i in SEEDS:
        print(f"      s{i} start {s['start'][i]:.3f}  best {s['best'][i][1]:.3f} at step {s['best'][i][0]}  adam end "
              f"{s['adam'][i]:.3f}  final {s['final'][i]:.3f}  mse start pde {s['mse_start'][i]['pde']:.2e} "
              f"source {s['mse_start'][i]['source']:.2e}  adam end pde {s['mse_adam'][i]['pde']:.1e}  final pde "
              f"{s['mse_final'][i]['pde']:.1e} source {s['mse_final'][i]['source']:.1e}")
    w = [r["history"][-1]["weights"] for r in runs[m]]
    if m == "ntk":
        print("      NTK weight source / pde, final:", ", ".join(f"{v['source'] / v['pde']:.1f}" for v in w))
u_rms = rms(u)
print(f"exact T on the test grid: min {min(u):.4f}, max {max(u):.4f}, RMS {u_rms:.4f}")
all_final = [v for m in METHODS for v in summary[m]["final"]]
print(f"all 15 final errors: {min(all_final):.3f} to {max(all_final):.3f}; error of the zero function is 1")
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



ARIA_SOLUTION = (  # PROBLEM: written after reading the printed numbers
    "Four color maps on the unit square. The first is the exact travel time: it is 0 at the source (0.5, 0.25), "
    "and it grows in every direction, up to about 0.56 at the top corners, so the map is gray at the source and "
    "red everywhere else. The other three are the final networks of seed 0 for NTK, RBA and BRDR. Each one is also "
    "0 at the source, but it is red on one side of the source and blue on the other side. For NTK and BRDR, the "
    "left side is red and the right side is blue. For RBA, the upper right is red and the lower left is blue.")
ARIA_CUT = (
    "Travel time along the line y = 0.25, for x from 0 to 1. The exact T is a V shape: 0.40 at x = 0, 0 at the "
    "source x = 0.5, and 0.40 at x = 1. All three networks of seed 0 are 0 at the source, but they cross it "
    "smoothly like a tilted line. NTK goes from 0.39 at x = 0 to -0.35 at x = 1. BRDR goes from 0.34 to -0.39. "
    "RBA goes the other way, from -0.22 to 0.34. So each network matches the V on one side only.")
ARIA_TRAINING = (
    "Median relative L2 error over 5 seeds during training, on a linear scale from 0 to 1.6, for NTK, RBA and "
    "BRDR. None of the lines goes down. NTK stays between about 0.98 and 1.34, RBA between 0.68 and 0.81, and "
    "BRDR between 1.12 and 1.30. At the end, NTK is 1.02, RBA 0.74 and BRDR 1.15. L-BFGS changes almost nothing.")
ARIA_RESIDUAL = (
    "Median mean squared equation residual over 5 seeds during training, on a log scale, for NTK, RBA and BRDR. "
    "All three go down by many orders of magnitude. RBA is below 1e-5 by step 1,500 and BRDR by step 4,600. NTK "
    "falls more slowly and is below 1e-5 only at step 16,800. At the end of Adam, NTK is about 4e-6 and RBA and "
    "BRDR about 5e-7. After L-BFGS, all three are between 1.6e-7 and 4.4e-7.")
ARIA_ERROR = (
    "Three color maps of the error of seed 0, one per weighting, on a shared log color scale from about 3e-3 to "
    "1. Each map has one light band: a ray that starts at the source (0.5, 0.25). It goes to the left for NTK, to "
    "the upper right for RBA, and to the lower left for BRDR. Along this ray, the error is small. Away from it, the "
    "error grows, and it is darkest on the opposite side of the source.")


def at(f, i, j):
    return f[i * N + j]


def speed_grad(f, i, j):
    """c |grad f| at an inner grid point, central differences (h = 0.01)."""
    gx = (at(f, i + 1, j) - at(f, i - 1, j)) / 0.02
    gy = (at(f, i, j + 1) - at(f, i, j - 1)) / 0.02
    return (1 + G[j]) * math.hypot(gx, gy), gx, gy


# --- does each field solve c |grad T| = 1 on the test grid? ---  PROBLEM
dist = [math.hypot(x - SRC[0], y - SRC[1]) for x, y in X]
for name, f in [("exact", u)] + [(LABEL[m] + " seed 0", pred[m]) for m in METHODS]:
    dev = [(speed_grad(f, i, j)[0] - 1, math.hypot(G[i] - SRC[0], G[j] - SRC[1]))
           for i in range(1, N - 1) for j in range(1, N - 1)]
    far = [d for d, r in dev if r > 0.05]
    _, gx, gy = speed_grad(f, IS, JS)
    print(f"{name}: c|grad T| - 1 by central differences on the inner grid: RMS {rms(d for d, _ in dev):.1e}, "
          f"max {max(abs(d) for d, _ in dev):.1e}; farther than 0.05 from the source: max {max(abs(d) for d in far):.1e}; "
          f"at the source c|grad T| = {speed_grad(f, IS, JS)[0]:.4f}, direction of grad T {math.degrees(math.atan2(gy, gx)):.0f} deg; "
          f"T at the source {at(f, IS, JS):.1e}; share of points with T < 0 {sum(v < 0 for v in f) / len(f):.2f}; "
          f"min {min(f):.3f} max {max(f):.3f}")
for m in METHODS:
    e = [abs(p - q) for p, q in zip(pred[m], u)]
    print(f"{LABEL[m]} seed 0 median |error| where the prediction is > 0: "
          f"{st.median(v for v, q in zip(e, pred[m]) if q > 0):.3f}, where it is < 0: "
          f"{st.median(v for v, q in zip(e, pred[m]) if q < 0):.3f}; share of points with |error| < 0.05: "
          f"{sum(v < 0.05 for v in e) / len(e):.2f}")
    print(f"{LABEL[m]} seed 0 |error|: within 0.05 of the source max {max(v for v, r in zip(e, dist) if r < 0.05):.1e}, "
          f"median of all {st.median(e):.3f}, max {max(e):.3f}; relative L2 {rms(a - b for a, b in zip(pred[m], u)) / u_rms:.3f}")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    w = pw["pde"]["w"]
    mean_w = st.mean(w)
    rr = [math.hypot(x - SRC[0], y - SRC[1]) for x, y in pw["pde"]["x"]]
    for a, b in ((0, 0.05), (0.05, 0.1), (0.1, 0.3), (0.3, 2)):
        sel = [v / mean_w for v, r in zip(w, rr) if a <= r < b]
        print(f"{LABEL[m]} seed 0 equation weight / mean, {a} <= r < {b}: {st.mean(sel) if sel else float('nan'):.2f} ({len(sel)} points)")
    print(f"{LABEL[m]} seed 0 source weight / equation mean: {pw['source']['w'][0] / mean_w:.3g}; equation weight "
          f"min-max / mean {min(w) / mean_w:.2f}-{max(w) / mean_w:.2f}")

# --- 1. exact travel time and the three predictions, seed 0 ---  PROBLEM: signed, +-max|T|
vmax = max(abs(v) for v in u)
html = heatmap(
    [("Exact T", u)] + [(f"{LABEL[m]}, seed 0", pred[m]) for m in METHODS], xs=G, ys=G, cmap="diverging",
    vrange=(-vmax, vmax), bar_ticks=[(v, f"{v:g}") for v in (-0.5, -0.25, 0, 0.25, 0.5)], bar_title="T",
    axis_ticks=(0, 0.5, 1), hover_every=4,
    aria=ARIA_SOLUTION,
    caption="The exact travel time T (left) and the final network of seed 0 for each weighting, on the 101 × 101 "
            "test grid. Red is positive, blue is negative, and gray is 0. The source is at (0.5, 0.25). Hover, or "
            "focus the chart and use the arrow keys, to read the values.",
    fmt=lambda v: f"{v:.4f}",
)
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")

# --- 2. T along the line y = 0.25 through the source ---
cut = {"exact": [at(u, i, JS) for i in range(N)], **{m: [at(pred[m], i, JS) for i in range(N)] for m in METHODS}}
for k, v in cut.items():
    print(f"cut y = 0.25, {k}: x = 0 {v[0]:.3f}, x = 0.5 {v[50]:.2e}, x = 1 {v[-1]:.3f}")
html = line_chart(
    G, cut, logy=False, y_range=(-0.5, 0.5), x_ticks=[(v, f"{v:g}") for v in (0, 0.25, 0.5, 0.75, 1)],
    y_ticks=[(v, f"{v:g}") for v in (-0.5, -0.25, 0, 0.25, 0.5)], x_title="x (on the line y = 0.25)",
    y_title="T, seed 0", aria=ARIA_CUT,
    caption="The travel time along the horizontal line y = 0.25, which goes through the source at x = 0.5. The "
            "dashed gray line is the exact T. Hover, or focus the chart and use the arrow keys, to read the values.",
    heads=[f"x = {x:.2f}" for x in G], fmt=lambda v: f"{v:.4f}", table_every=5,
)
(HERE / "fig-cut.html").write_text(html, encoding="utf-8")

# --- 3. training curves: median over seeds at each logged step ---
steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)


def smooth(v):
    # Adam makes the values jump; a rolling median over 11 logs (about 1,000 steps) shows the trend.
    return [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]


raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
med = {m: smooth(v) for m, v in raw.items()}
res = {m: smooth([st.median(r["history"][i]["mse"]["pde"] for r in runs[m]) for i in range(len(steps))]) for m in METHODS}
for k in (0, 1, 5, 10, 20, 30, 50, 80, 100, 150, n_adam - 1, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median error", {m: f"{med[m][k]:.3f}" for m in METHODS},
          "equation mse", {m: f"{res[m][k]:.1e}" for m in METHODS})
html = line_chart(
    steps, med, logy=False, y_range=(0, 1.6),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=[(v, f"{v:g}") for v in (0, 0.4, 0.8, 1.2, 1.6)], x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error on the test grid, logged every 100 steps, on a linear "
            "scale. In the Adam part, the line is a rolling median over about 1,000 steps. The dashed line marks "
            "the switch to L-BFGS. Hover over the chart, or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=lambda v: f"{v:.3f}", table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in res.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in res.values())))
html = line_chart(
    steps, res, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=[t for t in log_ticks(lo, hi) if round(math.log10(t[0])) % 2 == 0],
    x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Mean squared equation residual, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_RESIDUAL,
    caption="Median over 5 seeds of the mean squared residual of the equation c²|∇T|² − 1 at the training points "
            "(no weights), on a log scale. In the Adam part, the line is a rolling median over about 1,000 steps. "
            "Hover over the chart, or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-residual.html").write_text(html, encoding="utf-8")

# --- 4. error maps, seed 0, orange, log scale shared by the three panels ---
err = {m: [abs(p - q) for p, q in zip(pred[m], u)] for m in METHODS}
pool = sorted(v for m in METHODS for v in err[m])
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
html = heatmap(
    [(LABEL[m], err[m]) for m in METHODS], xs=G, ys=G, cmap="orange", log=True, vrange=(e_lo, e_hi),
    bar_ticks=[(10.0 ** k, decade(k)) for k in range(k0, k1 + 1)], bar_title="|Tθ − T|, seed 0 (log scale)",
    axis_ticks=(0, 0.5, 1), hover_every=4,
    aria=ARIA_ERROR,
    caption="The error |Tθ − T| of the final network (seed 0) on the test grid, for each weighting. All three maps "
            "use the same log color scale; its low end is the 5th percentile of all values, and smaller errors get "
            "the lightest color. Darker is a larger error. Hover, or focus the chart and use the arrow keys, to "
            "read the values.",
    fmt=sci,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

figs = ["fig-solution.html", "fig-cut.html", "fig-training.html", "fig-residual.html", "fig-error.html"]
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
print("wrote", ", ".join(figs))
