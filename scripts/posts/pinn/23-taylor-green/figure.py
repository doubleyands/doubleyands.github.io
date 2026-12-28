"""Numbers and charts for the Problem 23 post, from results/*.json (standard library only).

Prints the summary table and writes four HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  color maps of the exact u and p at t = 0
  fig-training.html  relative L2 error of u during training (median of 5 seeds) per weighting
  fig-error.html     color maps of the error |u - exact| at t = 2 (seed 0), log scale, one per weighting
  fig-offset.html    mean pressure error at each time (seed 0): the part of p that depends only on t
Copied from 22-kovasznay/figure.py; the color maps come from ../heatmap.py.
The test grid has three axes (x, y, t), so the maps show one time. The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/23-taylor-green/figure.py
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
OUTS = ["u", "v", "p"]  # PROBLEM: three outputs; p is compared after removing its mean

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
X = ref["x"]  # (x, y, t), 'ij' order: x outer, then y, t inner  PROBLEM
nx, ny, nt = ref["shape"]
xs_grid = [X[i * ny * nt][0] for i in range(nx)]
ys_grid = [X[j * nt][1] for j in range(ny)]
ts_grid = [X[k][2] for k in range(nt)]
U = {o: [row[k] for row in ref["u"]] for k, o in enumerate(OUTS)}
pred = {m: {o: runs[m][0]["prediction"][k::3] for k, o in enumerate(OUTS)} for m in METHODS}


def at_time(field, k):
    """the (x, y) slice of a space-time field at time index k, in the 'ij' order heatmap wants"""
    return field[k::nt]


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


def mean_w(v):
    return v[0] if isinstance(v, list) else v  # point weights: [mean, max]


TERMS = ("mom_x", "mom_y", "cont", "ic", "bc")  # PROBLEM
summary = {}
for m in METHODS:
    s = summary[m] = {"status": sorted({r["status"] for r in runs[m]})}
    for k, o in enumerate(OUTS):
        fin = [r["error"][k] for r in runs[m]]
        ad = [adam_end(r)["error"][k] for r in runs[m]]
        s[o] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin), "final": fin,
                "adam": ad, "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad)}
        q = s[o]
        print(f"{LABEL[m]:5s} {o}: final {q['mean']:.2e} ± {q['std']:.1e} (min {q['min']:.2e}, max {q['max']:.2e})"
              f"   after Adam: median {q['adam_median']:.2e} (min {q['adam_min']:.2e}, max {q['adam_max']:.2e})"
              f"  L-BFGS gain (medians) {q['adam_median'] / st.median(fin):.1f}x")
    s["first_below_0.01"] = [first_below(r, 0.01) for r in runs[m]]
    s["first_below_0.001"] = [first_below(r, 0.001) for r in runs[m]]
    s["rms_residual_final"] = [{t: math.sqrt(v) for t, v in r["history"][-1]["mse"].items()} for r in runs[m]]
    s["weight_over_mom_x"] = [{t: mean_w(r["history"][-1]["weights"][t]) / mean_w(r["history"][-1]["weights"]["mom_x"])
                               for t in TERMS} for r in runs[m]]
    print(f"      status {s['status']}")
    for i in SEEDS:
        rr = s["rms_residual_final"][i]
        print(f"      s{i} u {s['u']['final'][i]:.2e} v {s['v']['final'][i]:.2e} p {s['p']['final'][i]:.2e}"
              f"  adam u {s['u']['adam'][i]:.2e}  u<0.01 at {s['first_below_0.01'][i]}  <0.001 at {s['first_below_0.001'][i]}"
              "  residual rms " + "  ".join(f"{t} {rr[t]:.1e}" for t in TERMS))
    for t in TERMS[1:]:
        v = [w[t] for w in s["weight_over_mom_x"]]
        print(f"      final weight {t}/mom_x: {min(v):.3g}-{max(v):.3g}")
    for t in TERMS:
        v = [rr[t] for rr in s["rms_residual_final"]]
        print(f"      final residual RMS {t}: {min(v):.2g}-{max(v):.2g}")
    # weights at a few steps, ic and bc / mom_x
    for step in (0, 1000, 10000):
        for t in ("ic", "bc"):
            v = [mean_w(next(h for h in r["history"] if h["step"] == step)["weights"][t])
                 / mean_w(next(h for h in r["history"] if h["step"] == step)["weights"]["mom_x"]) for r in runs[m]]
            print(f"      {t}/mom_x weight at step {step}: {min(v):.3g}-{max(v):.3g}")
    v = [r["history"][0]["mse"] for r in runs[m]]
    print("      step 0 mse " + "  ".join(f"{t} {min(q[t] for q in v):.2g}-{max(q[t] for q in v):.2g}" for t in TERMS))
(HERE / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

# size of each exact output (p after removing its mean), to read the relative errors
pm = st.mean(U["p"])
print("RMS of exact u, v, p - mean(p):", f"{rms(U['u']):.3f}", f"{rms(U['v']):.3f}", f"{rms(a - pm for a in U['p']):.3f}")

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



# --- where the error is, seed 0 ---  PROBLEM
L2PI = 2 * math.pi
on_edge = [min(x, L2PI - x, y, L2PI - y) < 1e-9 for x, y, _ in X]
errs, offset, p_rest = {}, {}, {}
for m in METHODS:
    errs[m] = {o: [p - q for p, q in zip(pred[m][o], U[o])] for o in OUTS}
    for o in ("u", "v"):
        e = errs[m][o]
        print(f"{LABEL[m]} seed 0 {o}: RMS error at each t",
              [f"{rms(at_time(e, k)):.1e}" for k in range(nt)],
              f"on the edges {rms(a for a, b in zip(e, on_edge) if b):.1e}, inside {rms(a for a, b in zip(e, on_edge) if not b):.1e}")
    # The equations hold p only through p_x and p_y, so p + c(t) is a solution for any c(t).
    # The error measure removes one mean over all of (x, y, t); c(t) - mean(c) stays in it.
    e = errs[m]["p"]
    c = [st.mean(at_time(e, k)) for k in range(nt)]
    cm = st.mean(c)
    offset[m] = [v - cm for v in c]
    rest = [a - c[i % nt] for i, a in enumerate(e)]  # error after removing the mean at each t
    p_rest[m] = rest
    pm = st.mean(U["p"])
    norm = math.sqrt(sum((q - pm) ** 2 for q in U["p"]))
    full = math.sqrt(sum((a - cm) ** 2 for a in e)) / norm
    part = math.sqrt(sum(a * a for a in rest)) / norm
    print(f"{LABEL[m]} seed 0 p: relative error {full:.3g} (as in the table); after removing the mean at each t "
          f"{part:.3g}; share of the squared error from c(t) {1 - part ** 2 / full ** 2:.3f}")
    print("      c(t) - mean:", [f"{v:+.4f}" for v in offset[m]])
    print("      RMS of the rest at each t:", [f"{rms(at_time(rest, k)):.1e}" for k in range(nt)],
          f"on the edges {rms(a for a, b in zip(rest, on_edge) if b):.1e}, inside {rms(a for a, b in zip(rest, on_edge) if not b):.1e}")
print("exact RMS at each t: u", [f"{rms(at_time(U['u'], k)):.3f}" for k in range(nt)],
      "p", [f"{rms(at_time(U['p'], k)):.3f}" for k in range(nt)])
for m in METHODS:  # does the p error follow the training? median over seeds of the p error during training
    hs = runs[m][0]["history"]
    print(f"{LABEL[m]} median p error at steps 1000, 5000, 10000, 20000, end:",
          [f"{st.median(r['history'][i]['error'][2] for r in runs[m]):.3g}"
           for i in [next(j for j, h in enumerate(hs) if h['step'] == s) for s in (1000, 5000, 10000)] + [199, len(hs) - 1]])

ARIA_SOLUTION = (  # PROBLEM: checked against the printed numbers and a screenshot
    "Two color maps of the square from 0 to 2 pi in x and y at t = 0, on one red-gray-blue scale from -1 to 1. "
    "Left: the exact u, a checkerboard of four red and blue cells. It is red (up to 1) in the cells centered at "
    "(pi/2, 0), (pi/2, 2 pi) and (3 pi/2, pi), and blue (down to -1) in the cells centered at (3 pi/2, 0), "
    "(3 pi/2, 2 pi) and (pi/2, pi). Right: the exact p, from -0.5 to 0.5. It is red (0.5) at the corners, at the middle "
    "of each edge and at the center, and blue (-0.5) at four spots where x and y are both pi/2 or 3 pi/2.")
ARIA_TRAINING = (
    "Median relative L2 error of u for the Taylor-Green vortex during training, on a log scale, for NTK, RBA and "
    "BRDR weighting. All three start near 5e-2 and reach about 1.3e-2 at step 1,000. After step 2,000, RBA is the "
    "lowest and ends Adam at about 6.5e-4. BRDR ends Adam at about 1.0e-3. NTK is the highest: it goes back up to "
    "about 1.2e-2 near step 6,000 and ends Adam at about 5e-3. In the L-BFGS part, NTK drops below 1e-3 in the first "
    "100 iterations. All three end between about 3.6e-4 and 4.7e-4.")
ARIA_ERROR = (
    "Three color maps of the error of u at t = 2 for seed 0, one per weighting, on a shared log color scale from "
    "about 2.4e-5 to 2.7e-3. In all three maps the error is spread over the whole square, with thin light lines "
    "where it changes sign, and there is no single dark spot. The BRDR map is the darkest. The largest errors are "
    "1.4e-3 for NTK and RBA and 2.7e-3 for BRDR, all on an edge of the square.")
ARIA_OFFSET = (
    "Mean pressure error at each time for seed 0, minus its mean over all times, for NTK, RBA and BRDR, from t = 0 "
    "to t = 2. RBA falls almost in a straight line from +0.067 at t = 0 to -0.069 at t = 2. NTK starts at +0.018, "
    "goes up to +0.050 at t = 0.4, and then falls to -0.060 at t = 1.8. BRDR stays close to 0: from -0.016 at t = 0 "
    "to +0.017 at t = 2, and within 0.004 of 0 in between.")

PI_TICKS = (0, 2, 4, 6)

# --- 1. exact u and p at t = 0 ---  PROBLEM: signed, one diverging scale
u0, p0 = at_time(U["u"], 0), at_time(U["p"], 0)
vmax = max(abs(v) for v in u0 + p0)
print(f"exact at t = 0: u from {min(u0):.3f} to {max(u0):.3f}, p from {min(p0):.3f} to {max(p0):.3f}; scale ±{vmax:.3f}")
html = heatmap(
    [("Exact u at t = 0", u0), ("Exact p at t = 0", p0)], xs=xs_grid, ys=ys_grid,
    cmap="diverging", vrange=(-vmax, vmax), bar_ticks=[(v, f"{v:g}") for v in (-1, -0.5, 0, 0.5, 1)],
    bar_title="u and p (one scale)", aria=ARIA_SOLUTION, axis_ticks=PI_TICKS,
    caption="The exact Taylor–Green vortex on 0 ≤ x, y ≤ 2π at the start time t = 0. Left: the first velocity u. "
            "Right: the pressure p. Red is positive, blue is negative and gray is 0, on one color scale for both. "
            "The second velocity v (not shown) is the same pattern as u, turned by 90 degrees. Later, the pattern "
            "stays the same: u and v shrink by e^(−0.2t), and p by e^(−0.4t). Hover, or focus the chart and use "
            "the arrow keys, to read the values.",
    fmt=lambda v: f"{v:.4f}",
)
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
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 190, n_adam - 1, n_adam, n_adam + 2, n_adam + 5,
          len(steps) - 1):
    print(f"step {steps[k]}: smoothed median", {m: f"{med[m][k]:.2e}" for m in METHODS})
for m in METHODS:
    i = min(range(n_adam), key=lambda i: med[m][i])
    print(f"{LABEL[m]} lowest smoothed median in Adam {med[m][i]:.2e} at step {steps[i]}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi),
    x_ticks=[(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)],
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error of u, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error of u on the 41 × 41 × 11 test grid, logged every 100 "
            "steps. In the Adam part, the line is a rolling median over about 1,000 steps, because the raw error "
            "jumps up and down from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the "
            "chart, or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 3. error maps of u at the last time, seed 0, orange, log scale shared by the three panels ---
K = nt - 1  # t = 2
err = {m: [abs(e) for e in at_time(errs[m]["u"], K)] for m in METHODS}
pool = sorted(v for m in METHODS for v in err[m])
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale at t = {ts_grid[K]:g}: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
for m in METHODS:
    k = max(range(len(err[m])), key=lambda i: err[m][i])
    print(f"{LABEL[m]} largest |u error| at t = 2: {err[m][k]:.1e} at ({xs_grid[k // ny]:.2f}, {ys_grid[k % ny]:.2f})")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
html = heatmap(
    [(LABEL[m], err[m]) for m in METHODS], xs=xs_grid, ys=ys_grid, cmap="orange", log=True, vrange=(e_lo, e_hi),
    bar_ticks=[(10.0 ** k, decade(k)) for k in range(k0, k1 + 1)], bar_title="|uθ − u| at t = 2, seed 0 (log scale)",
    aria=ARIA_ERROR, axis_ticks=(0, 6),
    caption="The error |uθ − u| of the first velocity of the final network (seed 0) at the last time t = 2, for "
            "each weighting. All three maps use the same log color scale; its low end is the 5th percentile of all "
            "values, and smaller errors get the lightest color. Darker is a larger error. Hover, or focus the "
            "chart and use the arrow keys, to read the values.",
    fmt=sci, hover_every=2,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 4. the part of the pressure error that depends only on t, seed 0 ---  PROBLEM: new for this problem
top = max(abs(v) for m in METHODS for v in offset[m])
yl = math.ceil(top / 0.02) * 0.02
html = line_chart(
    ts_grid, offset, logy=False, y_range=(-yl, yl), x_ticks=[(v, f"{v:g}") for v in (0, 0.5, 1, 1.5, 2)],
    y_ticks=[(v, f"{v:+.2f}" if v else "0") for v in [round(-yl + 0.02 * i, 2) for i in range(round(2 * yl / 0.02) + 1)]],
    x_title="Time t", y_title="Mean pressure error at each time, seed 0",
    aria=ARIA_OFFSET,
    caption="For each time t of the test grid, the mean over x and y of the pressure error pθ − p of the final "
            "network (seed 0), minus the mean over all times. The error measure in the table removes only the "
            "mean over all times, so this curve stays in it. Hover or use the arrow keys to read the values.",
    heads=[f"t = {v:g}" for v in ts_grid], fmt=lambda v: f"{v:+.4f}",
)
(HERE / "fig-offset.html").write_text(html, encoding="utf-8")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    mw = st.mean(pw["mom_x"]["w"])
    for t in ("mom_x", "cont"):
        tt = [q[2] for q in pw[t]["x"]]
        bins = [0, 0.1, 0.5, 1.0, 1.5, 1.9, 2.01]
        means = [st.mean([w / mw for d, w in zip(tt, pw[t]["w"]) if a <= d < b] or [float("nan")])
                 for a, b in zip(bins, bins[1:])]
        print(f"{LABEL[m]} seed 0 {t} weight / mean mom_x weight, by time {bins}:",
              [f"{v:.2f}" for v in means], f"max {max(pw[t]['w']) / mw:.1f}")

figs = ["fig-solution.html", "fig-training.html", "fig-error.html", "fig-offset.html"]
print("wrote", ", ".join(figs))
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
