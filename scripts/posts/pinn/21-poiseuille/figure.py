"""Numbers and charts for the Problem 21 post, from results/*.json (standard library only).

Prints the summary table and writes four HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  color maps of the exact u and p
  fig-training.html  relative L2 error of u during training (median of 5 seeds) per weighting
  fig-error.html     color maps of the error |u - exact| (seed 0), log scale, one per weighting
  fig-outlet.html    RMS velocity error over y against x (seed 0)
Copied from 17-variable-diffusion/figure.py; the color maps come from ../heatmap.py
(with aspect=0.5, because the channel is 2 x 1). The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/21-poiseuille/figure.py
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
OUTS = ["u", "v", "p"]  # PROBLEM: three outputs; v is 0, so its error is an RMS value

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
X = ref["x"]  # (x, y) pairs, 'ij' order: x outer, y inner
nx, ny = ref["shape"]
xs_grid = [X[i * ny][0] for i in range(nx)]
ys_grid = [X[j][1] for j in range(ny)]
U = {o: [row[k] for row in ref["u"]] for k, o in enumerate(OUTS)}
pred = {m: {o: runs[m][0]["prediction"][k::3] for k, o in enumerate(OUTS)} for m in METHODS}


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


TERMS = ("mom_x", "mom_y", "cont", "wall", "inlet", "outlet")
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

ARIA_SOLUTION = (  # PROBLEM: checked against the printed numbers and a screenshot
    "Two color maps of the channel from x = 0 to 2 and y = 0 to 1, with one blue color scale from 0 to 1.6. Left: "
    "the exact u, which is light on the walls y = 0 and y = 1 and darkest along the middle line y = 0.5, the same "
    "at every x. Right: the exact pressure p, which is darkest at the inlet x = 0 (value 1.6) and fades evenly to "
    "white at the outlet x = 2 (value 0).")
ARIA_TRAINING = (
    "Median relative L2 error of u for the channel flow during training, on a log scale, for NTK, RBA and BRDR "
    "weighting. NTK and BRDR fall fast at first. NTK is lowest near step 2,700, at about 1.6e-3, then rises to "
    "about 7e-3 near step 6,000 and ends Adam at about 2.7e-3. BRDR stays the lowest for most of Adam and ends it "
    "at about 6.5e-4. RBA falls slowest at first, about 2.9e-2 at step 1,000, and ends Adam at about 1.5e-3. In "
    "the L-BFGS part, NTK drops to about 2.4e-4, BRDR to 4.2e-4 and RBA to 1.0e-3.")
ARIA_ERROR = (
    "Three color maps of the error of u for seed 0 on the 2 by 1 channel, one per weighting, on a shared log "
    "color scale from about 3e-6 to 6e-3. In all three maps, the error is light or medium in most of the channel "
    "and darkest in a band next to the outlet at x = 2. The band is darkest for RBA. Thin light lines mark where "
    "the error changes sign.")
ARIA_OUTLET = (
    "RMS velocity error of seed 0 over y, against x, on a log scale, for NTK, RBA and BRDR. From x = 0 to about "
    "1.4, the error stays nearly flat: about 2e-5 to 5e-5 for NTK, 3e-5 to 1e-4 for RBA and 6e-5 to 2e-4 for "
    "BRDR. After that it rises steeply for all three. At the outlet x = 2 it is 1.5e-3 for NTK, 2.8e-3 for BRDR "
    "and 6.3e-3 for RBA.")


# --- where the error is, seed 0 ---
for m in METHODS:
    eu = [p - q for p, q in zip(pred[m]["u"], U["u"])]
    ev = [p - q for p, q in zip(pred[m]["v"], U["v"])]
    ep = [p - q for p, q in zip(pred[m]["p"], U["p"])]
    vel = [a * a + b * b for a, b in zip(eu, ev)]
    k = max(range(len(vel)), key=lambda i: vel[i])
    near = [x >= 1.8 - 1e-9 for x, _ in X]
    print(f"{LABEL[m]} seed 0: largest velocity error {math.sqrt(vel[k]):.2e} at (x, y) = ({X[k][0]:.2f}, {X[k][1]:.2f}); "
          f"velocity RMS for x < 1.8 {math.sqrt(st.mean(v for v, n in zip(vel, near) if not n)):.1e}, "
          f"x >= 1.8 {math.sqrt(st.mean(v for v, n in zip(vel, near) if n)):.1e}, at x = 2 "
          f"{math.sqrt(st.mean(v for v, (x, _) in zip(vel, X) if x > 2 - 1e-9)):.1e}; share of squared velocity "
          f"error at x >= 1.8 {sum(v for v, n in zip(vel, near) if n) / sum(vel):.2f} (grid share {sum(near) / len(near):.2f})")
    print(f"      p error: mean {st.mean(ep):+.1e}, RMS {rms(ep):.1e}, RMS after removing the mean "
          f"{rms(e - st.mean(ep) for e in ep):.1e}, mean on x < 1.8 {st.mean(e for e, n in zip(ep, near) if not n):+.1e}, "
          f"mean at x = 2 {st.mean(e for e, (x, _) in zip(ep, X) if x > 2 - 1e-9):+.1e}")
    walls = [math.sqrt(v) for v, (x, y) in zip(vel, X) if y < 1e-9 or y > 1 - 1e-9]
    inlet = [math.sqrt(v) for v, (x, y) in zip(vel, X) if x < 1e-9]
    print(f"      velocity error RMS on the walls {rms(walls):.1e}, on the inlet {rms(inlet):.1e}")

# --- 1. exact u and p ---  PROBLEM: both >= 0, one blue scale
html = heatmap(
    [("Exact u (velocity along x)", U["u"]), ("Exact p (pressure)", U["p"])], xs=xs_grid, ys=ys_grid, cmap="blue",
    vrange=(0, 1.6), bar_ticks=[(v, f"{v:g}") for v in (0, 0.4, 0.8, 1.2, 1.6)], bar_title="u and p (one scale)",
    aria=ARIA_SOLUTION, axis_ticks=(0, 1, 2), y_axis_ticks=(0, 0.5, 1), aspect=0.5,
    caption="The exact solution on the channel 0 ≤ x ≤ 2, 0 ≤ y ≤ 1. Left: u = 4y(1 − y), the same parabola at "
            "every x. Right: p = 0.8(2 − x), which falls in a straight line to 0 at the outlet. The second velocity "
            "v is 0 everywhere. Both maps use one color scale; darker is larger. Hover, or focus the chart and use "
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
for k in (0, 2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 190, n_adam - 1, n_adam, n_adam + 2, len(steps) - 1):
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
    caption="Median over 5 seeds of the relative L2 error of u on the 101 × 51 test grid, logged every 100 steps. "
            "In the Adam part, the line is a rolling median over about 1,000 steps, because the raw error jumps up "
            "and down from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, "
            "or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 3. error maps of u, seed 0, orange, log scale shared by the three panels ---
err = {m: [abs(p - q) for p, q in zip(pred[m]["u"], U["u"])] for m in METHODS}
pool = sorted(v for m in METHODS for v in err[m])
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
html = heatmap(
    [(LABEL[m], err[m]) for m in METHODS], xs=xs_grid, ys=ys_grid, cmap="orange", log=True, vrange=(e_lo, e_hi),
    bar_ticks=[(10.0 ** k, decade(k)) for k in range(k0, k1 + 1)], bar_title="|uθ − u|, seed 0 (log scale)",
    aria=ARIA_ERROR, axis_ticks=(0, 1, 2), y_axis_ticks=(0, 1), aspect=0.5,
    caption="The error |uθ − u| of the first velocity of the final network (seed 0) on the test grid, for each "
            "weighting. The inlet is on the left (x = 0) and the outlet on the right (x = 2). All three maps use "
            "the same log color scale; its low end is the 5th percentile of all values, and smaller errors get the "
            "lightest color. Darker is a larger error. Hover, or focus the chart and use the arrow keys, to read "
            "the values.",
    fmt=sci, hover_every=4,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 4. RMS velocity error over y against x, seed 0 ---  PROBLEM: new for this problem
by_x = {m: [math.sqrt(st.mean((pred[m]["u"][i * ny + j] - U["u"][i * ny + j]) ** 2
                              + (pred[m]["v"][i * ny + j] - U["v"][i * ny + j]) ** 2 for j in range(ny)))
            for i in range(nx)] for m in METHODS}
for m in METHODS:
    print(LABEL[m], "seed 0 RMS velocity error over y at x = 0, 0.1, 0.5, 1, 1.5, 1.8, 1.9, 1.96, 2:",
          [f"{by_x[m][i]:.1e}" for i in (0, 5, 25, 50, 75, 90, 95, 98, 100)],
          f"median over x <= 1.5 {st.median(by_x[m][:76]):.1e}")
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in by_x.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in by_x.values())))
html = line_chart(
    xs_grid, by_x, logy=True, y_range=(lo, hi), x_ticks=[(v, f"{v:g}") for v in (0, 0.5, 1, 1.5, 2)],
    y_ticks=log_ticks(lo, hi), x_title="x (inlet at 0, outlet at 2)", y_title="RMS velocity error over y, seed 0",
    aria=ARIA_OUTLET,
    caption="The velocity error of the final network (seed 0), as the RMS of √((uθ − u)² + (vθ − v)²) over the 51 "
            "test points at the same x. Hover or use the arrow keys to read the values.",
    heads=[f"x = {v:.2f}" for v in xs_grid], fmt=sci, table_every=5,
)
(HERE / "fig-outlet.html").write_text(html, encoding="utf-8")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    mw = st.mean(pw["mom_x"]["w"])
    edges = [0, 0.5, 1, 1.5, 1.8, 1.9, 2.01]
    for t in ("mom_x", "cont"):
        means = [st.mean([w / mw for q, w in zip(pw[t]["x"], pw[t]["w"]) if a <= q[0] < b] or [float("nan")])
                 for a, b in zip(edges, edges[1:])]
        print(f"{LABEL[m]} seed 0 {t} weight / mean mom_x weight, bins in x {edges}:", [f"{v:.2f}" for v in means])
    print(f"{LABEL[m]} seed 0 outlet weight / mean mom_x weight: {st.mean(pw['outlet']['w']) / mw:.3g}")

figs = ["fig-solution.html", "fig-training.html", "fig-error.html", "fig-outlet.html"]
print("wrote", ", ".join(figs))
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
