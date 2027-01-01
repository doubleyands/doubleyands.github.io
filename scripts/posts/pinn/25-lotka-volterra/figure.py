"""Numbers and charts for the Problem 25 post, from results/*.json (standard library only).

Prints the summary table and writes five HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-prey.html      the reference prey x(t) and the final prediction of each weighting (seed 0), log scale
  fig-predator.html  the reference predator y(t) and the final prediction of each weighting (seed 0)
  fig-training.html  relative L2 error of x during training (median of 5 seeds) per weighting
  fig-ntk.html       relative L2 error of x during training for the NTK seeds one by one (no smoothing)
  fig-error.html     pointwise error |x - reference| over t (seed 0)
Copied from 20-inverse-oscillator/figure.py (the line chart and the 1D charts).
The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/25-lotka-volterra/figure.py
"""

import json
import math
import statistics as st
from html import escape
from pathlib import Path

HERE = Path(__file__).parent
RES = HERE / "results"
METHODS = ["ntk", "rba", "brdr"]
# PROBLEM: extra series for the NTK seed chart
LABEL = {"ntk": "NTK", "rba": "RBA", "brdr": "BRDR", "exact": "reference",
         "s0": "NTK seed 0", "s4": "NTK seed 4", "good": "NTK seeds 1–3"}
COLOR = {"ntk": "#2a78d6", "rba": "#eb6834", "brdr": "#1baf7a", "exact": "#8e8e93",  # fixed for the whole series
         "s0": "#2a78d6", "s4": "#eda100", "good": "#8e8e93"}
DASH = {"exact": "6 4", "good": "6 4"}
SEEDS = range(5)
A, B, C, D = 2 / 3, 4 / 3, 1.0, 1.0  # PROBLEM: x' = a x - b x y, y' = d x y - c y
OUTS = ["x", "y"]

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
t = [row[0] for row in ref["x"]]
u = {o: [row[k] for row in ref["u"]] for k, o in enumerate(OUTS)}
# PROBLEM: the prediction is stored as x, y of each test point in turn
pred = {m: {o: runs[m][0]["prediction"][k::2] for k, o in enumerate(OUTS)} for m in METHODS}
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def decade(k):
    return {0: "1", 1: "10"}.get(k, "10" + str(k).translate(SUP))


def sci(v):
    if v == 0:
        return "0"
    e = math.floor(math.log10(abs(v)))
    return f"{v / 10 ** e:.2f}×10{str(e).translate(SUP)}" if not -2 <= e <= 2 else f"{v:.3g}"


def adam_end(r):
    return [h for h in r["history"] if h["phase"] == "adam"][-1]


summary = {}
for m in METHODS:
    s = summary[m] = {"status": sorted({r["status"] for r in runs[m]})}
    for k, o in enumerate(OUTS):
        fin = [r["error"][k] for r in runs[m]]
        ad = [adam_end(r)["error"][k] for r in runs[m]]
        s[o] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin), "final": fin,
                "adam": ad, "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad)}
        print(f"{LABEL[m]:5s} {o} final {st.mean(fin):.2e} ± {st.stdev(fin):.1e} (min {min(fin):.2e}, max {max(fin):.2e})"
              f"   after Adam: median {st.median(ad):.2e} (min {min(ad):.2e}, max {max(ad):.2e})"
              f"  L-BFGS gain (medians) {st.median(ad) / st.median(fin):.1f}x  {s['status']}")
    s["mse_final"] = [r["history"][-1]["mse"] for r in runs[m]]
    s["mse_adam_end"] = [adam_end(r)["mse"] for r in runs[m]]
    s["weights_adam_end"] = [adam_end(r)["weights"] for r in runs[m]]
    s["best"] = [min((h["error"][0], h["step"]) for h in r["history"]) for r in runs[m]]
    for i in SEEDS:
        mf, ma = s["mse_final"][i], s["mse_adam_end"][i]
        w = s["weights_adam_end"][i]
        wtxt = " ".join(f"{k}:{v:.3g}" for k, v in w.items()) if m == "ntk" else ""
        print(f"      s{i} final x {s['x']['final'][i]:.2e} y {s['y']['final'][i]:.2e}  adam x {s['x']['adam'][i]:.2e}"
              f"  best x {s['best'][i][0]:.2e} at {s['best'][i][1]}  final mse "
              + " ".join(f"{k} {v:.1e}" for k, v in mf.items()) + "  adam end mse "
              + " ".join(f"{k} {v:.1e}" for k, v in ma.items()) + "  " + wtxt)
# PROBLEM: the two NTK seeds that fail, against the three that work
good = [i for i in SEEDS if runs["ntk"][i]["error"][0] < 0.01]
bad = [i for i in SEEDS if i not in good]
g = [runs["ntk"][i]["error"][0] for i in good]
summary["ntk_good"] = {"seeds": good, "x": g, "y": [runs["ntk"][i]["error"][1] for i in good]}
print(f"NTK seeds {good}: x {st.mean(g):.2e} ± {st.stdev(g):.1e} (min {min(g):.2e}, max {max(g):.2e}); failed seeds {bad}")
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


# PROBLEM: checked against the printed numbers
ARIA_PREY = (
    "Prey population x over t from 0 to 12, seed 0, on a log scale. The reference, dashed gray, goes around its "
    "cycle one and a half times: it falls from 1 to about 0.49 near t = 2, rises to about 1.78 near t = 6.6, and "
    "falls again. The RBA and BRDR predictions lie on the dashed line. The NTK prediction is below the reference "
    "from t = 0.3 to t = 6.1 (0.58 against 0.81 at t = 4), then keeps rising on a straight line in the log scale and reaches about 85 at t = 12.")
ARIA_PREDATOR = (
    "Predator population y over t from 0 to 12, seed 0. The reference, dashed gray, falls from 1 to about 0.2 near "
    "t = 4.6, rises back to 1 near t = 8, and falls again. The RBA and BRDR predictions lie on the dashed line. "
    "The NTK prediction is a little above the reference until t = 3.5, then falls below it, is under 0.1 from "
    "t = 5.1 and under 0.01 from t = 7, and stays at about 0 until t = 12.")
ARIA_TRAINING = (
    "Median relative L2 error of x of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. All start "
    "between 0.3 and 0.8. RBA and BRDR are near 0.1 at step 1,000. BRDR goes lowest in Adam, to about 4e-5 at the "
    "end. RBA ends Adam near 1e-3, NTK near 5e-3. In L-BFGS, NTK falls to about 7e-5, RBA to about 1.3e-4, and "
    "BRDR stays near 3.7e-5.")
ARIA_NTK = (
    "Relative L2 error of x during training for the NTK runs, on a log scale. Seed 0 is between 0.87 and 0.93 "
    "for all of Adam, then rises in L-BFGS to about 22. Seed 4 falls to about 1e-4 at step 9,100, jumps to "
    "about 0.7 at step 9,400, stays between 0.7 and 1.35 for the rest of Adam, and then rises in L-BFGS to about "
    "24. The median of seeds 1 to 3 falls to about 3e-3 at the end of Adam and to about 7e-5 in L-BFGS.")
ARIA_ERROR = (
    "Pointwise error in x of the final network over t from 0 to 12, seed 0, on a log scale. BRDR is about 3e-5, "
    "at most 1.1e-4. RBA is about 1e-4, at most 4.6e-4. NTK grows from about 1e-3 near t = 0 to about 0.3 "
    "near t = 5, dips near t = 6 where its x crosses the reference, and then grows to about 84 at t = 12.")

steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
STEP_TICKS = [(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)]
X_TICKS = [(v, f"{v:g}") for v in range(0, 13, 2)]
HEADS_T = [f"t = {v:.2f}" for v in t]

# --- numbers for the text (PROBLEM) ---
ymin = min(u["y"])
print(f"reference: x from {min(u['x']):.4f} to {max(u['x']):.4f}, y from {ymin:.4f} (t = {t[u['y'].index(ymin)]:.2f}) to {max(u['y']):.4f}")
V = lambda x, y: D * x - C * math.log(x) + B * y - A * math.log(y)
print(f"reference: V = {V(1, 1):.6f} at t = 0, {V(u['x'][-1], u['y'][-1]):.6f} at t = 12; period check: y back to "
      f"{max(u['y'][300:]):.4f} at t = {t[300 + u['y'][300:].index(max(u['y'][300:]))]:.2f}")
h = t[1] - t[0]
for m in METHODS:  # residuals of the seed 0 prediction by central differences on the test grid
    x, y = pred[m]["x"], pred[m]["y"]
    rx = [(x[i + 1] - x[i - 1]) / (2 * h) - (A * x[i] - B * x[i] * y[i]) for i in range(1, len(t) - 1)]
    ry = [(y[i + 1] - y[i - 1]) / (2 * h) - (D * x[i] * y[i] - C * y[i]) for i in range(1, len(t) - 1)]
    tot = sum(a * a + b * b for a, b in zip(rx, ry))
    share = {f"{a}-{a + 2}": sum(rx[i] ** 2 + ry[i] ** 2 for i in range(len(rx)) if a <= t[i + 1] < a + 2) / tot
             for a in range(0, 12, 2)}
    print(f"{LABEL[m]} seed 0 residual (central differences): mse x {st.mean(v * v for v in rx):.2e} "
          f"y {st.mean(v * v for v in ry):.2e}; share by t: " + " ".join(f"{k}:{100 * v:.1f}%" for k, v in share.items()))
x0, y0 = pred["ntk"]["x"], pred["ntk"]["y"]
i8 = min(range(len(t)), key=lambda i: abs(t[i] - 8))
print(f"NTK seed 0: x(0) {x0[0]:.4f}, y(0) {y0[0]:.4f}; x(12) {x0[-1]:.2f}; growth rate of x on [8, 12] "
      f"{math.log(x0[-1] / x0[i8]) / (t[-1] - t[i8]):.4f} (a = {A:.4f}); y below 0.1 from t = "
      f"{t[next(i for i, v in enumerate(y0) if v < 0.1)]:.2f}, below 0.01 from t = "
      f"{t[next(i for i, v in enumerate(y0) if v < 0.01)]:.2f}; |y| after t = 8 at most {max(abs(v) for v in y0[i8:]):.4f}")
for tv in (2, 4, 4.5, 6, 8):
    i = min(range(len(t)), key=lambda k: abs(t[k] - tv))
    print(f"   t = {t[i]:.2f}: reference x {u['x'][i]:.4f} y {u['y'][i]:.4f}; NTK seed 0 x {x0[i]:.4f} y {y0[i]:.4f}")
for m in METHODS:
    for i in SEEDS:
        e = [hh["error"][0] for hh in runs[m][i]["history"][:n_adam]]
        jumps = sum(1 for a, b in zip(e, e[1:]) if b > 10 * a)
        below = next((hh["step"] for hh in runs[m][i]["history"] if hh["error"][0] < 0.01), None)
        print(f"   {LABEL[m]} s{i}: error of x below 0.01 first at step {below}; 10x jumps in Adam {jumps}")
for i in bad:
    hist = runs["ntk"][i]["history"]
    big = [(hh["step"], hh["loss"], hh["error"][0]) for hh in hist[:n_adam] if hh["error"][0] > 0.5 and hh["step"] > 0]
    print(f"NTK s{i}: first log with x error > 0.5 after step 0: step {big[0][0]} (loss {big[0][1]:.2g}, error {big[0][2]:.2f}); "
          f"loss at the end of Adam {hist[n_adam - 1]['loss']:.3g}, after L-BFGS {hist[-1]['loss']:.3g}; x error "
          f"{hist[n_adam - 1]['error'][0]:.2f} -> {hist[-1]['error'][0]:.1f}")
    for k in range(len(hist) - 1):
        if 9000 <= hist[k]["step"] <= 9500:
            print(f"      step {hist[k]['step']}: loss {hist[k]['loss']:.2g}, x error {hist[k]['error'][0]:.2g}")
for m in ("rba", "brdr"):  # point weights of seed 0, mean per 2 time units / overall mean
    for term in ("pde_x", "pde_y"):
        pw = runs[m][0]["point_weights"][term]
        tx, w = [p[0] for p in pw["x"]], pw["w"]
        mw = st.mean(w)
        print(f"{LABEL[m]} seed 0 {term} weight / mean: " + " ".join(
            f"[{a},{a + 2}):{st.mean(w[j] for j in range(len(w)) if a <= tx[j] < a + 2) / mw:.2f}" for a in range(0, 12, 2))
            + f"  max {max(w) / mw:.2f}")

# --- 1. prey x(t), seed 0, log scale ---
series = {"exact": u["x"], **{m: pred[m]["x"] for m in METHODS}}
gaps = {m: {o: max(abs(p - q) for p, q in zip(pred[m][o], u[o])) for o in OUTS} for m in METHODS}
print("largest gap, seed 0:", {m: {o: f"{v:.2e}" for o, v in g.items()} for m, g in gaps.items()})
html = line_chart(
    t, series, logy=True, y_range=(0.3, 100), x_ticks=X_TICKS,
    y_ticks=[(v, f"{v:g}") for v in (0.3, 1, 3, 10, 30, 100)], x_title="t",
    y_title="Prey x(t): reference and final predictions (seed 0)", aria=ARIA_PREY,
    caption=f"The reference prey population (gray dashed, RK4) and the final prediction of each weighting for seed 0. "
            f"The y axis is on a log scale. The RBA and BRDR lines lie on the dashed line (largest gaps "
            f"{sci(gaps['rba']['x'])} and {sci(gaps['brdr']['x'])}). Hover over the chart, or focus it and use the arrow "
            "keys, to read the values.",
    heads=HEADS_T, fmt=lambda v: f"{v:.4f}", table_every=25,
)
(HERE / "fig-prey.html").write_text(html, encoding="utf-8")

# --- 2. predator y(t), seed 0 ---
series = {"exact": u["y"], **{m: pred[m]["y"] for m in METHODS}}
html = line_chart(
    t, series, logy=False, y_range=(-0.05, 1.1), x_ticks=X_TICKS,
    y_ticks=[(v, f"{v:g}") for v in (0, 0.25, 0.5, 0.75, 1)], x_title="t",
    y_title="Predator y(t): reference and final predictions (seed 0)", aria=ARIA_PREDATOR,
    caption=f"The reference predator population (gray dashed) and the final prediction of each weighting for seed 0. "
            f"The RBA and BRDR lines lie on the dashed line (largest gaps {sci(gaps['rba']['y'])} and "
            f"{sci(gaps['brdr']['y'])}). Hover over the chart, or focus it and use the arrow keys, to read the values.",
    heads=HEADS_T, fmt=lambda v: f"{v:.4f}", table_every=25,
)
(HERE / "fig-predator.html").write_text(html, encoding="utf-8")

# --- 3. training curves: median over seeds at each logged step ---
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
# Adam makes the error jump up and down; a rolling median over 11 logs (about 1,000 steps) shows the trend.
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 1, 10, 20, 30, 50, 80, 100, 150, n_adam - 1, n_adam, n_adam + 5, n_adam + 10, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median error of x", {m: f"{med[m][k]:.2e}" for m in METHODS})
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi), x_ticks=STEP_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error of x, median of 5 seeds", vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error of the prey x on 601 test points, logged every 100 steps. "
            "In the Adam part, the line is a rolling median over about 1,000 steps, because the raw error jumps up "
            "and down from one log to the next. For NTK the median is a good seed; the two failed seeds are in the "
            "next chart. The dashed line marks the switch to L-BFGS. Hover over the chart, or focus it and use the "
            "arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 4. the NTK seeds one by one (PROBLEM: new for this problem) ---
nt = {"s0": [hh["error"][0] for hh in runs["ntk"][0]["history"]],
      "s4": [hh["error"][0] for hh in runs["ntk"][4]["history"]],
      "good": [st.median(runs["ntk"][j]["history"][i]["error"][0] for j in good) for i in range(len(steps))]}
assert bad == [0, 4]
html = line_chart(
    steps, nt, logy=True, y_range=(1e-5, 100), x_ticks=STEP_TICKS, y_ticks=log_ticks(1e-5, 100),
    x_title="Training step (Adam, then L-BFGS iterations)", y_title="Relative L2 error of x, NTK",
    vlines=[(adam_steps, "L-BFGS")], aria=ARIA_NTK,
    caption="Relative L2 error of the prey x for the NTK runs, logged every 100 steps, with no smoothing. Seed 0 "
            "(blue) and seed 4 (yellow) are the two failed seeds. The gray dashed line is the median of the other "
            "three seeds. Log scale. Hover or use the arrow keys to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-ntk.html").write_text(html, encoding="utf-8")

# --- 5. pointwise error of x, seed 0 ---
err = {m: [abs(p - q) for p, q in zip(pred[m]["x"], u["x"])] for m in METHODS}
all_err = sorted(e for v in err.values() for e in v)
lo = 10.0 ** math.floor(math.log10(max(1e-12, all_err[len(all_err) // 20])))  # 5th percentile; deeper dips are cut
hi = 10.0 ** math.ceil(math.log10(all_err[-1]))
html = line_chart(
    t, err, logy=True, y_range=(lo, hi), x_ticks=X_TICKS, y_ticks=log_ticks(lo, hi), x_title="t",
    y_title="Pointwise error |xθ(t) − x(t)|, seed 0", aria=ARIA_ERROR,
    caption="Error of the final network (seed 0) in the prey x at the 601 test points. The sharp dips are places "
            "where the error changes sign; the deepest ones are cut at the bottom of the chart. Hover or use the "
            "arrow keys to read the values.",
    heads=HEADS_T, fmt=sci, table_every=25,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")
for m in METHODS:
    for o in OUTS:
        e = [abs(p - q) for p, q in zip(pred[m][o], u[o])]
        half = [e[i] for i in range(len(t)) if t[i] >= 6]
        print(f"{LABEL[m]} seed 0 pointwise error of {o}: median {st.median(e):.1e}, largest {max(e):.1e} at "
              f"t = {t[e.index(max(e))]:.2f}; median on t < 6 {st.median(e[:len(e) - len(half)]):.1e}, on t >= 6 {st.median(half):.1e}")

figs = ["fig-prey.html", "fig-predator.html", "fig-training.html", "fig-ntk.html", "fig-error.html"]
print("wrote", ", ".join(figs))
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
