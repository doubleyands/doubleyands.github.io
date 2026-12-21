"""Numbers and charts for the Problem 20 post, from results/*.json (standard library only).

Prints the summary table and writes six HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  the exact solution, the 64 data points of seed 0, and the final prediction of each weighting (seed 0)
  fig-k.html         the learned stiffness k during training (median of 5 seeds) per weighting
  fig-mu.html        the learned damping mu during training (median of 5 seeds) per weighting
  fig-weights.html   weight of the data term / weight of the equation term during training (median of 5 seeds)
  fig-training.html  relative L2 error of u during training (median of 5 seeds) per weighting
  fig-error.html     pointwise error |u - exact| over t (seed 0)
Copied from 19-inverse-heat/figure.py (the line chart) and 03-oscillator/figure.py (the 1D charts).
The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/20-inverse-oscillator/figure.py
"""

import json
import math
import statistics as st
from html import escape
from pathlib import Path

HERE = Path(__file__).parent
RES = HERE / "results"
METHODS = ["ntk", "rba", "brdr"]
LABEL = {"ntk": "NTK", "rba": "RBA", "brdr": "BRDR", "true": "true value", "exact": "exact u"}
COLOR = {"ntk": "#2a78d6", "rba": "#eb6834", "brdr": "#1baf7a", "true": "#8e8e93", "exact": "#8e8e93"}  # fixed for the whole series
DASH = {"true": "6 4", "exact": "6 4"}
SEEDS = range(5)

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
t = [row[0] for row in ref["x"]]
u = [row[0] for row in ref["u"]]
pred = {m: [p[0] if isinstance(p, list) else p for p in runs[m][0]["prediction"]] for m in METHODS}
# PROBLEM: inverse problem with two unknowns, trained as logs
TRUE = {k[4:]: math.exp(v) for k, v in runs["ntk"][0]["true_params"].items()}  # mu = 4, k = 400
par = lambda h, name: math.exp(h["params"]["log_" + name])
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


def first_below(r, level):
    return next((h["step"] for h in r["history"] if h["step"] > 0 and h["error"][0] < level), None)


def data_ratio(m, w):  # PROBLEM
    """Mean weight of the data term / mean weight of the equation term, as it enters the loss.
    RBA weights are squared in the loss ((lambda r)^2), so its ratio is squared (with the mean lambda)."""
    if m == "ntk":
        return w["data"] / w["pde"]
    r = w["data"][0] / w["pde"][0]
    return r * r if m == "rba" else r


summary = {}
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    s = summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                      "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                      "status": sorted({r["status"] for r in runs[m]}), "final": fin, "adam": ad,
                      "first_below_0.5": [first_below(r, 0.5) for r in runs[m]],
                      "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                      "mse_final": [r["history"][-1]["mse"] for r in runs[m]],
                      "mse_adam_end": [adam_end(r)["mse"] for r in runs[m]],
                      "mse_step100": [r["history"][1]["mse"] for r in runs[m]],
                      "data_ratio": {str(k): [data_ratio(m, next(h for h in r["history"] if h["step"] == k)["weights"])
                                              for r in runs[m]] for k in (100, 1000, 5000, 19900)}}
    for name in ("mu", "k"):  # PROBLEM: the learned parameters
        pf = [par(r, name) for r in runs[m]]
        pa = [par(adam_end(r), name) for r in runs[m]]
        rel = [abs(p - TRUE[name]) / TRUE[name] for p in pf]
        s[name] = {"final": pf, "adam": pa, "rel_error": rel, "rel_mean": st.mean(rel), "rel_std": st.stdev(rel),
                   "rel_adam": [abs(p - TRUE[name]) / TRUE[name] for p in pa]}
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.1f}x  {s['status']}")
    for name in ("mu", "k"):
        q = s[name]
        print(f"      {name} rel. error {q['rel_mean']:.2e} ± {q['rel_std']:.1e} (min {min(q['rel_error']):.2e}, "
              f"max {max(q['rel_error']):.2e}); after Adam {min(q['rel_adam']):.1e}-{max(q['rel_adam']):.1e}")
    for i in SEEDS:
        mf, ma, m1 = s["mse_final"][i], s["mse_adam_end"][i], s["mse_step100"][i]
        print(f"      s{i} final {fin[i]:.2e} adam {ad[i]:.2e}  mu {s['mu']['final'][i]:.5f} (adam {s['mu']['adam'][i]:.3f})"
              f"  k {s['k']['final'][i]:.4f} (adam {s['k']['adam'][i]:.2f})  error<0.5 at {s['first_below_0.5'][i]}"
              f" <0.01 at {s['first_below_0.01'][i]}  mse step 100 pde {m1['pde']:.1e} data {m1['data']:.2e};"
              f" adam end pde {ma['pde']:.1e} data {ma['data']:.1e}; final pde {mf['pde']:.1e} data {mf['data']:.1e}"
              f"  data/pde weight " + " ".join(f"{k}:{v[i]:.3g}" for k, v in s["data_ratio"].items()))
(HERE / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

data_t = [x[0] for x in runs["rba"][0]["point_weights"]["data"]["x"]]  # seed 0; the points depend only on the seed
assert len(data_t) == runs["rba"][0]["points"]["data"]
assert data_t == [x[0] for x in runs["brdr"][0]["point_weights"]["data"]["x"]]
exact = lambda v: math.exp(-2 * v) * (math.cos(math.sqrt(396) * v) + 2 / math.sqrt(396) * math.sin(math.sqrt(396) * v))
print(f"seed 0 data: {len(data_t)} times from {min(data_t):.4f} to {max(data_t):.4f}; mean u^2 at the data points "
      f"{st.mean(exact(v) ** 2 for v in data_t):.3f} (= the data mse of u = 0); mean u^2 on the test grid {st.mean(v * v for v in u):.3f}")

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

ARIA_SOLUTION = (  # PROBLEM: checked against the printed numbers
    "The exact solution of the damped oscillator on [0, 1], dashed gray: about three oscillations that shrink from 1 "
    "to about 0.14. 64 black dots on the dashed line are the data of seed 0. The NTK and BRDR predictions of seed 0 "
    "lie on the dashed line. The RBA prediction starts near 1.14, crosses 0 earlier than the exact solution, "
    "swings further below 0, oscillates more slowly, and is close to 0 after t = 0.5.")
ARIA_K = (
    "Median learned stiffness k of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. All start at 100. "
    "NTK rises to about 400, the true value, by step 3,000 and stays there. RBA falls slowly to about 48 by the end "
    "of Adam, then rises in L-BFGS to about 246. BRDR stays near 98 for about 8,000 steps, rises slowly to 127 at "
    "the end of Adam, then jumps in L-BFGS and reaches 400.")
ARIA_MU = (
    "Median learned damping mu of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. All start at 1. "
    "NTK rises to about 10 near step 2,000, then falls back to 4, the true value, by step 4,000. RBA rises slowly "
    "to about 2.9 at the end of Adam, then jumps to about 16 in L-BFGS and ends near 11. BRDR stays near 1 until "
    "step 5,000, rises to about 13 at the end of Adam, then falls in L-BFGS to 4.")
ARIA_WEIGHTS = (
    "Median ratio of the data weight to the equation weight during training, on a log scale. NTK starts near 9,000 "
    "and rises to about 120,000 at the end of Adam. BRDR starts at 1, is about 2 at step 100, rises to about 28 at step 1,000 and stays "
    "between about 100 and 330 after that. RBA stays near 1, between about 0.2 and 1.5.")
ARIA_TRAINING = (
    "Median relative L2 error of u of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. NTK starts "
    "near 0.86, falls below 0.1 near step 3,000, and ends Adam near 4e-3. L-BFGS brings it to about 4e-6. RBA stays "
    "at about 1 during the whole Adam part and ends near 0.75 after L-BFGS. BRDR stays near 1 for about 8,000 steps, "
    "falls slowly to about 0.8 at the end of Adam, and then falls fast in L-BFGS to about 9e-4.")
ARIA_ERROR = (
    "Pointwise error of the final network over t from 0 to 1, seed 0, on a log scale. NTK is about 1e-6, at most "
    "4e-6. BRDR is about 1e-4, at most 3.6e-4. RBA is between about 0.01 and 0.7, largest near t = 0.06.")

steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
STEP_TICKS = [(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)]
X_TICKS = [(v, f"{v:g}") for v in (0, 0.2, 0.4, 0.6, 0.8, 1)]

# --- 1. exact solution, data points and final predictions (seed 0) ---  PROBLEM
gaps = {m: max(abs(p - q) for p, q in zip(pred[m], u)) for m in METHODS}
print("largest gap, seed 0:", {m: f"{v:.2e}" for m, v in gaps.items()})
for m in METHODS:
    for a, b in [(0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 1.01)]:
        sel = [i for i, v in enumerate(t) if a <= v < b]
        rms = lambda vals: math.sqrt(st.mean(x * x for x in vals))
        print(f"   {LABEL[m]} seed 0, t in [{a}, {b}): RMS prediction {rms(pred[m][i] for i in sel):.3f}, "
              f"RMS exact {rms(u[i] for i in sel):.3f}, RMS error {rms(pred[m][i] - u[i] for i in sel):.1e}")
series = {"exact": u, **{m: pred[m] for m in METHODS}}
html = line_chart(
    t, series, logy=False, y_range=(-1.05, 1.25), x_ticks=X_TICKS,
    y_ticks=[(v, f"{v:g}".replace("-", "−")) for v in (-1, -0.5, 0, 0.5, 1)], x_title="t",
    y_title="u(t): exact, data (seed 0) and final predictions (seed 0)",
    aria=ARIA_SOLUTION,
    caption=f"The exact solution (gray dashed), the {len(data_t)} data points of seed 0 (black dots), and the final "
            f"prediction of each weighting for seed 0. The NTK and BRDR lines lie on the dashed line (largest gaps "
            f"{sci(gaps['ntk'])} and {sci(gaps['brdr'])}). Hover over the chart, or focus it and use the arrow keys, to "
            "read the values.",
    heads=[f"t = {v:.3f}" for v in t], fmt=lambda v: f"{v:.4f}", table_every=25,
)
W, L, R, T, B, Y0, Y1 = 680, 72, 560, 30, 340, -1.05, 1.25
dots = "".join(f'<circle cx="{L + (R - L) * v:.1f}" cy="{T + (B - T) * (Y1 - exact(v)) / (Y1 - Y0):.1f}" r="3" '
               f'fill="#1d1d1f" pointer-events="none"/>' for v in data_t)
html = html.replace('<line x1="0" x2="0"', dots + '<line x1="0" x2="0"', 1)
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")

# --- 2, 3. the learned k and mu during training, median of 5 seeds ---  PROBLEM: new for this problem
for name, fname, aria, y_ticks, y_range, title in [
        ("k", "fig-k.html", ARIA_K, (30, 100, 200, 400), (30, 600), "Learned stiffness k, median of 5 seeds"),
        ("mu", "fig-mu.html", ARIA_MU, (1, 2, 4, 10, 20), (0.8, 25), "Learned damping μ, median of 5 seeds")]:
    med = {m: [st.median(par(r["history"][i], name) for r in runs[m]) for i in range(len(steps))] for m in METHODS}
    med["true"] = [TRUE[name]] * len(steps)
    for k in (1, 10, 20, 30, 40, 50, 80, 100, 150, n_adam - 1, n_adam, n_adam + 1, n_adam + 2, n_adam + 5,
              n_adam + 10, len(steps) - 1):
        print(f"step {steps[k]}: median {name}", {m: f"{med[m][k]:.3f}" for m in METHODS})
    sym = "k" if name == "k" else "μ"
    html = line_chart(
        steps, med, logy=True, y_range=y_range, x_ticks=STEP_TICKS, y_ticks=[(v, f"{v:g}") for v in y_ticks],
        x_title="Training step (Adam, then L-BFGS iterations)", y_title=title, vlines=[(adam_steps, "L-BFGS")],
        aria=aria,
        caption=f"Median over 5 seeds of the learned {sym}, logged every 100 steps (no smoothing). Training starts at "
                f"{sym} = {1 if name == 'mu' else 100}; the true value is {TRUE[name]:g} (gray dashed line). The y axis "
                "is on a log scale. The dashed vertical line marks the switch to L-BFGS. Hover over the chart, or "
                "focus it and use the arrow keys, to read the values.",
        heads=[f"step {s:,}" for s in steps], fmt=lambda v: f"{v:.3f}", table_every=10,
    )
    (HERE / fname).write_text(html, encoding="utf-8")

# --- 4. data weight / equation weight during training, median of 5 seeds ---  PROBLEM
ratio = {m: [st.median(data_ratio(m, r["history"][i]["weights"]) for r in runs[m]) for i in range(len(steps))]
         for m in METHODS}
for k in (1, 10, 50, 100, n_adam - 1):
    print(f"step {steps[k]}: median data/pde weight", {m: f"{ratio[m][k]:.3g}" for m in METHODS})
html = line_chart(
    steps, ratio, logy=True, y_range=(0.1, 1e6), x_ticks=STEP_TICKS, y_ticks=log_ticks(0.1, 1e6),
    x_title="Training step (Adam, then L-BFGS iterations)", y_title="Weight of the data term / weight of the equation",
    vlines=[(adam_steps, "L-BFGS")], aria=ARIA_WEIGHTS,
    caption="Median over 5 seeds of the mean weight of the 64 data points divided by the mean weight of the 1,024 "
            "equation points, as they enter the loss (for RBA the weight is squared in the loss, so the ratio is "
            "squared too). The weights stay fixed during L-BFGS. Log scale. Hover or use the arrow keys to read the "
            "values.",
    heads=[f"step {s:,}" for s in steps], fmt=lambda v: f"{v:.3g}", table_every=10,
)
(HERE / "fig-weights.html").write_text(html, encoding="utf-8")

# --- 5. training curves: median over seeds at each logged step ---
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
# Adam makes the error jump up and down; a rolling median over 11 logs (about 1,000 steps) shows the trend.
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 1, 10, 20, 30, 40, 50, 80, 100, 150, n_adam - 1, n_adam, n_adam + 5, n_adam + 10, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median error", {m: f"{med[m][k]:.2e}" for m in METHODS})
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi), x_ticks=STEP_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error of u, median of 5 seeds", vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error of u on 501 test points, logged every 100 steps. In the "
            "Adam part, the line is a rolling median over about 1,000 steps, because the raw error jumps up and down "
            "from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, or focus it "
            "and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 6. pointwise error of seed 0 over t ---
err = {m: [abs(p - q) for p, q in zip(pred[m], u)] for m in METHODS}
all_err = sorted(e for v in err.values() for e in v)
lo = 10.0 ** math.floor(math.log10(max(1e-12, all_err[len(all_err) // 20])))  # 5th percentile; deeper dips are cut
hi = 10.0 ** math.ceil(math.log10(all_err[-1]))
html = line_chart(
    t, err, logy=True, y_range=(lo, hi), x_ticks=X_TICKS, y_ticks=log_ticks(lo, hi), x_title="t",
    y_title="Pointwise error |uθ(t) − u(t)|, seed 0", aria=ARIA_ERROR,
    caption="Error of the final network (seed 0) at the 501 test points. The sharp dips are places where the error "
            "changes sign; the deepest ones are cut at the bottom of the chart. Hover or use the arrow keys to read "
            "the values.",
    heads=[f"t = {v:.3f}" for v in t], fmt=sci, table_every=25,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")
for m in METHODS:
    print(f"{LABEL[m]} seed 0 pointwise error: median {st.median(err[m]):.1e}, largest {max(err[m]):.1e} at t = {t[err[m].index(max(err[m]))]:.3f}")

figs = ["fig-solution.html", "fig-k.html", "fig-mu.html", "fig-weights.html", "fig-training.html", "fig-error.html"]
print("wrote", ", ".join(figs))
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
