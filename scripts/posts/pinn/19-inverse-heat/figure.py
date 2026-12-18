"""Numbers and charts for the Problem 19 post, from results/*.json (standard library only).

Prints the summary table and writes five HTML blocks (no blank lines) that sit directly
inside the Markdown post:
  fig-solution.html  color maps of the exact solution (with the 512 data points of seed 0) and the NTK prediction
  fig-kappa.html     the learned diffusivity kappa during training (median of 5 seeds) per weighting
  fig-training.html  relative L2 error during training (median of 5 seeds) per weighting
  fig-error.html     color maps of the error |u - exact| (seed 0), log scale, one per weighting
  fig-edge.html      RMS error against the distance to the nearest edge of the square (seed 0)
Copied from 17-variable-diffusion/figure.py; the color maps come from ../heatmap.py.
The parts marked PROBLEM are changed.

Run: python scripts/posts/pinn/19-inverse-heat/figure.py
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
LABEL = {"ntk": "NTK", "rba": "RBA", "brdr": "BRDR", "true": "true κ"}
COLOR = {"ntk": "#2a78d6", "rba": "#eb6834", "brdr": "#1baf7a", "true": "#8e8e93"}  # fixed for the whole series
DASH = {"true": "6 4"}
SEEDS = range(5)

runs = {m: [json.loads((RES / f"{m}-s{s}.json").read_text(encoding="utf-8")) for s in SEEDS] for m in METHODS}
ref = json.loads((RES / "reference.json").read_text(encoding="utf-8"))
X = ref["x"]  # (x, t) pairs, 'ij' order: x outer, t inner
u = [row[0] for row in ref["u"]]
nx, nt = ref["shape"]
xs_grid = [X[i * nt][0] for i in range(nx)]
ts_grid = [X[j][1] for j in range(nt)]
pred = {m: [p[0] if isinstance(p, list) else p for p in runs[m][0]["prediction"]] for m in METHODS}
edge = [min(x, t, 1 - x, 1 - t) for x, t in X]  # PROBLEM: distance to the nearest edge (walls, t = 0, t = 1)
KAPPA = math.exp(runs["ntk"][0]["true_params"]["log_kappa"])  # PROBLEM: inverse problem, true value 0.1
kappa = lambda h: math.exp(h["params"]["log_kappa"])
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
for m in METHODS:
    fin = [r["error"][0] for r in runs[m]]
    ad = [adam_end(r)["error"][0] for r in runs[m]]
    kf = [math.exp(r["params"]["log_kappa"]) for r in runs[m]]
    ka = [kappa(adam_end(r)) for r in runs[m]]
    ke = [abs(k - KAPPA) / KAPPA for k in kf]
    summary[m] = {"mean": st.mean(fin), "std": st.stdev(fin), "min": min(fin), "max": max(fin),
                  "adam_median": st.median(ad), "adam_min": min(ad), "adam_max": max(ad),
                  "status": sorted({r["status"] for r in runs[m]}),
                  "final": fin, "adam": ad,
                  # PROBLEM: the learned kappa and its relative error
                  "kappa_final": kf, "kappa_adam": ka, "kappa_rel_error": ke,
                  "kappa_rel_error_mean": st.mean(ke), "kappa_rel_error_std": st.stdev(ke),
                  "kappa_rel_error_adam": [abs(k - KAPPA) / KAPPA for k in ka],
                  "kappa_first_within_10pct": [next(h["step"] for h in r["history"] if abs(kappa(h) - KAPPA) < 0.1 * KAPPA) for r in runs[m]],
                  "kappa_first_within_1pct": [next(h["step"] for h in r["history"] if abs(kappa(h) - KAPPA) < 0.01 * KAPPA) for r in runs[m]],
                  "kappa_min": [min(kappa(h) for h in r["history"]) for r in runs[m]],
                  "first_below_0.01": [first_below(r, 0.01) for r in runs[m]],
                  "first_below_0.001": [first_below(r, 0.001) for r in runs[m]],
                  "rms_residual_final": [{k: math.sqrt(v) for k, v in r["history"][-1]["mse"].items()} for r in runs[m]],
                  "weight_ratio_data": [weight_ratio(r, "data") for r in runs[m]],
                  "weight_ratio_data_0": [weight_ratio(r, "data", 0) for r in runs[m]]}
    s = summary[m]
    print(f"{LABEL[m]:5s} final {s['mean']:.2e} ± {s['std']:.1e} (min {s['min']:.2e}, max {s['max']:.2e})"
          f"   after Adam: median {s['adam_median']:.2e} (min {s['adam_min']:.2e}, max {s['adam_max']:.2e})"
          f"  L-BFGS gain (medians) {s['adam_median'] / st.median(fin):.1f}x  {s['status']}")
    print(f"      kappa rel. error {s['kappa_rel_error_mean']:.2e} ± {s['kappa_rel_error_std']:.1e} "
          f"(min {min(ke):.2e}, max {max(ke):.2e});  after Adam {min(s['kappa_rel_error_adam']):.1e}-{max(s['kappa_rel_error_adam']):.1e}")
    for i in SEEDS:
        rr = s["rms_residual_final"][i]
        print(f"      s{i} final {fin[i]:.2e}  adam {ad[i]:.2e}  kappa {kf[i]:.6f} (adam {ka[i]:.5f}, lowest {s['kappa_min'][i]:.4f})"
              f"  within 10% at {s['kappa_first_within_10pct'][i]}  1% at {s['kappa_first_within_1pct'][i]}"
              f"  error<0.01 at {s['first_below_0.01'][i]}  <0.001 at {s['first_below_0.001'][i]}"
              f"  residual rms pde {rr['pde']:.1e} data {rr['data']:.1e}"
              f"  weight data/pde start {s['weight_ratio_data_0'][i]:.3g} end {s['weight_ratio_data'][i]:.3g}")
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




ARIA_SOLUTION = (  # PROBLEM: checked against the printed numbers
    "Two color maps on the square 0 <= x <= 1, 0 <= t <= 1, with one blue color scale. Left: the exact solution. At "
    "t = 0 it has two dark peaks near x = 0.2 and x = 0.8. The peaks merge into one bump, and the bump fades as t "
    "grows. The value is 0 on the walls x = 0 and x = 1. 512 black dots are spread at random over the square. "
    "Right: the NTK prediction for seed 0, which looks the same as the exact solution.")
ARIA_KAPPA = (
    "Median learned diffusivity kappa of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. All start "
    "at 1. RBA falls fastest: about 0.32 at step 1,000 and close to the true value 0.1 by step 4,000. NTK is about "
    "0.57 at step 1,000 and reaches about 0.10 near step 9,000. BRDR stays near 0.98 for the first 1,000 steps, "
    "is 0.67 at step 5,000, and reaches about 0.10 near step 12,000. All three stay at 0.1 to the end.")
ARIA_TRAINING = (
    "Median relative L2 error of u of 5 seeds during training, on a log scale, for NTK, RBA and BRDR. All start "
    "near 0.25 to 0.37. RBA falls below 0.01 near step 3,000 and then stays between about 7e-4 and 6e-3 in the "
    "Adam part. NTK falls more slowly, to about 5e-4 near step 13,700, and rises to about 2e-3 at the end of Adam. "
    "BRDR stays above 0.3 until step 6,000, then falls to about 9e-4 at the end of Adam. After L-BFGS the errors "
    "are about 1.0e-4 for NTK, 1.4e-4 for RBA and 3.3e-4 for BRDR.")
ARIA_ERROR = (
    "Three color maps of the error of seed 0 on the square 0 <= x <= 1, 0 <= t <= 1, one per weighting, on a shared "
    "log color scale from about 1e-6 to 2e-3. In all three maps the darkest parts touch the four edges: the walls "
    "x = 0 and x = 1, the start t = 0 and the end t = 1. The inside is lighter, with thin light lines where the "
    "error changes sign. The NTK map is the lightest inside. RBA and BRDR are darker, and BRDR is darkest near the "
    "left wall.")
ARIA_EDGE = (
    "RMS error of seed 0 against the distance to the nearest edge of the square, on a log scale, for NTK, RBA and "
    "BRDR. For all three, the error is largest on the edges and falls fast inside. NTK falls from 2.1e-4 on the "
    "edges to about 1e-5 at distance 0.1 and stays below 2e-5 further in. RBA falls from 4.6e-4 to 6.9e-5 at "
    "distance 0.1 and about 2e-5 at the center. BRDR falls from 4.6e-4 to 9.7e-5 at distance 0.1 and 1e-5 at the "
    "center.")

steps = [h["step"] for h in runs["ntk"][0]["history"]]
for m in METHODS:
    for r in runs[m]:
        assert [h["step"] for h in r["history"]] == steps, "all runs must log the same steps"
adam_steps = runs["ntk"][0]["train"]["adam"]
n_adam = sum(1 for s in steps if s < adam_steps)
STEP_TICKS = [(s, f"{s // 1000}k" if s else "0") for s in range(0, steps[-1] + 1, 4000)]

# --- where the error is, seed 0 ---
for m in METHODS:
    e = [p - q for p, q in zip(pred[m], u)]
    sq = sum(v * v for v in e)
    k = max(range(len(e)), key=lambda i: abs(e[i]))
    on = [v for v, d in zip(e, edge) if d < 1e-9]
    side = lambda pick: rms(v for (x, t), v in zip(X, e) if pick(x, t))
    print(f"{LABEL[m]} seed 0: largest |error| {abs(e[k]):.2e} at (x, t) = ({X[k][0]:.2f}, {X[k][1]:.2f}); "
          f"RMS on the edges {rms(on):.1e} (t = 0: {side(lambda x, t: t == 0):.1e}, t = 1: {side(lambda x, t: t == 1):.1e}, "
          f"x = 0 or 1: {side(lambda x, t: x in (0, 1)):.1e}); RMS where distance >= 0.1 "
          f"{rms(v for v, d in zip(e, edge) if d >= 0.1):.1e}; share of squared error within 0.1 of an edge "
          f"{sum(v * v for v, d in zip(e, edge) if d < 0.1) / sq:.2f} (share of grid points "
          f"{sum(1 for d in edge if d < 0.1) / len(edge):.2f}); within 0.05: {sum(v * v for v, d in zip(e, edge) if d < 0.05) / sq:.2f}")
    print(f"   prediction on x = 0 and x = 1 (exact 0): RMS {rms(p for (x, t), p in zip(X, pred[m]) if x in (0, 1)):.1e}, "
          f"largest {max(abs(p) for (x, t), p in zip(X, pred[m]) if x in (0, 1)):.1e}")

# --- 1. exact solution with the data points, and the NTK prediction ---  PROBLEM: u >= 0, blue scale
data_pts = runs["rba"][0]["point_weights"]["data"]["x"]  # seed 0; the points depend only on the seed
assert len(data_pts) == runs["rba"][0]["points"]["data"]
edge_data = [min(x, t, 1 - x, 1 - t) for x, t in data_pts]
print(f"data points of seed 0: {len(data_pts)}; closest to an edge {min(edge_data):.4f}; "
      f"within 0.05 of an edge {sum(d < 0.05 for d in edge_data)}; with t < 0.05 {sum(t < 0.05 for _, t in data_pts)}")
u_max = max(u)
gap = max(abs(p - q) for p, q in zip(pred["ntk"], u))
print(f"u from {min(u):.3f} to {u_max:.3f}; NTK seed 0 largest gap {gap:.1e}")
html = heatmap(
    [("Exact u, data points", u), ("NTK, seed 0", pred["ntk"])], xs=xs_grid, ys=ts_grid, cmap="blue",
    vrange=(0, u_max), bar_ticks=[(v, f"{v:g}") for v in (0, 0.25, 0.5, 0.75, 1)], bar_title="u (one scale)",
    aria=ARIA_SOLUTION, y_title="t",
    caption=f"Left: the exact solution u(x, t), with the {len(data_pts)} data points of seed 0 as black dots. Right: "
            f"the NTK prediction of seed 0. Both maps use the same color scale; darker is larger. Time t goes up. "
            f"The two maps look the same, because the largest gap is only {sci(gap)}. Hover, or focus the chart and "
            "use the arrow keys, to read the values.",
    fmt=lambda v: f"{v:.4f}",
)
S = (680 - 52 - 10 - 18) / 2  # panel size in heatmap() for two panels
dots = "".join(f'<circle cx="{52 + x * S:.1f}" cy="{34 + (1 - t) * S:.1f}" r="1.6" fill="#1d1d1f" pointer-events="none"/>'
               for x, t in data_pts)
html = html.replace('<rect width=', dots + '<rect width=', 1)  # the dots go on the left panel, under the cursor
(HERE / "fig-solution.html").write_text(html, encoding="utf-8")

# --- 2. the learned kappa during training, median of 5 seeds ---  PROBLEM: new for the inverse problem
kap = {m: [st.median(kappa(r["history"][i]) for r in runs[m]) for i in range(len(steps))] for m in METHODS}
kap["true"] = [KAPPA] * len(steps)
for k in (0, 1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, n_adam - 1, n_adam, len(steps) - 1):
    print(f"step {steps[k]}: median kappa", {m: f"{kap[m][k]:.4f}" for m in METHODS})
html = line_chart(
    steps, kap, logy=True, y_range=(0.05, 1.2), x_ticks=STEP_TICKS,
    y_ticks=[(v, f"{v:g}") for v in (0.05, 0.1, 0.2, 0.5, 1)], x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Learned κ, median of 5 seeds", vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_KAPPA,
    caption="Median over 5 seeds of the learned diffusivity κ, logged every 100 steps (no smoothing). Training starts "
            "at κ = 1, ten times the true value 0.1 (gray dashed line). The y axis is on a log scale. The dashed "
            "vertical line marks the switch to L-BFGS. Hover over the chart, or focus it and use the arrow keys, to "
            "read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=lambda v: f"{v:.5f}", table_every=10,
)
(HERE / "fig-kappa.html").write_text(html, encoding="utf-8")

# --- 3. training curves: median over seeds at each logged step ---
raw = {m: [st.median(r["history"][i]["error"][0] for r in runs[m]) for i in range(len(steps))] for m in METHODS}
# Adam makes the error jump up and down; a rolling median over 11 logs (about 1,000 steps) shows the trend.
med = {m: [st.median(v[max(0, i - 5):min(n_adam, i + 6)]) if i < n_adam else v[i] for i in range(len(v))]
       for m, v in raw.items()}
for k in (0, 1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 150, 190, n_adam - 1, n_adam, len(steps) - 1):
    print(f"step {steps[k]}: smoothed median error", {m: f"{med[m][k]:.2e}" for m in METHODS})
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in med.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in med.values())))
html = line_chart(
    steps, med, logy=True, y_range=(lo, hi), x_ticks=STEP_TICKS,
    y_ticks=log_ticks(lo, hi), x_title="Training step (Adam, then L-BFGS iterations)",
    y_title="Relative L2 error of u, median of 5 seeds",
    vlines=[(adam_steps, "L-BFGS")],
    aria=ARIA_TRAINING,
    caption="Median over 5 seeds of the relative L2 error of u on the 101 × 101 test grid, logged every 100 steps. "
            "In the Adam part, the line is a rolling median over about 1,000 steps, because the raw error jumps up "
            "and down from one log to the next. The dashed line marks the switch to L-BFGS. Hover over the chart, "
            "or focus it and use the arrow keys, to read the values.",
    heads=[f"step {s:,}" for s in steps], fmt=sci, table_every=10,
)
(HERE / "fig-training.html").write_text(html, encoding="utf-8")

# --- 4. error maps, seed 0, orange, log scale shared by the three panels ---
err = {m: [abs(p - q) for p, q in zip(pred[m], u)] for m in METHODS}
pool = sorted(v for m in METHODS for v in err[m])
e_lo = pool[len(pool) // 20]  # 5th percentile
e_hi = pool[-1]
print(f"error color scale: {e_lo:.1e} (5th percentile) to {e_hi:.1e}")
k0, k1 = math.ceil(math.log10(e_lo)), math.floor(math.log10(e_hi))
html = heatmap(
    [(LABEL[m], err[m]) for m in METHODS], xs=xs_grid, ys=ts_grid, cmap="orange", log=True, vrange=(e_lo, e_hi),
    bar_ticks=[(10.0 ** k, decade(k)) for k in range(k0, k1 + 1)], bar_title="|uθ − u|, seed 0 (log scale)",
    aria=ARIA_ERROR, y_title="t",
    caption="The error |uθ − u| of the final network (seed 0) on the test grid, for each weighting. Time t goes up. "
            "All three maps use the same log color scale; its low end is the 5th percentile of all values, and "
            "smaller errors get the lightest color. Darker is a larger error. Hover, or focus the chart and use the "
            "arrow keys, to read the values.",
    fmt=sci, hover_every=4,
)
(HERE / "fig-error.html").write_text(html, encoding="utf-8")

# --- 5. RMS error against the distance to the nearest edge, seed 0 ---
dists = sorted({round(d, 6) for d in edge})
by_d = {m: [rms(v for v, d in zip(err[m], edge) if abs(d - dd) < 1e-6) for dd in dists] for m in METHODS}
for m in METHODS:
    print(LABEL[m], "seed 0 RMS error at edge distance 0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5:",
          [f"{by_d[m][dists.index(d)]:.1e}" for d in (0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)])
lo = 10.0 ** math.floor(math.log10(min(min(v) for v in by_d.values())))
hi = 10.0 ** math.ceil(math.log10(max(max(v) for v in by_d.values())))
html = line_chart(
    dists, by_d, logy=True, y_range=(lo, hi), x_ticks=[(v, f"{v:g}") for v in (0, 0.1, 0.2, 0.3, 0.4, 0.5)],
    y_ticks=log_ticks(lo, hi), x_title="Distance to the nearest edge of the square",
    y_title="RMS of |uθ − u|, seed 0",
    aria=ARIA_EDGE,
    caption="The error of the final network (seed 0), as the RMS over all test points at the same distance to the "
            "nearest edge. Distance 0 is the four edges: the walls x = 0 and x = 1, the start t = 0 and the end "
            "t = 1. Distance 0.5 is the center point. Hover or use the arrow keys to read the values.",
    heads=[f"distance {v:.2f}" for v in dists], fmt=sci, table_every=5,
)
(HERE / "fig-edge.html").write_text(html, encoding="utf-8")

# --- point weights of RBA and BRDR, seed 0: only printed ---
for m in ["rba", "brdr"]:
    pw = runs[m][0]["point_weights"]
    mean_w = st.mean(pw["pde"]["w"])
    edges_ = [0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.51]
    dist = lambda q: min(q[0], q[1], 1 - q[0], 1 - q[1])
    for term in ("pde", "data"):
        means = [st.mean([w / mean_w for q, w in zip(pw[term]["x"], pw[term]["w"]) if a <= dist(q) < b] or [float("nan")])
                 for a, b in zip(edges_, edges_[1:])]
        print(f"{LABEL[m]} seed 0 {term} weight / equation mean, bins in edge distance {edges_}:", [f"{v:.2f}" for v in means])

figs = ["fig-solution.html", "fig-kappa.html", "fig-training.html", "fig-error.html", "fig-edge.html"]
print("wrote", ", ".join(figs))
assert not any('aria-label="TBD' in (HERE / f).read_text(encoding="utf-8") for f in figs), "write the aria texts"
