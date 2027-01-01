"""A DeepONet with weights set by hand, for s' = u, s(0) = 0.

Run from the repository root: python scripts/posts/paper-reviews/deeponet/byhand.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "src/assets/posts/paper-reviews/deeponet-byhand-{}.png"
BLUE, ORANGE, INK, GRAY, SOFT = "#257de0", "#f47230", "#1d1d1f", "#8a8a8a", "#666666"
TEXT = {
    "en": dict(
        font="Segoe UI",
        trunk="Trunk: two fixed curves, the same for every u",
        t1="T₁ = ReLU(y)\nstarts to rise at 0",
        t2="T₂ = ReLU(y − 0.5)\nstarts to rise at 0.5",
        head="{}\nBranch output: B₁ = {:g}, B₂ = {:g}",
        sum="prediction",
        legend=["T₁ part", "T₂ part", "prediction (sum)", "true solution"],
    ),
    "ko": dict(
        font="Malgun Gothic",
        trunk="Trunk: 정해진 곡선 두 개 (u가 바뀌어도 그대로)",
        t1="T₁ = ReLU(y)\n0부터 올라간다",
        t2="T₂ = ReLU(y - 0.5)\n0.5부터 올라간다",
        head="{}\nBranch 출력: B₁ = {:g}, B₂ = {:g}",
        sum="예측",
        legend=["T₁ 쪽", "T₂ 쪽", "예측 (둘의 합)", "실제 해"],
    ),
}


def trunk(y):
    return np.maximum(np.subtract.outer(y, [0, 0.5]), 0)


def branch(u):
    return np.array([[1, 0], [-1, 1]]) @ u(np.array([0.25, 0.75]))


y = np.linspace(0, 1, 401)
CASES = [
    ("u = 2 + 3x", lambda x: 2 + 3 * x, lambda v: 2 * v + 1.5 * v**2),
    ("u = 5", lambda x: 5 + 0 * x, lambda v: 5 * v),
]


def check():
    for name, u, s in CASES:
        err = np.abs(trunk(y) @ branch(u) - s(y))
        print(name, "B =", branch(u), "max error", err.max())
        assert err[200] < 1e-12 and err[400] < 1e-12  # exact at y = 0.5 and y = 1


def draw(lang):
    t = TEXT[lang]
    plt.rcParams.update({"font.family": t["font"], "font.size": 12.5, "text.color": INK,
                         "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
    fig = plt.figure(figsize=(9.6, 8.4))
    grid = fig.add_gridspec(2, 2, height_ratios=[0.62, 1], hspace=0.5, wspace=0.16)
    top, *low = fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])
    for ax in (top, *low):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#c8c8c8")
        ax.grid(axis="y", color="#ececec", lw=0.8)
        ax.set_axisbelow(True)
        ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
        ax.set_xlabel("y")
        ax.tick_params(length=0)
        ax.axvline(0.5, color="#dcdcdc", lw=1, ls=":")
    T = trunk(y)
    title = dict(loc="left", fontsize=14, fontweight="bold", pad=10)
    top.plot(y, T[:, 0], color=BLUE, lw=2.4)
    top.plot(y, T[:, 1], color=ORANGE, lw=2.4)
    top.set(xlim=(0, 1.12), ylim=(0, 1.1), yticks=[0.5, 1], yticklabels=["0.5", "1"])
    top.set_title(t["trunk"], **title)
    top.text(1.015, 1, "T₁", va="center")
    top.text(1.015, 0.5, "T₂", va="center")
    top.text(0.3, 0.62, t["t1"], color=SOFT, ha="right")
    top.text(0.8, 0.04, t["t2"], color=SOFT)
    for ax, (name, u, s) in zip(low, CASES):
        B = branch(u)
        flat = B[1] == 0
        ax.plot(y, B[0] * T[:, 0], color=BLUE, lw=6 if flat else 2.4, alpha=0.45 if flat else 1)
        ax.plot(y, B[1] * T[:, 1], color=ORANGE, lw=2.4, clip_on=False)
        ax.plot(y, T @ B, color=INK, lw=2.6)
        ax.plot(y, s(y), color=GRAY, lw=2, ls=(0, (4, 3)))
        ax.plot([0.5, 1], [s(0.5), s(1)], "o", ms=9, color=INK, mec="white", mew=2, zorder=5)
        for v, dx in ((0.5, -0.05), (1, -0.07)):
            ax.text(v + dx, s(v) + 0.12, f"{s(v):g}", ha="right", va="bottom", color=SOFT)
        ax.set(xlim=(0, 1.42), ylim=(0, 5.6), yticks=range(1, 6))
        ax.set_title(t["head"].format(name, *B), **title)
        ax.text(1.05, s(1), t["sum"], va="center", fontweight="bold")
        ax.text(1.05, B[0] - (0.42 if flat else 0.02), f"{B[0]:g} × T₁", va="center")
        ax.text(1.05, 0.14 if flat else B[1] / 2, f"{B[1]:g} × T₂", va="center")
    keys = [plt.Line2D([], [], color=c, lw=w, ls=l) for c, w, l in
            ((BLUE, 2.4, "-"), (ORANGE, 2.4, "-"), (INK, 2.6, "-"), (GRAY, 2, (0, (4, 3))))]
    fig.legend(keys, t["legend"], loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(OUT.format(lang), dpi=170, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    check()
    for lang in TEXT:
        draw(lang)
