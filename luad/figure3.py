import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

teal = "#008980"
violet = "#7060AE"
blue = "#307AA5"
ink = "#192C42"
muted = "#435B70"
gray = "#dfe8ed"
warm = "#CB503D"
plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 9,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)


def title(ax, panel_letter, head, sub):
    ax.text(
        -0.095,
        1.18,
        panel_letter,
        ha="left",
        va="bottom",
        transform=ax.transAxes,
        fontweight="bold",
        size=13,
    )
    ax.text(
        0,
        1.18,
        head,
        ha="left",
        va="bottom",
        transform=ax.transAxes,
        fontweight="bold",
        size=11,
    )
    ax.text(
        0,
        1.05,
        sub,
        ha="left",
        va="bottom",
        transform=ax.transAxes,
        color=muted,
        size=8.5,
    )
    ax.tick_params(length=3)
    ax.set_axisbelow(True)


def forest(ax, data, groups):
    data = data.reset_index(drop=True)
    ax.axvline(0, ls="--", color=muted, lw=0.9)
    ax.set_ylim(-0.65, 4.25)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    pad = data.hi.max() - min(0, data.lo.min())
    left = min(0, data.lo.min()) - pad * 0.70
    right = data.hi.max() + pad * 0.32
    ax.set_xlim(left, right)
    ax.set_xticks(MaxNLocator(5).tick_values(min(0, data.lo.min()), data.hi.max()))
    ticks = [
        i
        for i in ax.get_xticks()
        if i >= min(0, data.lo.min()) - 0.1 * pad and i <= data.hi.max() + pad * 0.05
    ]
    ax.set_xlim(left, right)
    ax.set_xticks(ticks)
    for i, y in enumerate([3.6, 2.6, 1, 0]):
        row = data.iloc[i]
        color = teal if i < 2 else violet
        ax.text(left, y, groups[i], ha="left", va="center", size=8.5)
        ax.text(
            right,
            y,
            format(row["median"], "+.2f"),
            ha="right",
            va="center",
            color=color,
            fontweight="bold",
        )
        ax.plot([row.lo, row.hi], [y, y], color=color, lw=1.4)
        ax.scatter([row.lo, row.hi], [y, y], marker="|", color=color, s=42)
        ax.scatter(
            [row["median"]],
            [y],
            c=color,
            s=36,
            edgecolor="white",
            linewidth=0.8,
            marker="o" if i % 2 == 0 else "D",
            zorder=3,
        )
    ax.axhline(1.8, color=gray, lw=1)
    ax.set_xlabel("Median paired P90 difference (µm²)")


def draw(R):
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.2))
    fig.subplots_adjust(
        left=0.08, right=0.97, top=0.90, bottom=0.095, wspace=0.29, hspace=0.72
    )
    ax, b, c, d = axes.ravel()
    t = pd.read_csv(R / "redraw_reps.csv")
    title(
        ax,
        "a",
        "Resampling within score extremes",
        "TCGA   /   500 draws excluding the original tiles",
    )
    ax.hist(
        t["median"],
        bins=np.arange(
            min(0, np.floor(t["median"].min())),
            max(8.51, np.ceil(t["median"].max()) + 0.01),
            0.25,
        ),
        color=teal,
        edgecolor="white",
        lw=0.5,
    )
    base = pd.read_csv(R / "TCGA" / "effects.csv").iloc[0]["median"]
    ax.axvline(base, lw=1.2, ls="--", color=ink)
    ax.set(xlabel="Median paired P90 difference (µm²)", ylabel="Draws")
    ax.text(
        0.025,
        0.92,
        f"Original  {base:+.2f}\nRedraws  {t['median'].median():+.2f}",
        transform=ax.transAxes,
        va="top",
        color=ink,
        linespacing=1.4,
    )
    ax.grid(axis="y", color=gray)
    title(
        b,
        "b",
        "Direction within patients",
        "TCGA   /   Patients evaluable in both samples per draw",
    )
    b.hist(
        100 * t.sign_same,
        bins=np.arange(
            min(48, np.floor(t.sign_same.min() * 100)),
            max(77, np.ceil(t.sign_same.max() * 100) + 1),
            0.75,
        ),
        color=blue,
        edgecolor="white",
        lw=0.5,
    )
    b.set(xlabel="Same direction as the original comparison (%)", ylabel="Draws")
    b.text(
        0.025,
        0.92,
        f"Median  {t.sign_same.median():.1%}",
        transform=b.transAxes,
        va="top",
        color=ink,
    )
    b.grid(axis="y", color=gray)
    w = pd.read_csv(R / "weight_summary.csv")
    title(
        c,
        "c",
        "Weighting the same tiles",
        f"TCGA  n = {w.loc[w.cohort == 'TCGA', 'n'].iloc[0]}     Hospital  n = {w.loc[w.cohort == 'Hospital', 'n'].iloc[0]}     Case bootstrap 95% CI",
    )
    forest(
        c,
        w[(w.bootstrap == "case") & w.measure.isin(["nuc", "equal"])],
        [
            "TCGA   /   nuclei",
            "TCGA   /   tiles",
            "Hospital   /   nuclei",
            "Hospital   /   tiles",
        ],
    )
    v = pd.read_csv(R / "comparison_summary.csv")
    sub = v[
        (v.bootstrap == "case") & v.measure.isin(["common_hover", "common_cellvit"])
    ]
    nt, _, nh, _ = sub.n.tolist()
    title(
        d,
        "d",
        "Segmentation on identical tiles",
        f"TCGA  n = {nt}     Hospital  n = {nh}     Case bootstrap 95% CI",
    )
    forest(
        d, sub, ["TCGA   /   H", "TCGA   /   C", "Hospital   /   H", "Hospital   /   C"]
    )
    fig.savefig(R / "Figure_3.pdf")
    plt.close(fig)
