"""Shared figure style. Palette: reference categorical slots 1-3 (validated all-pairs, light mode:
worst CVD dE 9.2, normal-vision 24.0); aqua is below 3:1 contrast, so every aqua mark carries a direct text label.
Neutral grays for reference marks; status colors are not used (outcomes are encoded by marker shape + text)."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#dcdbd5", "#ffffff"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5,
    "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "lines.linewidth": 1.2,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE, "pdf.fonttype": 42, "ps.fonttype": 42,
    "legend.frameon": False, "axes.titleweight": "bold", "axes.titlelocation": "left",
})

HERE = Path(__file__).resolve().parent
DEMO = HERE.parent
SRC = DEMO / "source_data"
FIGS = DEMO / "figures"


def read(name):
    with open(SRC / name) as fh:
        return list(csv.DictReader(fh))


def f(x):
    return float(x) if x not in ("", None) else np.nan


def panel(ax, letter):
    ax.text(-0.16, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def hgrid(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def save(fig, stem):
    FIGS.mkdir(exist_ok=True)
    fig.savefig(FIGS / f"{stem}.pdf")
    fig.savefig(FIGS / f"{stem}.png", dpi=600)
    plt.close(fig)


def draw_molecule(ax, xy, sym, bond_max=1.6, h_max=1.2, labels=True, color=INK2, lw=1.0, label_offset=0.16):
    n = len(sym)
    for i in range(n):
        for j in range(i + 1, n):
            lim = h_max if "H" in (sym[i], sym[j]) else bond_max
            if np.linalg.norm(xy[i] - xy[j]) < lim:
                ax.plot(*zip(xy[i], xy[j]), color=color, lw=lw, zorder=1, solid_capstyle="round")
    for i, s in enumerate(sym):
        r = 0.13 if s != "H" else 0.08
        ax.add_patch(plt.Circle(xy[i], r, facecolor=SURFACE, edgecolor=color, lw=0.8, zorder=2))
        if labels:
            ax.text(xy[i, 0], xy[i, 1], s if s == "H" else f"{s}{i + 1}", ha="center", va="center", fontsize=5.6 if s != "H" else 5, zorder=3, color=INK)
    ax.set_aspect("equal")
    ax.axis("off")
