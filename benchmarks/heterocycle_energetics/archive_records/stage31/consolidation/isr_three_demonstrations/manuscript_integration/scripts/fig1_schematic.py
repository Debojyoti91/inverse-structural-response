"""Manuscript Figure 1: conceptual schematic of the inverse structural response (no data; unitless geometry only)."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "analysis"))
import fig_style as S  # noqa: E402
from fig_style import plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

FIG = HERE.parent / "figures"
fig = plt.figure(figsize=(7.2, 3.0))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.05], wspace=0.25, left=0.02, right=0.99, top=0.88, bottom=0.04)

# (a) geometry of the constrained minimisation in a two-coordinate displacement plane (schematic)
ax = fig.add_subplot(gs[0])
H = np.array([[1.0, 0.0], [0.0, 6.0]])           # soft axis q1, stiff axis q2 (schematic)
g = np.array([0.45, 1.0])                         # property gradient (schematic)
dP = 1.0
t = np.linspace(0, 2 * np.pi, 300)
for e in (0.15, 0.35, 0.6, 0.9):
    r = np.sqrt(2 * e)
    ax.plot(r * np.cos(t) / np.sqrt(H[0, 0]), r * np.sin(t) / np.sqrt(H[1, 1]), color=S.GRID, lw=0.8)
xs = np.linspace(-0.6, 2.6, 10)
ax.plot(xs, (dP - g[0] * xs) / g[1], color=S.INK2, lw=1.0)
qs = np.linalg.solve(H, g) * dP / (g @ np.linalg.solve(H, g))
qe = g * dP / (g @ g)
ax.annotate("", xy=qs, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=S.BLUE, lw=1.4, mutation_scale=8))
ax.annotate("", xy=qe, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=S.ORANGE, lw=1.2, mutation_scale=8, ls="--"))
ax.plot(*qs, "o", color=S.BLUE, ms=4); ax.plot(*qe, "o", color=S.ORANGE, ms=4)
ax.text(qs[0] + 0.05, qs[1] + 0.12, "q* = H$^{-1}$g ΔP / χ$_P$\n(minimum ½q$^T$Hq)", fontsize=6, color=S.INK)
ax.text(qe[0] + 0.08, qe[1] + 0.1, "unweighted step along g (higher strain)", fontsize=5.8, color=S.INK2, ha="left")
ax.text(1.55, -0.42, "g$^T$q = ΔP", fontsize=6, color=S.INK2, rotation=-22)
ax.text(1.0, -0.62, "contours of ½q$^T$Hq", fontsize=5.6, color=S.MUTED)
ax.set_xlim(-0.7, 2.6); ax.set_ylim(-0.7, 1.15); ax.set_aspect("equal"); ax.axis("off")
ax.text(0.5, -0.06, "soft collective coordinate", transform=ax.transAxes, ha="center", fontsize=5.8, color=S.INK2)
ax.text(-0.02, 0.5, "stiff coordinate", transform=ax.transAxes, rotation=90, va="center", fontsize=5.8, color=S.INK2)
ax.set_title("     Inverse response as constrained\n     harmonic minimisation", fontsize=7.5)
ax.text(0.0, 1.06, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")


def box(ax, x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.02", fc=S.SURFACE, ec=col, lw=1.1))
    ax.text(x + 0.02, y + h - 0.035, title, fontsize=6.4, fontweight="bold", va="top", color=S.INK)
    ax.text(x + 0.02, y + h - 0.105, body, fontsize=5.6, va="top", color=S.INK2, linespacing=1.25)


def arrow(ax, a, b):
    ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>", color=S.INK2, lw=0.9, mutation_scale=7))


# (b) workflow
ax = fig.add_subplot(gs[1]); ax.set_xlim(-0.01, 1.015); ax.set_ylim(0, 1); ax.axis("off")
box(ax, 0.0, 0.70, 0.46, 0.27, "Reference state", "verified minimum R₀ on a\ndefined electronic state;\nH, g (and K$_P$)", S.MUTED)
box(ax, 0.54, 0.70, 0.46, 0.27, "First-order ISR", "q* = H$^{-1}$G M$^{-1}$Δp\nΔE$_{min}$ = ½Δp$^T$M$^{-1}$Δp\nχ$_P$ = Σ$_i$ (e$_i^T$g)²/k$_i$", S.BLUE)
box(ax, 0.0, 0.36, 0.46, 0.27, "Interpretation", "mode-resolved compliance\nsymmetry selection\nretention r of one coordinate", S.BLUE)
box(ax, 0.54, 0.36, 0.46, 0.27, "Second-order ISR", "(H − λK$_P$)q = λg\npoles at λ = 1/Λ$_i$\n(K$_P$v = ΛHv)", S.ORANGE)
box(ax, 0.0, 0.02, 0.46, 0.27, "Diagnostics before QM", "pole margin; cond(H − λK$_P$);\ndisplacement inflation;\nlocality; electronic events", S.ORANGE)
box(ax, 0.54, 0.02, 0.46, 0.27, "Independent QM", "fresh SCF at q*: property,\nenergy, state continuity;\nnonlinear fallback if needed", S.INK2)
arrow(ax, (0.46, 0.835), (0.54, 0.835)); arrow(ax, (0.23, 0.70), (0.23, 0.63)); arrow(ax, (0.77, 0.70), (0.77, 0.63))
arrow(ax, (0.54, 0.495), (0.46, 0.155)); arrow(ax, (0.46, 0.155), (0.54, 0.155))
ax.set_title("     ISR workflow", fontsize=7.5)
ax.text(-0.01, 1.035, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")

# (c) three separate claims
ax = fig.add_subplot(gs[2]); ax.set_xlim(-0.01, 1.015); ax.set_ylim(0, 1); ax.axis("off")
claims = [("1  Algebraic attainment", "g$^T$q* = ΔP (or the Taylor\nconstraint) holds by construction", S.MUTED),
          ("2  Independent QM closure", "fresh QM at q* reproduces ΔP\nwithin a frozen band", S.BLUE),
          ("3  Structural realizability", "stable, local, lowest accessible\nbranch? needs nonlinear QM\nand conformer search", S.ORANGE)]
for i, (t1, t2, col) in enumerate(claims):
    box(ax, 0.02, 0.70 - i * 0.33, 0.96, 0.27, t1, t2, col)
for i in range(2):
    arrow(ax, (0.5, 0.70 - i * 0.33), (0.5, 0.63 - i * 0.33))
ax.set_title("     Evidence hierarchy", fontsize=7.5)
ax.text(-0.01, 1.035, "c", transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.savefig(FIG / "Figure1_ISR_schematic.pdf"); fig.savefig(FIG / "Figure1_ISR_schematic.png", dpi=600)
print("Figure 1 written")
