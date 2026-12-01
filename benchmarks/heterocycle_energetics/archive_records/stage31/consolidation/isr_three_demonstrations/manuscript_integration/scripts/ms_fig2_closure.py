"""Manuscript-notation variant of analysis/fig1_case1.py (label strings only; same Phase-2 source_data).
"""
"""Figure 1: direct ISR-1 prediction of the triazine displacement and independent QM closure (reads source_data only)."""
import numpy as np

import sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / 'analysis'))
import fig_style as S
S.FIGS = _P(__file__).resolve().parents[1] / 'figures'
from fig_style import plt

geo = S.read("fig1_geometry.csv")
tg = S.read("fig1_targets.csv")
rep = S.read("fig1_replicates.csv")

fig = plt.figure(figsize=(7.2, 2.55))
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.15, 0.95], wspace=0.45, left=0.03, right=0.985, top=0.86, bottom=0.2)

# (a) predicted displacement field, +0.010 e
ax = fig.add_subplot(gs[0])
rows = [r for r in geo if S.f(r["target_e"]) > 0]
xy = np.array([[S.f(r["x0_A"]), S.f(r["y0_A"])] for r in rows])
dxy = np.array([[S.f(r["dx_A"]), S.f(r["dy_A"])] for r in rows])
dz = np.array([S.f(r["dz_A"]) for r in rows])
sym = [r["symbol"] for r in rows]
S.draw_molecule(ax, xy, sym)
scale = 60.0
for p, d in zip(xy, dxy):
    if np.linalg.norm(d) > 1e-6:
        ax.annotate("", xy=p + scale * d, xytext=p, arrowprops=dict(arrowstyle="-|>", color=S.BLUE, lw=1.0, mutation_scale=6), zorder=4)
ax.set_xlim(xy[:, 0].min() - 0.6, xy[:, 0].max() + 0.6)
ax.set_ylim(xy[:, 1].min() - 0.75, xy[:, 1].max() + 0.45)
mag = np.linalg.norm(dxy, axis=1)
ax.text(0.0, -0.02, f"ISR-1 displacement for $\\Delta f^-_{{N2}}$ = +0.010 e (arrows ×{scale:.0f})\n"
        f"max atom {mag.max():.4f} Å; out-of-plane {np.abs(dz).max():.0e} Å", transform=ax.transAxes, fontsize=6.2, color=S.INK2, va="top")
tg_ang = [S.f(r["dtheta_N1N2C3_deg"]) for r in S.read("fig2_modes.csv")]
ax.text(xy[1, 0] + 0.22, xy[1, 1] + 0.02, f"angle N1\u2013N2\u2013C3\n+{sum(tg_ang):.2f}\u00b0 (linear)", fontsize=5.8, color=S.BLUE, va="center")
ax.set_title("     Predicted nuclear displacement", loc="left")
ax.text(0.0, 1.04, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

# (b) QM closure error against the frozen band
ax = fig.add_subplot(gs[1])
band = S.f(tg[0]["band_e"]) * 1e3
ax.axhspan(-band, band, color="#eeede8", zorder=0)
ax.axhline(0, color=S.MUTED, lw=0.6)
ax.text(1.62, band * 0.86, "certification band ±8 % of target", fontsize=6, color=S.INK2, ha="right", va="top")
xs, labs = [], []
groups = [("1,2,4-triazine", "S23\n1,2,4-\ntriazine", S.BLUE, "o"), ("1,2,3-triazine", "S28\n1,2,3-\ntriazine", S.ORANGE, "s"),
          ("1,2,5-thiadiazole", "S28\n1,2,5-\nthiadiazole", S.AQUA, "D")]
for gi, (mol, lab, col, mk) in enumerate(groups):
    for r in rep:
        if r["molecule"] != mol:
            continue
        t = S.f(r["target_e"]); err = S.f(r["abs_error_e"]) * 1e3
        x = gi + (-0.12 if t > 0 else 0.12)
        ax.plot(x, err, mk, ms=5.5, mfc=col if t > 0 else S.SURFACE, mec=col, mew=1.1, zorder=3)
        ax.text(x + (-0.1 if t > 0 else 0.1), err + (0.07 if t > 0 else -0.07), f"{err:+.3f}".replace("-", "\u2212"), fontsize=5.6, ha="right" if t > 0 else "left", va="center", color=S.INK)
    xs.append(gi); labs.append(lab)
ax.set_xticks(xs, labs, fontsize=6.2)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-band * 1.12, band * 1.12)
ax.set_ylabel("QM − prescribed $\\Delta f^-$ (10$^{-3}$ e)")
ax.plot([], [], "o", mfc=S.INK2, mec=S.INK2, ms=4, label="target +0.010 e")
ax.plot([], [], "o", mfc=S.SURFACE, mec=S.INK2, ms=4, label="target −0.010 e")
ax.legend(loc="lower left", fontsize=6, handletextpad=0.2)
ax.set_title("Independent QM closure", loc="left")
S.hgrid(ax)
S.panel(ax, "b")

# (c) harmonic vs QM deformation energy
ax = fig.add_subplot(gs[2])
w = 0.34
for i, r in enumerate(tg):
    eh, eq, ratio = S.f(r["dE_harm_kcal"]), S.f(r["dE_qm_kcal"]), S.f(r["energy_ratio"])
    ax.bar(i - w / 2 - 0.01, eh, w, color=S.SURFACE, edgecolor=S.BLUE, lw=1.0, hatch="////", label="harmonic prediction $\\Delta P^2/2\\chi_P$" if i == 0 else None)
    ax.bar(i + w / 2 + 0.01, eq, w, color=S.BLUE, label="QM single point at predicted geometry" if i == 0 else None)
    ax.text(i, max(eh, eq) + 0.01, f"QM/harm.\n{ratio:.4f}", ha="center", fontsize=6)
ax.set_xticks([0, 1], [f"{S.f(r['target_e']):+.3f} e".replace("-", "\u2212") for r in tg])
ax.set_ylabel("deformation energy above R0 (kcal mol$^{-1}$)")
ax.set_ylim(0, 0.5)
ax.legend(loc="upper left", fontsize=5.8, bbox_to_anchor=(0.0, 1.02), handlelength=1.4)
ax.set_title("Predicted vs QM energy cost", loc="left")
S.hgrid(ax)
S.panel(ax, "c")
S.save(fig, "Figure2_full_ISR_closure")
print("Figure 1 written")
