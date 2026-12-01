"""Manuscript-notation variant of analysis/fig3_case3.py (label strings only; same Phase-2 source_data).
"""
"""Figure 3: methylaminyl nonlinear breakdown and the limits of prospective failure detection (reads source_data only)."""
import numpy as np

import sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / 'analysis'))
import fig_style as S
S.FIGS = _P(__file__).resolve().parents[1] / 'figures'
from fig_style import plt

br = [r for r in S.read("fig3_surrogate_branch.csv") if S.f(r["target_eV"]) > 0]      # q(lambda) is target-independent
poles = S.read("fig3_poles.csv")
roots = S.read("fig3_roots.csv")
ends = S.read("fig3_endpoints.csv")
mg = S.read("fig3_methylaminyl_guard.csv")
pr = S.read("fig3_pole_rule.csv")

fig = plt.figure(figsize=(7.2, 5.3))
gs = fig.add_gridspec(2, 3, wspace=0.5, hspace=0.6, left=0.075, right=0.985, top=0.94, bottom=0.085)
MINUS = "−"

# (a) closure: ISR-1 vs ISR-2
ax = fig.add_subplot(gs[0, 0])
w = 0.36
for i, r in enumerate(mg):
    c1, c2 = abs(S.f(r["isr1_closure_meV"])), abs(S.f(r["isr2_closure_meV"]))
    ax.bar(i - w / 2 - 0.01, c1, w, color=S.BLUE, label="first order (ISR-1)" if i == 0 else None)
    ax.bar(i + w / 2 + 0.01, c2, w, color=S.ORANGE, label="second order (ISR-2)" if i == 0 else None)
    ax.text(i - w / 2 - 0.01, c1 * 1.25, f"{c1:.2f}", ha="center", fontsize=6)
    ax.text(i + w / 2 + 0.01, c2 * 1.25, f"{c2:.1f}", ha="center", fontsize=6)
ax.axhline(2.0, color=S.INK2, lw=0.8, ls=(0, (3, 2)), label="PASS band (2 meV)")
ax.set_yscale("log"); ax.set_ylim(0.1, 200)
ax.set_xticks([0, 1], [f"Δω = {S.f(r['target_eV']):+.2f} eV".replace("-", MINUS) for r in mg])
ax.set_ylabel("absolute QM closure error (meV)")
ax.legend(loc="upper left", fontsize=6)
S.hgrid(ax); ax.set_title("Higher order is worse here"); S.panel(ax, "a")

# (b) surrogate response curve
ax = fig.add_subplot(gs[0, 1])
lam = np.array([S.f(r["lambda"]) for r in br])
model = np.array([S.f(r["first_order_eV"]) + S.f(r["second_order_eV"]) for r in br])
lin_slope = S.f(mg[0]["kappa_eV_per_lambda"])
seg = np.split(np.arange(len(lam)), np.where(np.diff(lam) > 0.02)[0] + 1)
for k, idx in enumerate(seg):
    ax.plot(lam[idx], model[idx], color=S.ORANGE, lw=1.3, label=r"second-order model $g^{T}q+\frac{1}{2}q^{T}K_{P}q$" if k == 0 else None)
ax.plot(lam, lin_slope * lam, color=S.BLUE, lw=1.0, ls="--", label="first-order model g$^T$q")
for p in poles:
    pl = S.f(p["pole_lambda"])
    if -12 < pl < 12:
        ax.axvline(pl, color=S.MUTED, lw=0.7, ls=":")
        ax.text(pl, 0.235, f"pole {pl:+.2f}\nparity {S.f(p['parity']):+.0f}".replace("-", MINUS), fontsize=5.2, ha="center", va="top", color=S.INK2)
for t in (-0.05, 0.05):
    ax.axhline(t, color=S.INK2, lw=0.5)
for r in roots:
    lr = S.f(r["lambda"])
    if -12 < lr < 12:
        sel = r["selected"] == "True"
        ax.plot(lr, S.f(r["target_eV"]), "o", ms=5 if sel else 4, mfc=S.ORANGE if sel else S.SURFACE, mec=S.ORANGE, mew=1.0, zorder=4)
for r in mg:
    ax.plot(S.f(r["linear_multiplier"]), S.f(r["target_eV"]), "s", ms=4.5, mfc=S.BLUE, mec=S.BLUE, zorder=4)
ax.set_xlim(-12, 12); ax.set_ylim(-0.25, 0.25)
ax.set_xlabel("Lagrange multiplier λ"); ax.set_ylabel("model Δω (eV)")
ax.plot([], [], "o", ms=4.5, mfc=S.ORANGE, mec=S.ORANGE, label="selected ISR-2 root"); ax.plot([], [], "o", ms=4, mfc=S.SURFACE, mec=S.ORANGE, label="other real roots"); ax.plot([], [], "s", ms=4, mfc=S.BLUE, mec=S.BLUE, label=r"ISR-1 ($\lambda_{lin}=\pm6.83$)")
ax.legend(loc="lower right", fontsize=5.1, handlelength=1.4, borderaxespad=0.2)
ax.set_title("Second-order roots sit at poles"); S.panel(ax, "b")

# (c) torsion amplitude along the surrogate branch
ax = fig.add_subplot(gs[0, 2])
tq = np.array([S.f(r["torsion_Q1"]) for r in br])
for idx in seg:
    ax.plot(lam[idx], tq[idx], color=S.ORANGE, lw=1.2)
for p in poles:
    pl = S.f(p["pole_lambda"])
    if -12 < pl < 12:
        ax.axvline(pl, color=S.MUTED, lw=0.7, ls=":")
for r in roots:
    if r["selected"] == "True":
        ax.plot(S.f(r["lambda"]), S.f(r["torsion_Q1"]), "o", ms=5, mfc=S.ORANGE, mec=S.ORANGE, zorder=4)
        ax.text(S.f(r["lambda"]) + (0.5 if S.f(r["lambda"]) > 0 else -0.5), S.f(r["torsion_Q1"]), f"ISR-2 {S.f(r['target_eV']):+.2f} eV".replace("-", MINUS),
                fontsize=5.6, ha="left" if S.f(r["lambda"]) > 0 else "right", va="center")
ax.axhline(0, color=S.INK2, lw=0.5)
ax.set_xlim(-12, 12); ax.set_ylim(-2.0, 2.0)
ax.set_xlabel("Lagrange multiplier λ"); ax.set_ylabel("257 cm$^{-1}$ torsion amplitude Q$_1$ (bohr amu$^{1/2}$)")
ax.text(0.02, 0.03, "torsion: 0.07 % of \u03c7$_P$, but (K$_P$)$_{11}$/k$_1$ = 0.21\n(4.7× any other mode)", transform=ax.transAxes, fontsize=5.6, color=S.INK2)
S.hgrid(ax); ax.set_title("The torsion diverges at the pole"); S.panel(ax, "c")

# (d) energies
ax = fig.add_subplot(gs[1, 0])
w = 0.15
for i, r in enumerate(mg):
    vals = [S.f(r["isr1_harm_kcal"]), S.f(r["isr1_qm_kcal"]), S.f(r["isr2_harm_kcal"]), S.f(r["isr2_qm_kcal"]), S.f(r["benchmark_qm_kcal"])]
    sty = [(S.SURFACE, S.BLUE, "////"), (S.BLUE, S.BLUE, None), (S.SURFACE, S.ORANGE, "////"), (S.ORANGE, S.ORANGE, None), (S.INK2, S.INK2, None)]
    labs = ["ISR-1 harmonic", "ISR-1 QM", "ISR-2 harmonic", "ISR-2 QM", "lowest constrained-QM solution found"]
    for j, (v, (fc, ec, h)) in enumerate(zip(vals, sty)):
        ax.bar(i + (j - 2) * (w + 0.015), v, w, color=fc, edgecolor=ec, hatch=h, lw=0.9, label=labs[j] if i == 0 else None)
    ax.text(i + 2 * (w + 0.015), vals[4] + 0.25, f"{vals[4]:.2f}", ha="center", fontsize=5.6)
    ax.text(i + 1 * (w + 0.015), vals[3] + 0.25, f"{vals[3]:.2f}", ha="center", fontsize=5.6)
    ax.text(i - 1 * (w + 0.015), vals[1] + 0.25, f"{vals[1]:.2f}", ha="center", fontsize=5.6)
ax.set_xticks([0, 1], [f"{S.f(r['target_eV']):+.2f} eV".replace("-", MINUS) for r in mg])
ax.set_ylabel("energy above R0 (kcal mol$^{-1}$)"); ax.set_ylim(0, 13.5)
ax.legend(loc="upper left", fontsize=5.4, handlelength=1.3)
S.hgrid(ax); ax.set_title("Closure is not optimality"); S.panel(ax, "d")

# (e) methyl torsion of each structure
ax = fig.add_subplot(gs[1, 1])
meth = ["ISR-1", "ISR-2", "nonlinear constrained QM"]
for k, t in enumerate((-0.05, 0.05)):
    ys = []
    for j, m in enumerate(meth):
        r = next(e for e in ends if abs(S.f(e["target_eV"]) - t) < 1e-9 and e["method"] == m)
        y = abs(S.f(r["mean_methyl_torsion_change_deg"]))
        ys.append(y)
        col = [S.BLUE, S.ORANGE, S.INK2][j]
        ax.plot(j + (-0.12 if t < 0 else 0.12), y, "o" if t > 0 else "D", ms=5.2, mfc=col if t > 0 else S.SURFACE, mec=col, mew=1.1, zorder=3)
        ax.text(j + (-0.2 if t < 0 else 0.2), y, f"{y:.1f}°", fontsize=5.6, ha="right" if t < 0 else "left", va="center")
ax.set_xticks(range(3), ["ISR-1", "ISR-2", "constrained-QM\nsolution found"], fontsize=6.2)
ax.set_ylabel("absolute mean H\u2013C\u2013N\u2013H rotation (deg)")
ax.set_ylim(-3, 70); ax.set_xlim(-0.6, 2.6)
ax.plot([], [], "D", mfc=S.SURFACE, mec=S.INK2, ms=4, label=f"{MINUS}0.05 eV")
ax.plot([], [], "o", mfc=S.INK2, mec=S.INK2, ms=4, label="+0.05 eV")
ax.legend(loc="upper left", fontsize=6)
ax.text(0.98, 0.36, f"{MINUS}0.05 eV: lowest solution found is a\n60\u00b0 rotation (42.5 % of the\nISR-1 QM energy)", transform=ax.transAxes, ha="right", va="top", fontsize=5.6, color=S.INK2)
S.hgrid(ax); ax.set_title("A lower conformational branch"); S.panel(ax, "e")

# (f) frozen Stage-13 rule applied to Stage 17
ax = fig.add_subplot(gs[1, 2])
ax.axvline(0.10, color=S.INK2, lw=0.7, ls=(0, (3, 2)))
ax.axhline(1000, color=S.INK2, lw=0.7, ls=(0, (3, 2)))
ax.text(0.105, 2.0, "margin 0.10", fontsize=5.4, rotation=90, va="bottom", color=S.INK2)
ax.text(2e-6, 1300, "cond 1000", fontsize=5.4, color=S.INK2)
MK = {"PASS": "o", "PARTIAL": "s", "FAIL": "X"}
tags = []
for r in pr:
    if r["outcome"] == "NO_QUADRATIC_ROOT":
        continue
    m, c = S.f(r["pole_margin"]), S.f(r["condition_number"])
    unsafe = r["guard"] == "POLE_LOCALITY_UNSAFE"
    col = S.ORANGE if unsafe else S.BLUE
    ax.plot(max(m, 1e-8), c, MK[r["outcome"]], ms=5.2, mfc=col if r["outcome"] != "PASS" else S.SURFACE, mec=col, mew=1.0, zorder=3)
    if r["cell"].startswith("FN") or r["cell"].startswith("FP"):
        k = r["cell"][:2] + str(sum(t.startswith(r["cell"][:2]) for t in tags) + 1)
        tags.append(k)
        dy = {"FP1": 2.8, "FN1": 0.45}.get(k, 1.0); ax.text(m / 1.5, c * dy, k, fontsize=5.4, ha="right", va="center", color=S.INK)
for r in mg:
    ax.plot(S.f(r["pole_margin"]), S.f(r["condition_number"]), "*", ms=7, mfc=S.SURFACE, mec=S.INK, mew=0.8, zorder=4)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-8, 5); ax.set_ylim(1, 1e9)
ax.set_xlabel("pole margin min$|1-\\lambda\\Lambda_i|$"); ax.set_ylabel("cond(H \u2212 \u03bbK$_P$)")
for lab, mk, fill in (("PASS", "o", False), ("PARTIAL", "s", True), ("FAIL", "X", True)):
    ax.plot([], [], mk, ms=4, mfc=S.INK2 if fill else S.SURFACE, mec=S.INK2, label=lab)
ax.plot([], [], "s", ms=4, mfc=S.ORANGE, mec=S.ORANGE, label="flagged UNSAFE")
ax.plot([], [], "s", ms=4, mfc=S.BLUE, mec=S.BLUE, label="labelled SAFE")
ax.plot([], [], "*", ms=6, mfc=S.SURFACE, mec=S.INK, label="methylaminyl (S11)")
ax.legend(loc="lower left", fontsize=5.0, ncol=2, handletextpad=0.2, columnspacing=0.6, bbox_to_anchor=(0.0, 0.0))
ax.text(0.03, 0.66, "TP 6, FN 3, FP 1, TN 5\n(15 classifiable paths)", transform=ax.transAxes, fontsize=5.6, va="top", color=S.INK)
ax.set_title("Frozen pole rule on Stage 17"); S.panel(ax, "f")
S.save(fig, "Figure4_nonlinear_limits")
print("Figure 3 written")
