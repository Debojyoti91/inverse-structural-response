"""Manuscript-notation variant of analysis/fig2_case2.py (label strings only; same Phase-2 source_data).
"""
"""Figure 2: physical anatomy of the triazine inverse response (reads source_data only)."""
import numpy as np

import sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / 'analysis'))
import fig_style as S
S.FIGS = _P(__file__).resolve().parents[1] / 'figures'
from fig_style import plt

modes = S.read("fig2_modes.csv")
cat = S.read("fig2_compliance_by_category.csv")
disp = S.read("fig2_displacement.csv")
price = S.read("fig2_price_curves.csv")
lad = S.read("fig2_energy_ladder.csv")
xt = S.read("fig2_crosstalk.csv")

CATCOL = {"ring deformation": S.BLUE, "ring stretch": S.ORANGE, "C-H in-plane bend": S.AQUA}


def mode_cat(r):
    c = r["class"]
    if c.startswith("in-plane ring deformation"):
        return "ring deformation"
    if c.startswith("ring"):
        return "ring stretch"
    if c.startswith("in-plane C-H bend"):
        return "C-H in-plane bend"
    if c.startswith("out-of-plane"):
        return "out-of-plane"
    return "other"


fig = plt.figure(figsize=(7.2, 5.2))
gs = fig.add_gridspec(2, 3, wspace=0.5, hspace=0.55, left=0.075, right=0.985, top=0.94, bottom=0.08)

# (a) mode-resolved compliance
ax = fig.add_subplot(gs[0, 0])
fr = np.array([S.f(r["freq_cm1"]) for r in modes]); sh = np.array([S.f(r["compliance_share"]) for r in modes])
for r, x, y in zip(modes, fr, sh):
    c = mode_cat(r)
    if c == "out-of-plane":
        ax.plot(x, 0, marker="x", color=S.MUTED, ms=4, mew=0.9, zorder=3)
    else:
        ax.vlines(x, 0, y, color=CATCOL.get(c, S.MUTED), lw=2.2)
for r, x, y in zip(modes, fr, sh):
    if y > 0.06:
        ax.text(x, y + 0.008, f"{int(r['mode'])}", ha="center", fontsize=5.8)
ax.set_xlabel("harmonic frequency (cm$^{-1}$)")
ax.set_ylabel("share of compliance $(e_i^Tg)^2/(k_i\\chi_P)$")
ax.set_ylim(0, 0.33)
ax.text(0.98, 0.95, "× out-of-plane: exactly 0\n(mirror symmetry)\n6 in-plane modes give 90 %", transform=ax.transAxes, ha="right", va="top", fontsize=5.8, color=S.INK2)
S.hgrid(ax); ax.set_title("Mode-resolved compliance"); S.panel(ax, "a")

# (b) compliance by internal-coordinate category (PED-weighted)
ax = fig.add_subplot(gs[0, 1])
order = ["ring deformation", "ring stretch", "C-H in-plane bend", "C-H stretch", "out-of-plane"]
vals = {r["category"]: S.f(r["compliance_share_PED_weighted"]) for r in cat}
y = np.arange(len(order))[::-1]
for yi, k in zip(y, order):
    ax.barh(yi, vals[k], color=CATCOL.get(k, S.MUTED), height=0.6)
    ax.text(vals[k] + 0.01, yi, f"{100 * vals[k]:.1f} %" if vals[k] > 1e-6 else "0 %", va="center", fontsize=6.2)
ax.set_yticks(y, order, fontsize=6.4)
ax.set_xlim(0, 0.6); ax.set_xlabel("compliance share (PED-weighted)")
ax.set_title("Which internal motions carry it"); S.panel(ax, "b")

# (c) contributions to the N1-N2-C3 opening
ax = fig.add_subplot(gs[0, 2])
dth = np.array([S.f(r["dtheta_N1N2C3_deg"]) for r in modes])
idx = np.argsort(-np.abs(dth))[:8]
yy = np.arange(len(idx))[::-1]
for yi, k in zip(yy, idx):
    ax.barh(yi, dth[k], color=CATCOL.get(mode_cat(modes[k]), S.MUTED), height=0.6)
    ax.text(dth[k] + 0.02, yi, f"{dth[k]:+.3f}", va="center", fontsize=5.8)
ax.set_yticks(yy, [f"mode {int(modes[k]['mode'])} ({S.f(modes[k]['freq_cm1']):.0f})" for k in idx], fontsize=6.0)
ax.set_xlabel("contribution to Δθ(N1–N2–C3) (deg)")
ax.set_xlim(0, 0.85)
ax.text(0.97, 0.04, f"sum of all 21 modes\n{dth.sum():+.3f}°", transform=ax.transAxes, ha="right", fontsize=6.2)
ax.set_title("How the reactive-N angle opens"); S.panel(ax, "c")

# (d) displacement: Hessian-weighted ISR-1 vs unweighted gradient step
ax = fig.add_subplot(gs[1, 0])
xy = np.array([[S.f(r["x0_A"]), S.f(r["y0_A"])] for r in disp]); sym = [r["symbol"] for r in disp]
d1 = np.array([[S.f(r["dx_isr1_A"]), S.f(r["dy_isr1_A"])] for r in disp])
de = np.array([[S.f(r["dx_euclid_A"]), S.f(r["dy_euclid_A"])] for r in disp])
off = np.array([0.0, -4.7])
sc = 60.0
for shift, d, col, lab in ((0 * off, d1, S.BLUE, "ISR-1, Hessian-weighted: 0.302 kcal mol$^{-1}$"), (off, de, S.ORANGE, "unweighted gradient step: 0.428 kcal mol$^{-1}$")):
    S.draw_molecule(ax, xy + shift, sym, labels=False, lw=0.8)
    for p_, v in zip(xy + shift, d):
        ax.annotate("", xy=p_ + sc * v, xytext=p_, arrowprops=dict(arrowstyle="-|>", color=col, lw=0.9, mutation_scale=5), zorder=4)
    ax.text(xy[:, 0].mean() + shift[0], xy[:, 1].max() + shift[1] + 0.55, lab, ha="center", fontsize=5.9, color=S.INK)
ax.set_xlim(xy[:, 0].min() - 0.4, xy[:, 0].max() + 0.4); ax.set_ylim(xy[:, 1].min() + off[1] - 0.5, xy[:, 1].max() + 0.85)
ax.text(0.5, -0.02, f"same first-order \u0394f$^-$ = +0.010 e; arrows \u00d7{sc:.0f}", transform=ax.transAxes, ha="center", va="top", fontsize=5.9, color=S.INK2)
ax.set_title("     Weighted vs unweighted step")
ax.text(0.0, 1.04, "d", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

# (e) energy price of an electronic change along different nuclear routes
ax = fig.add_subplot(gs[1, 1])
x = np.array([S.f(r["dfminus_e"]) for r in price]) * 1e3
ax.plot(x, [S.f(r["E_isr1_kcal"]) for r in price], color=S.BLUE, lw=1.4, label="full response, \u0394P\u00b2/2\u03c7$_P$")
ax.plot(x, [S.f(r["E_angle_clamp_kcal"]) for r in price], color=S.ORANGE, lw=1.4, label="angle clamped, rest relaxed, \u0394P\u00b2/(2r\u03c7$_P$)")
ax.plot(x, [S.f(r["E_unweighted_step_kcal"]) for r in price], color=S.MUTED, lw=1.0, ls="--", label="unweighted step (model only)")
ax.legend(loc="upper center", fontsize=5.4, bbox_to_anchor=(0.5, 1.0), handlelength=1.5, borderaxespad=0.2)


def pt(route_prefix, mk, col, fill, txt=None, dx=0.0, dy=0.0, ha="left"):
    for r in lad:
        if r["route"].startswith(route_prefix):
            px, py = S.f(r["property_change_e"]) * 1e3, S.f(r["energy_kcal"])
            ax.plot(px, py, mk, ms=5.0, mfc=col if fill else S.SURFACE, mec=col, mew=1.1, zorder=4)
            if txt and px > 0:
                ax.text(px + dx, py + dy, txt, fontsize=5.5, color=S.INK, ha=ha, va="center")


pt("ISR-1 full 21-mode (QM", "o", S.BLUE, True, "QM, ISR-1\ngeometry", 0.4, -0.05)
pt("angle clamp, others relaxed (QM", "s", S.ORANGE, True, "QM, clamp\n2.56\u00b0", -0.4, 0.07, "right")
pt("angle clamp at ISR-1 value (QM", "s", S.ORANGE, False, "QM, clamp at\nISR-1 value 2.04\u00b0:\n79 % of target", -0.45, 0.04, "right")
pt("angle-only", "^", S.INK2, False, "2.56\u00b0, nothing\nrelaxed (model)", -0.5, 0.0, "right")
ax.set_xlabel("change in f$^-$(N2) (10$^{-3}$ e)")
ax.set_ylabel("deformation energy (kcal mol$^{-1}$)")
ax.set_xlim(-12, 12); ax.set_ylim(0, 0.76)
S.hgrid(ax); ax.set_title("Price of the same electronic change"); S.panel(ax, "e")

# (f) IP cross-talk odd/even split
ax = fig.add_subplot(gs[1, 2])
v = {r["quantity"]: S.f(r["IP_change_meV"]) for r in xt}
labels = ["QM\n(+)", "QM\n(\u2212)", "odd\npart", "first-order\nJ$_{IP}$\u00b7Q", "even\npart"]
vals = [v["QM, +0.010 e endpoint"], v["QM, -0.010 e endpoint"], v["odd part (IP+ - IP-)/2"], v["first-order prediction J_IP.Q (+)"], v["even part (IP+ + IP-)/2"]]
for i, (val, fc, ec, h) in enumerate(zip(vals, [S.BLUE, S.SURFACE, S.BLUE, S.SURFACE, S.MUTED], [S.BLUE, S.BLUE, S.BLUE, S.BLUE, S.MUTED], [None, None, None, "////", None])):
    ax.bar(i, val, 0.62, color=fc, edgecolor=ec, lw=0.9, hatch=h)
    ax.text(i, val + (0.8 if val >= 0 else -0.8), f"{val:.2f}".replace("-", "\u2212"), ha="center", va="bottom" if val >= 0 else "top", fontsize=5.8)
ax.axhline(0, color=S.INK2, lw=0.6)
ax.set_xticks(range(5), labels, fontsize=5.8)
ax.set_ylabel("vertical IP change (meV)")
ax.text(0.02, 0.97, "(+)/(\u2212): \u0394f$^-$ = \u00b10.010 e endpoints", transform=ax.transAxes, fontsize=5.6, va="top", color=S.INK2)
ax.set_ylim(-24, 10)
S.hgrid(ax); ax.set_title("Unconstrained IP cross-talk"); S.panel(ax, "f")
S.save(fig, "Figure3_collective_mechanism")
print("Figure 2 written")
