"""Manuscript Figure 5: prospective heterocycle application (reads ../source_data/fig5_*.csv only)."""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "analysis"))
import fig_style as S  # noqa: E402
from fig_style import plt  # noqa: E402

SRC = HERE.parent / "source_data" / "Fig5"
FIG = HERE.parent / "figures"
FIG.mkdir(exist_ok=True)
MINUS = "−"


def rd(n):
    return list(csv.DictReader(open(SRC / n)))


f = S.f
slope, dec, land, t02, th, rep = (rd(n) for n in ("fig5_slope_transfer.csv", "fig5_decomposition.csv", "fig5_tier2_landscape.csv",
                                                     "fig5_t02_conformers.csv", "fig5_thermal.csv", "../ExtendedData1/fig5_selection_replay.csv"))
fig = plt.figure(figsize=(7.2, 5.4))
gs = fig.add_gridspec(2, 3, wspace=0.55, hspace=0.62, left=0.08, right=0.985, top=0.94, bottom=0.085)

# (a) slope transfer
ax = fig.add_subplot(gs[0, 0])
x = np.linspace(-19, 0, 50)
ax.fill_between(x, x - np.maximum(1, 0.25 * np.abs(x)), x + np.maximum(1, 0.25 * np.abs(x)), color="#eeede8", lw=0)
ax.plot(x, x, color=S.MUTED, lw=0.7)
for r in slope:
    ap, a = f(r["A_pred_kJmol"]), f(r["A_B3LYP_kJmol"])
    if r["study"].startswith("development"):
        ax.plot(ap, a, "s", ms=5, mfc=S.SURFACE, mec=S.INK2, mew=1.0)
    elif r["status"] == "determinate":
        ax.plot(ap, a, "o", ms=5.5, mfc=S.BLUE, mec=S.BLUE)
    else:
        ax.plot(ap, a, "o", ms=5.5, mfc=S.SURFACE, mec=S.BLUE, mew=1.0)
    off = {"T01": (0.4, -0.9), "T02": (0.5, -0.6), "T03": (0.5, -0.4), "L21": (-0.6, 0.9), "P5": (-0.5, 0.9), "T06": (0.5, -0.5), "Q06": (0.4, -1.2)}[r["system"]]
    ax.text(ap + off[0], a + off[1], r["system"], fontsize=5.8, ha="left" if off[0] > 0 else "right")
ax.set_xlim(-19, 0); ax.set_ylim(-19, 0)
ax.set_xlabel("A$_{pred}$ = s$_B$Δc (kJ mol$^{-1}$)"); ax.set_ylabel("counterfactual A (kJ mol$^{-1}$)")
ax.plot([], [], "s", ms=4, mfc=S.SURFACE, mec=S.INK2, label="development (P5, L21)"); ax.plot([], [], "o", ms=4, mfc=S.BLUE, mec=S.BLUE, label="prospective, determinate"); ax.plot([], [], "o", ms=4, mfc=S.SURFACE, mec=S.BLUE, label="T06 indeterminate; Q06 below 1 kJ/mol"); ax.legend(loc="lower right", fontsize=5.0, handletextpad=0.2, borderaxespad=0.2)
ax.set_title("Parent-slope transfer"); S.panel(ax, "a")

# (b) signed decomposition N = A + C + R
ax = fig.add_subplot(gs[0, 1:])
items = [r for r in dec if r["system"] != "Q06"]
labels = [f"{r['system']} {r['functional']}" for r in items]
y = np.arange(len(items))[::-1]
for yi, r in zip(y, items):
    a, c, rr, n = f(r["A"]), f(r["C"]), f(r["R"]), f(r["N"])
    hatch = "////" if "INDETERMINATE" in r["verdict"] else None
    neg, pos = 0.0, 0.0
    for val, col, lab in ((a, S.BLUE, "A (geometry-associated)"), (c, S.ORANGE, "C (chemistry)"), (rr, S.AQUA, "R (residual)")):
        start = neg if val < 0 else pos
        ax.barh(yi, val, left=start, height=0.62, color=col, hatch=hatch, edgecolor=S.SURFACE, lw=0.6, label=lab if yi == y[0] else None)
        if val < 0:
            neg += val
        else:
            pos += val
    ax.plot([n, n], [yi - 0.38, yi + 0.38], color=S.INK, lw=1.4)
    ax.text(-27.6, yi, f"γ {f(r['gamma']):.3f}", fontsize=5.6, va="center", ha="left")
    ax.text(pos + 0.4 if pos > 0 else 0.4, yi, r["verdict"].replace("decomposition INDETERMINATE", "INDETERMINATE"), fontsize=5.3, va="center", color=S.INK2)
ax.axvline(-6.66, color=S.INK2, ls=(0, (3, 2)), lw=0.8)
ax.text(-6.5, y[0] + 0.55, "τ = −6.66", fontsize=5.6, color=S.INK2)
ax.axvline(0, color=S.INK2, lw=0.6)
ax.set_yticks(y, labels, fontsize=6.0)
ax.set_ylim(-1.7, y[0] + 0.9)
ax.set_xlim(-28, 14); ax.set_xlabel("signed reaction-energy terms, N2−N1 protonation selectivity (kJ mol$^{-1}$); black tick = N")
ax.legend(loc="lower center", fontsize=5.6, ncol=3, bbox_to_anchor=(0.5, 0.0), handlelength=1.2)
ax.set_title("Energy decomposition N = A + C + R (same-composition clamps)"); S.panel(ax, "b")

# (c) Tier-2 landscape, both families in target units
ax = fig.add_subplot(gs[1, 0])
ax.axhspan(-6, -1, xmin=0, xmax=1, color="#eeede8", lw=0)
ax.axhline(-1, color=S.INK2, lw=0.7, ls=(0, (3, 2))); ax.axvline(0.5, color=S.INK2, lw=0.7, ls=(0, (3, 2)))
for r in land:
    yv = f(r["N_kJmol"]) / abs(f(r["tau_kJmol"]))
    tri = r["family"].startswith("1,2,4")
    col = S.BLUE if tri else S.ORANGE
    yplot = min(yv, 2.8)
    ax.plot(f(r["rho"]), yplot, "o" if tri else "s", ms=5, mfc=col if "E1" in r["flag"] else S.SURFACE, mec=col, mew=1.0, zorder=3)
    lab = r["id"] + (" (off scale: +13.5)" if yv > 2.8 else "")
    dx, dy = {"T02": (0.06, 0.18), "T04": (-0.06, 0.3), "T06": (-0.06, -0.3), "Q07": (-0.06, 0.25), "Q01": (0.06, 0.15), "T03": (-0.06, -0.3), "T01": (-0.06, 0.25)}.get(r["id"], (0.04, 0.12)); ax.text(f(r["rho"]) + dx, yplot + dy, lab, fontsize=5.2, ha="left" if dx > 0 else "right")
ax.set_xlim(-0.6, 1.4); ax.set_ylim(-4.0, 3.2)
ax.set_xlabel("ρ = Δc/Δc* (actuator setting reached)"); ax.set_ylabel("N / |τ| (target units)")
ax.plot([], [], "o", ms=4, mfc=S.SURFACE, mec=S.BLUE, label="triazines (\u03c4 = \u22126.66)"); ax.plot([], [], "s", ms=4, mfc=S.SURFACE, mec=S.ORANGE, label="pyrimidines (\u03c4 = \u22123.22)"); ax.plot([], [], "o", ms=4, mfc=S.BLUE, mec=S.BLUE, label="E1 candidate (Tier 2)")
ax.set_title("Prospective outcomes (Tier 2)"); S.panel(ax, "c")

# (d) T02 conformer pairings
ax = fig.add_subplot(gs[1, 1])
for i, r in enumerate(t02):
    col = S.BLUE if r["kind"] == "kept" else (S.MUTED if r["kind"] == "alternative" else S.INK2)
    ax.barh(i, f(r["N_kJmol"]), color=col if r["kind"] != "population" else S.SURFACE, edgecolor=col, hatch="////" if r["kind"] == "population" else None, height=0.6)
    ax.text(f(r["N_kJmol"]) - 0.3, i, f"{f(r['N_kJmol']):.2f}".replace("-", MINUS), ha="right", va="center", fontsize=5.6, color=S.INK)
ax.axvline(-6.66, color=S.INK2, ls=(0, (3, 2)), lw=0.8)
ax.set_yticks(range(len(t02)), [r["pairing_N2H_N1H"].replace("electronic Boltzmann (298 K)", "Boltzmann (elec.)") for r in t02], fontsize=5.8)
ax.invert_yaxis(); ax.set_xlim(-19, 0)
ax.set_xlabel("T02 net N (kJ mol$^{-1}$)")

ax.set_title("T02 conformer dependence"); S.panel(ax, "d")

# (e) thermal robustness + selection replay inset? -> thermal panel
ax = fig.add_subplot(gs[1, 2])
for k, col in (("T01", S.BLUE), ("T02", S.ORANGE)):
    rows = [r for r in th if r["system"] == k]
    T = [f(r["T_K"]) for r in rows]; g = [f(r["ddG_kJmol"]) for r in rows]
    ax.plot(T, g, "-o", color=col, ms=3.5, lw=1.2)
    ax.axhline(f(rows[0]["N_electronic_kJmol"]), color=col, lw=0.7, ls=":")
    ax.text(402, g[-1], f"{k} ΔΔG", fontsize=5.6, va="center")
    ax.text(402, f(rows[0]["N_electronic_kJmol"]), f"{k} N (elec.)", fontsize=5.4, va="center", color=S.INK2)
ax.set_xlim(240, 490); ax.set_ylim(-25, -10)
ax.set_xlabel("temperature (K)"); ax.set_ylabel("N2−N1 selectivity (kJ mol$^{-1}$)")
ax.set_title("Thermal robustness (T01, T02)"); S.panel(ax, "e")

FIG.mkdir(exist_ok=True)
fig.savefig(FIG / "Figure5_prospective_heterocycles.pdf")
fig.savefig(FIG / "Figure5_prospective_heterocycles.png", dpi=600)
plt.close(fig)

# Extended Data: selection replay (certified outcomes, n = 6, descriptive)
fig, ax = plt.subplots(figsize=(3.5, 2.6))
cols = {"ISR": S.BLUE, "CHEM": S.ORANGE, "GEOM": S.AQUA, "EXH": S.MUTED}
for arm, col in cols.items():
    pts = [r for r in rep if r["arm"] == arm]
    xs = [0] + [f(r["cumulative_alloc_core_h"]) for r in pts]
    ys = [0] + [int(r["certified_E1"]) for r in pts]
    ax.step(xs, ys, where="post", color=col, lw=1.3)
    second = next(f(r["cumulative_alloc_core_h"]) for r in pts if int(r["certified_E1"]) == 2)
    ax.text(second + 1, 2.08 + 0.12 * list(cols).index(arm), f"{arm} {second:.1f}", fontsize=5.6, color=S.INK)
ax.set_xlabel("cumulative allocated core-h (incl. guidance)"); ax.set_ylabel("certified E1 molecules")
ax.set_ylim(0, 2.7); ax.set_yticks([0, 1, 2])
ax.set_title("Selection replay (T01–T06, descriptive)", fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "ExtendedData_selection_replay.pdf"); fig.savefig(FIG / "ExtendedData_selection_replay.png", dpi=600)
print("Figure 5 written")
