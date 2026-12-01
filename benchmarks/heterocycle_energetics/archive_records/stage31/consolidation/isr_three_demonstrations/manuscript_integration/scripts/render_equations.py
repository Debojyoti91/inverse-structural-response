"""Render the 16 display equations of the revised manuscript (matplotlib mathtext, Computer Modern) to PNG."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams["mathtext.fontset"] = "cm"
OUT = Path(__file__).resolve().parents[1] / "figures" / "equations"
OUT.mkdir(parents=True, exist_ok=True)
B = r"\mathbf"
EQ = {
    1: r"$\Delta P = \mathbf{g}^{\mathsf{T}}\mathbf{q} + \mathcal{O}(\Vert\mathbf{q}\Vert^{2})$",
    2: r"$\Delta E_{\mathrm{def}} = \frac{1}{2}\,\mathbf{q}^{\mathsf{T}}\mathbf{H}\,\mathbf{q} + \mathcal{O}(\Vert\mathbf{q}\Vert^{3})$",
    3: r"$\mathbf{q}^{\star} = \underset{\mathbf{q}}{\arg\min}\;\frac{1}{2}\,\mathbf{q}^{\mathsf{T}}\mathbf{H}\,\mathbf{q}\quad\mathrm{subject\ to}\quad \mathbf{g}^{\mathsf{T}}\mathbf{q} = \Delta P$",
    4: r"$\mathbf{q}^{\star} = \dfrac{\mathbf{H}^{-1}\mathbf{g}}{\mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g}}\,\Delta P$",
    5: r"$\chi_{P} = \mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g}$",
    6: r"$\Delta E_{\min} = \dfrac{(\Delta P)^{2}}{2\chi_{P}}$",
    7: r"$\chi_{P} = \sum_{i}\dfrac{(\mathbf{e}_{i}^{\mathsf{T}}\mathbf{g})^{2}}{k_{i}}$",
    8: r"$\mathbf{M} = \mathbf{G}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{G}$",
    9: r"$\mathbf{q}^{\star} = \mathbf{H}^{-1}\mathbf{G}\,\mathbf{M}^{-1}\Delta\mathbf{p}$",
    10: r"$\Delta E_{\min} = \frac{1}{2}\,\Delta\mathbf{p}^{\mathsf{T}}\mathbf{M}^{-1}\Delta\mathbf{p}$",
    11: r"$\Delta P = \mathbf{g}^{\mathsf{T}}\mathbf{q} + \frac{1}{2}\,\mathbf{q}^{\mathsf{T}}\mathbf{K}_{P}\,\mathbf{q} + \mathcal{O}(\Vert\mathbf{q}\Vert^{3})$",
    12: r"$(\mathbf{H} - \lambda\mathbf{K}_{P})\,\mathbf{q} = \lambda\,\mathbf{g},\qquad \mathbf{g}^{\mathsf{T}}\mathbf{q} + \frac{1}{2}\,\mathbf{q}^{\mathsf{T}}\mathbf{K}_{P}\,\mathbf{q} = \Delta P$",
    13: r"$\mathbf{q}(\lambda) = \lambda\sum_{i}\dfrac{\mathbf{v}_{i}\,(\mathbf{v}_{i}^{\mathsf{T}}\mathbf{g})}{1 - \lambda\Lambda_{i}},\qquad \mathbf{K}_{P}\mathbf{v}_{i} = \Lambda_{i}\mathbf{H}\mathbf{v}_{i}$",
    14: r"$r_{c} = \dfrac{(\mathbf{u}_{c}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g})^{2}}{(\mathbf{u}_{c}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{u}_{c})\,(\mathbf{g}^{\mathsf{T}}\mathbf{H}^{-1}\mathbf{g})},\qquad \Delta E_{c} = \dfrac{\Delta E_{\min}}{r_{c}}$",
    15: r"$A_{\mathrm{pred}} = s_{B}\,\Delta c$",
    16: r"$N = A + C + R$",
}
for n, tex in EQ.items():
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, tex, fontsize=13)
    fig.savefig(OUT / f"eq{n:02d}.png", dpi=600, bbox_inches="tight", pad_inches=0.02, facecolor="white")
    plt.close(fig)
print("rendered", len(EQ), "equations to", OUT)
