"""Electronic selectivity from released inputs: Eq. 4 penalty and the MMN constrained-saddle test.

Run from the repository root:  python examples/selectivity_penalty.py
"""
from pathlib import Path

import numpy as np

from isr import selectivity as S

ROOT = Path(__file__).resolve().parents[1] / "reproduction" / "inputs"
SETUP = {"butadiene": "stage23/setup/butadiene", "vinylacetylene": "stage28/phaseB/setup/vinylacetylene",
         "methylenemalononitrile": "stage28/phaseB/setup/methylenemalononitrile"}

for name, rel in SETUP.items():
    z = np.load(ROOT / rel / "system.npz")
    K, gap, ip = z["K"], z["J_gap"], z["J_ip"]          # mode force constants and mode gradients
    c = S.energy_metric_cosine(K, gap, ip)
    print(f"{name:24s} c = {c:+.4f}   Pi = 1/(1-c^2) = {S.selectivity_penalty(K, gap, ip):6.2f}")

# Constrained stationary-point test at the MMN paired endpoint (archived finite-difference blocks).
d = ROOT / "paired_selectivity_constrained_minima/07_endpoint_hessians/MMN_PAIRED"
import json
r = json.loads((d / "HESSIAN_RESULT.json").read_text())
m = np.load(d / "HESSIAN_MATRICES.npz")
lg, li = r["lambda_Eh_per_eV"]
HE, HI = 0.5 * (m["HE_raw"] + m["HE_raw"].T), 0.5 * (m["HI_raw"] + m["HI_raw"].T)
B = S.projected_lagrangian_hessian(HE, [m["HG"], HI], [lg, li])
w, V = np.linalg.eigh(B)
ss = r["step_sensitivity"][0]
u = S.curvature_resolution(ss["spread"], ss["assembled_vs_direct_h"], abs(V[:, 0] @ (HE - m["HE_val"]) @ V[:, 0]),
                           S.spectral_asymmetry_bound(m["HE_raw"], [m["HI_raw"]], [li]))
cls = S.classify_constrained_stationary_point(w, u, gates_passed=all(r["gates"].values()))
print(f"MMN paired endpoint: lowest curvature {w[0]:+.5f} +- {u:.5f} Eh/bohr^2 -> {cls.classification}")
