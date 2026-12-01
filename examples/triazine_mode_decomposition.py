"""Reproduce the 1,2,4-triazine Fukui-function response (manuscript Figs. 2-3) from archived derivative arrays."""
from pathlib import Path

import numpy as np

import isr
from isr import constraints as C
from isr import modes as M
from isr.units import BOHR_TO_ANGSTROM, HARTREE_TO_KCAL_MOL

ROOT = Path(__file__).resolve().parents[1]
d = np.load(ROOT / "benchmarks/molecular_response/data/triazine124/system.npz")
K, J, N, r0, masses = d["K"], d["J_fminus"], d["N"], d["r0"], d["masses"]

sol = isr.first_order_response(K, J, 0.010)                       # +0.010 e at N2
print(f"harmonic cost: {sol.energy * HARTREE_TO_KCAL_MOL:.4f} kcal/mol")
shares = isr.mode_compliance_shares(K, J)
_, reflect = M.plane_reflection(r0)
parity = C.symmetry_parity(N, M.mass_vector(masses), reflect)
print(f"antisymmetric modes: {(parity < -0.99).sum()}, their compliance share: {shares[parity < -0.99].sum():.1e}")
print(f"six leading modes: {100 * np.sort(shares)[::-1][:6].sum():.2f} % of compliance")
u = N.T @ C.angle_gradient(r0 / BOHR_TO_ANGSTROM, 0, 1, 2)       # N1-N2-C3 angle row in mode space
r = C.coordinate_retention(K, J, u)
print(f"N1-N2-C3 opening: {np.degrees(u @ sol.displacement):.3f} deg; clamp retention {100 * r.retention:.1f} %")
c = r.clamp_for_full_target(0.010)
print(f"relaxed clamp for the full target: {np.degrees(c):.3f} deg at {r.energy_at_clamp(c) * HARTREE_TO_KCAL_MOL:.3f} kcal/mol")
