"""KSI active-site cluster: unrestricted vs probe-fixed compliance from the archived Hessian and field gradient."""
import json
from pathlib import Path

import numpy as np

import isr
from isr import constraints as C
from isr.units import HARTREE_TO_KCAL_MOL

D = Path(__file__).resolve().parents[1] / "benchmarks/ksi_electrostatics/collective_isr/inputs"
H, g = np.load(D / "mobile_hessian.npy"), np.load(D / "field_gradient.npy")          # Eh/bohr^2, (MV/cm)/bohr
mob = json.loads((D / "boundaries.json").read_text())["mobile_atoms_zero_based"]
mapping = json.loads((D / "model.json").read_text())["mapping"]
probe = [3 * j + c for j, a in enumerate(mob) if mapping[a]["fragment"] == "probe" for c in range(3)]
free = C.constrained_response(H, g)
fixed = C.constrained_response(H, g, C.fixed_coordinate_rows(probe, H.shape[0]))
print(f"chi unrestricted {free.compliance:.1f}, probe fixed {fixed.compliance:.1f} (MV/cm)^2/Eh")
print(f"harmonic cost of +5 MV/cm: {free.energy(5) * HARTREE_TO_KCAL_MOL:.3f} vs {fixed.energy(5) * HARTREE_TO_KCAL_MOL:.3f} kcal/mol "
      f"(penalty {free.compliance / fixed.compliance:.2f}x; reported 1.90 includes the residual reference-gradient term)")
