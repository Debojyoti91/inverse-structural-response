"""Selective paired-property control, second-order roots/poles and the harmonic fluctuation identity (synthetic data)."""
import numpy as np

import isr
from isr import second_order as S
from isr.units import kT_hartree

rng = np.random.default_rng(0)
K = np.array([0.02, 0.05, 0.10, 0.30])                             # mode force constants
g1, g2 = rng.standard_normal(4) * 0.01, rng.standard_normal(4) * 0.01

# change property 1 by 0.002 while holding property 2 at its reference value
m = isr.multi_property_response(K, np.column_stack([g1, g2]), [0.002, 0.0])
print("selective-control energy penalty factor 1/(1-cos^2):", round(isr.selective_cost_factor(K, g1, g2), 4),
      "| check:", round(m.energy / isr.first_order_response(K, g1, 0.002).energy, 4))

# second-order property expansion: poles and all real stationary roots
W = np.diag([-0.8, 0.1, 0.3, -0.2]) * 0.01
a = S.second_order_analysis(K, W, g1, 0.002)
print("poles:", np.round(a.poles, 3), "| principal branch:", np.round(a.principal_interval, 3))
for r in a.roots:
    print(f"  lambda={r.multiplier:9.4f}  E={r.harmonic_energy:.3e}  margin={r.pole_margin:.3f}  {r.character}"
          f"{'  <- production root' if r is a.production_root() else ''}")

# classical harmonic limit: Var(P) = kT chi and the conditional mean displacement equals q*
kT = kT_hartree(298.15)
print("Var(P)/(kT chi) =", isr.property_variance(K, g1, kT) / (kT * isr.compliance(K, g1)))
