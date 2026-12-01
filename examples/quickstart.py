"""Quick start: first-order inverse structural response for a small synthetic system (no QM needed)."""
import numpy as np

import isr

# Positive-definite Hessian on three active coordinates (energy / length^2) and a property gradient.
H = np.array([[2.0, 0.3, 0.0],
              [0.3, 1.0, 0.2],
              [0.0, 0.2, 0.5]])
g = np.array([0.4, -0.1, 0.8])

sol = isr.first_order_response(H, g, target=0.05)
print("compliance chi = g^T H^-1 g      :", round(sol.compliance, 6))
print("displacement q* = H^-1 g dP / chi:", np.round(sol.displacement, 6))
print("attained linear change g.q*      :", round(float(g @ sol.displacement), 6))
print("minimum energy dP^2 / (2 chi)    :", round(sol.energy, 8))
print("unweighted step energy (higher)  :", round(isr.deformation_energy(H, isr.minimum_norm_step(g, 0.05)), 8))
