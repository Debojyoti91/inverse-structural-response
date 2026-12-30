"""Matrix-free ISR on a model energy surface: FD Hessian-vector products, CG, Eq. S7 normalisation, closure.

Only a gradient function is needed; no Hessian is formed. Here the 'energy' is a quartic model, so the
closure loop has something to correct.  Run:  python examples/matrix_free_cg.py
"""
import numpy as np

from isr import matrix_free as MF

rng = np.random.default_rng(7)
n = 40
Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
H0 = (Q * np.geomspace(0.05, 2.0, n)) @ Q.T                 # reference Hessian (never passed to the solver)
g = rng.standard_normal(n) / np.sqrt(n)                      # property gradient


def energy_gradient(x):
    return H0 @ x + 0.5 * x * x                               # quadratic + weak anharmonic term


def prop(x):
    return g @ x + 0.02 * np.sum(x ** 2)                      # property with curvature


hvp = lambda v: MF.finite_difference_hvp(energy_gradient, np.zeros(n), v, h=MF.ARCHIVED_HVP_STEP_BOHR)
res = MF.conjugate_gradient(hvp, g, levels=(1e-2, 1e-3), maxiter=200)
for lvl, s in sorted(res.snapshots.items(), reverse=True):
    print(f"CG level {lvl:g}: {s.iteration} Hessian-vector products, relative residual {s.relative_residual:.2e}")
u = res.snapshots[1e-3].solution
d = 0.05
step = MF.normalize_to_target(u, g, d)
print("linear target met by the normalised step:", np.isclose(g @ step, d))
cl = MF.secant_closure(prop, step, d, tol=1e-6)
print(f"closure: converged={cl['converged']} after {cl['closures']} secant updates")
