"""Small observable definitions used with ISR (no electronic-structure calls).

* ``bond_axis_field`` - Eq. S3: ``F = [V(R_C) - V(R_O)] / |R_O - R_C|``, positive along C->O.
  ``V`` is the electrostatic potential of the environment (in the manuscript, the cluster or embedded
  potential minus that of the isolated probe at identical probe geometry).
* ``vertical_ionization_energy`` - cation minus neutral total energy at one geometry.
* ``shortest_cartesian_strain_ratio`` - harmonic cost of the shortest Cartesian displacement that
  meets a linear target, relative to the ISR minimum: ``(g^T H g)(g^T H^-1 g)/(g^T g)^2`` (>= 1).
* ``thermal_property_rms`` - ``sqrt(kT chi)`` in a classical harmonic basin.
"""
from __future__ import annotations

import numpy as np

from .linalg import ISRError, as_finite_array, as_solver
from .units import AU_FIELD_TO_MV_PER_CM, HARTREE_TO_EV


def bond_axis_field(V_C: float, V_O: float, R_C, R_O, to_mv_per_cm: bool = True) -> float:
    """Bond-averaged field along C->O from potentials (atomic units) and positions (bohr)."""
    d = float(np.linalg.norm(as_finite_array(R_O, "R_O", 1) - as_finite_array(R_C, "R_C", 1)))
    if d <= 0:
        raise ISRError("coincident atoms")
    F = (float(V_C) - float(V_O)) / d
    return F * AU_FIELD_TO_MV_PER_CM if to_mv_per_cm else F


def vertical_ionization_energy(E_cation_eh: float, E_neutral_eh: float, in_ev: bool = True) -> float:
    """Vertical IP, cation minus neutral total energy (hartree in; eV out unless ``in_ev=False``)."""
    d = float(E_cation_eh) - float(E_neutral_eh)
    return d * HARTREE_TO_EV if in_ev else d


def shortest_cartesian_strain_ratio(H, g) -> float:
    """``(g^T H g)(g^T H^-1 g)/(g^T g)^2``: strain of the shortest (Euclidean) step meeting ``g^T q = d`` relative to ISR.

    ``H`` and ``g`` must be expressed in an orthonormal frame of the allowed subspace (e.g. ``Q = qr(N)``) for the
    Euclidean norm to be the Cartesian norm; in a non-orthonormal internal basis the ratio is not the Cartesian one.
    """
    solver = as_solver(H)
    g = as_finite_array(g, "g", 1)
    gg = float(g @ g)
    if gg == 0:
        raise ISRError("zero gradient")
    return solver.quad(g) * float(g @ solver.solve(g)) / gg ** 2


def thermal_property_rms(chi: float, kT: float) -> float:
    """Classical RMS fluctuation ``sqrt(kT chi)`` (``kT`` in the energy unit of ``chi``'s denominator)."""
    if chi < 0 or kT < 0:
        raise ISRError("chi and kT must be non-negative")
    return float(np.sqrt(kT * chi))
