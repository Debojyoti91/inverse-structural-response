"""Inverse structural response (ISR): local maps from electronic targets to nuclear displacements.

Core relations (positive-definite Hessian ``H`` on the active subspace, property gradient ``g``):

    chi      = g^T H^-1 g
    q*       = H^-1 g dP / chi
    E_min    = dP^2 / (2 chi)
    Var(P)   = k_B T chi               (classical harmonic basin, linearised observable)

See ``docs/THEORY.md`` and ``docs/CONVENTIONS.md``.
"""
from .constraints import (
    CoordinateRetention,
    angle_gradient,
    angle_value,
    constrained_response,
    coordinate_retention,
    distance_gradient,
    fixed_coordinate_rows,
    rank_coordinates_by_retention,
    symmetry_parity,
    symmetry_restricted_response,
)
from .diagnostics import confusion_counts, hessian_conditioning, pole_locality_rule, wilson_interval
from .first_order import (
    FirstOrderSolution,
    compliance,
    deformation_energy,
    energy_with_reference_gradient,
    first_order_response,
    minimum_energy,
    minimum_norm_step,
    mode_compliance_shares,
    unit_response,
)
from .fluctuation import (
    conditional_mean_displacement,
    conditional_mean_from_covariance,
    displacement_covariance,
    fluctuation_free_energy,
    property_variance,
)
from .linalg import ISRError, NotPositiveDefiniteError, SPDSolver, UncontrollableTargetError
from .modes import NormalModes, normal_modes, translation_rotation_basis, vibrational_projector
from .multiproperty import compliance_matrix, gradient_cosine, multi_property_response, selective_cost_factor
from .second_order import generalized_spectrum, response_poles, second_order_analysis

__version__ = "1.0.0"

__all__ = [name for name in dir() if not name.startswith("_")]
