"""Inverse structural response (ISR): local maps from electronic targets to nuclear displacements.

Core relations (positive-definite Hessian ``H`` on the active subspace, property gradient ``g``):

    chi      = g^T H^-1 g
    q*       = H^-1 g dP / chi
    E_min    = dP^2 / (2 chi)
    Var(P)   = k_B T chi               (classical harmonic basin, linearised observable)

Version 2 adds electronic selectivity and constrained-stationarity tests (``isr.selectivity``),
matrix-free solution with Hessian-vector products (``isr.matrix_free``), gradient-transfer
diagnostics (``isr.transfer``), vertical-gradient vibronic analysis (``isr.spectroscopy``) and small
observable definitions (``isr.observables``). See ``docs/THEORY.md``, ``docs/CONVENTIONS.md`` and
``docs/API.md``. No module imports or calls an electronic-structure package.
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
from . import matrix_free, observables, selectivity, spectroscopy, transfer
from .matrix_free import conjugate_gradient, finite_difference_hvp, normalize_to_target
from .observables import bond_axis_field, shortest_cartesian_strain_ratio, thermal_property_rms
from .selectivity import (
    classify_constrained_stationary_point,
    curvature_resolution,
    energy_metric_cosine,
    lagrangian_curvature_terms,
    projected_lagrangian_hessian,
    selectivity_penalty,
    selectivity_penalty_from_cosine,
    tangent_basis,
)
from .spectroscopy import mode_relaxation, poisson_sticks, stick_first_moment, trace_first_moment
from .transfer import recovered_fraction, slope_fraction, transfer_terms

__version__ = "2.0.0"

__all__ = [name for name in dir() if not name.startswith("_")]
