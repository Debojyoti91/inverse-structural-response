"""Physical constants and unit conversions used by the ISR studies.

All ISR linear algebra is unit-agnostic: a Hessian ``H`` (energy / length^2 in some coordinate
system) and a property gradient ``g`` (property / length in the same coordinates) give a
compliance ``chi = g^T H^-1 g`` in property^2 / energy. The archived studies used atomic units
for energies (Hartree, Eh) and lengths (bohr), and mass-weighted coordinates in bohr amu^1/2.

Two bohr-to-angstrom values occur in the archive and are kept distinct so that archived
numbers are reproduced exactly:

* ``BOHR_TO_ANGSTROM`` (0.52917721092) is ``pyscf.lib.param.BOHR``. It was used in the molecular
  studies (triazine, radicals, heterocycles, clamp-selection comparison).
* ``BOHR_TO_ANGSTROM_CODATA2018`` (0.529177210903) was used in the KSI cluster study
  (``numerics.py`` of the collective KSI calculation).

The relative difference is 3e-11, far below any reported precision.
"""
from __future__ import annotations

#: Angstrom per bohr, PySCF ``lib.param.BOHR`` (molecular studies).
BOHR_TO_ANGSTROM = 0.52917721092
#: Angstrom per bohr, CODATA 2018 (KSI cluster study).
BOHR_TO_ANGSTROM_CODATA2018 = 0.529177210903
#: eV per Hartree (project ``EV_PER_HARTREE``).
HARTREE_TO_EV = 27.211386245988
#: kcal/mol per Hartree.
HARTREE_TO_KCAL_MOL = 627.509474
#: kJ/mol per Hartree.
HARTREE_TO_KJ_MOL = 2625.499639
#: kJ per kcal (thermochemical calorie).
KCAL_TO_KJ = 4.184
#: MV/cm per atomic unit of electric field (KSI study, ``AU_FIELD``).
AU_FIELD_TO_MV_PER_CM = 5142.20674763
#: Boltzmann constant in Hartree per kelvin (CODATA 2018: 3.166811563e-6 Eh/K).
BOLTZMANN_HARTREE_PER_K = 3.166811563e-6
#: k_B T at 298.15 K in kcal/mol, the value used in the archived analyses.
KT298_KCAL_MOL = 0.5924837
#: Harmonic wavenumber (cm^-1) per sqrt(Eh / (bohr^2 amu)), KSI ``numerics.FREQ``.
FREQ_CM1_PER_SQRT_AU_AMU = 5140.487143715828


def hartree_to_kcal_mol(e):
    return e * HARTREE_TO_KCAL_MOL


def kcal_mol_to_hartree(e):
    return e / HARTREE_TO_KCAL_MOL


def hartree_to_ev(e):
    return e * HARTREE_TO_EV


def ev_to_hartree(e):
    return e / HARTREE_TO_EV


def hartree_to_kj_mol(e):
    return e * HARTREE_TO_KJ_MOL


def bohr_to_angstrom(x, codata2018: bool = False):
    return x * (BOHR_TO_ANGSTROM_CODATA2018 if codata2018 else BOHR_TO_ANGSTROM)


def angstrom_to_bohr(x, codata2018: bool = False):
    return x / (BOHR_TO_ANGSTROM_CODATA2018 if codata2018 else BOHR_TO_ANGSTROM)


def au_field_to_mv_per_cm(f):
    return f * AU_FIELD_TO_MV_PER_CM


def mv_per_cm_to_au_field(f):
    return f / AU_FIELD_TO_MV_PER_CM


def kT_hartree(temperature_K: float) -> float:
    """k_B T in Hartree."""
    if not temperature_K > 0:
        raise ValueError("temperature must be positive")
    return BOLTZMANN_HARTREE_PER_K * temperature_K


def wavenumber_from_force_constant(k_au_amu):
    """Harmonic wavenumber (cm^-1) from a mass-weighted force constant in Eh/(bohr^2 amu).

    Negative force constants return negative numbers (imaginary-mode convention).
    """
    import numpy as np

    k = np.asarray(k_au_amu, dtype=float)
    return np.sign(k) * np.sqrt(np.abs(k)) * FREQ_CM1_PER_SQRT_AU_AMU
