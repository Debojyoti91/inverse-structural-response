"""Predefined acceptance criteria of the manuscript studies (Methods 4.6, 4.8, 4.13).

These functions encode the archived thresholds so that archived classifications can be
re-derived from archived numbers. They are not tuned and must not be relaxed to make a case pass.
"""
from __future__ import annotations

from dataclasses import dataclass

#: Closed-shell closure band: 8 % of the target change (Fukui, IP).
CLOSED_SHELL_BAND_FRACTION = 0.08
#: Radical closure band (electrophilicity): 2 meV.
RADICAL_BAND_EV = 0.002
#: Radical partial band upper bound: 10 meV.
RADICAL_PARTIAL_EV = 0.010
#: Accepted QM / harmonic deformation-energy ratio.
ENERGY_RATIO_RANGE = (0.5, 2.0)
#: KSI collective study: field tolerance max(1 MV/cm, 10 % of |target|); energy within 20 % of prediction.
KSI_FIELD_ABS_MV_CM = 1.0
KSI_FIELD_REL = 0.10
KSI_ENERGY_REL = 0.20


def closed_shell_closure_ok(target: float, achieved: float, band_fraction: float = CLOSED_SHELL_BAND_FRACTION) -> bool:
    return abs(achieved - target) <= band_fraction * abs(target)


def energy_ratio_ok(qm_energy: float, harmonic_energy: float, lo_hi=ENERGY_RATIO_RANGE) -> bool:
    if harmonic_energy <= 0:
        return False
    r = qm_energy / harmonic_energy
    return lo_hi[0] <= r <= lo_hi[1]


def radical_outcome(closure_error_ev: float) -> str:
    """Pass (|closure| <= 2 meV), partial (2-10 meV) or fail (Methods 4.8)."""
    a = abs(closure_error_ev)
    if a <= RADICAL_BAND_EV:
        return "pass"
    if a <= RADICAL_PARTIAL_EV:
        return "partial"
    return "fail"


@dataclass(frozen=True)
class KSIEndpointVerdict:
    field_tolerance: float
    energy_tolerance: float
    field_pass: bool
    energy_pass: bool

    @property
    def met(self) -> bool:
        return self.field_pass and self.energy_pass


def ksi_endpoint_verdict(target_mv_cm: float, dft_field_change: float, predicted_energy: float, dft_energy: float) -> KSIEndpointVerdict:
    """Field and energy criteria of the collective KSI study (not a certification of a constrained minimum)."""
    ftol = max(KSI_FIELD_ABS_MV_CM, KSI_FIELD_REL * abs(target_mv_cm))
    etol = KSI_ENERGY_REL * abs(predicted_energy)
    return KSIEndpointVerdict(ftol, etol, abs(dft_field_change - target_mv_cm) <= ftol, abs(dft_energy - predicted_energy) <= etol)


def relative_error_pct(prediction: float, reference: float, floor: float = 1e-6):
    """``100 |prediction - reference| / |reference|``; ``None`` if ``|reference| <= floor`` (Methods 4.12)."""
    if abs(reference) <= floor:
        return None
    return 100.0 * abs(prediction - reference) / abs(reference)
