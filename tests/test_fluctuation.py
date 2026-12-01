"""Classical harmonic fluctuation identities: Var(P) = kT chi, E[q|dP] = q*, Delta A = dP^2/(2 chi)."""
import numpy as np
import pytest

import isr
from isr import fluctuation as F
from isr.units import kT_hartree


def test_variance_identity_exact(spd, rng):
    H = spd(6)
    g = rng.standard_normal(6)
    kT = kT_hartree(298.15)
    Sigma = F.displacement_covariance(H, kT)
    assert g @ Sigma @ g == pytest.approx(F.property_variance(H, g, kT), rel=1e-12)
    assert F.property_variance(H, g, kT) == pytest.approx(kT * isr.compliance(H, g))


def test_gaussian_conditional_mean_equals_isr_displacement(spd, rng):
    H = spd(7)
    g = rng.standard_normal(7)
    kT = 0.37
    Sigma = F.displacement_covariance(H, kT)
    d = 0.11
    assert np.allclose(F.conditional_mean_from_covariance(Sigma, g, d), isr.first_order_response(H, g, d).displacement)
    assert np.allclose(F.conditional_mean_displacement(H, g, d), isr.first_order_response(H, g, d).displacement)


def test_free_energy_profile_equals_minimum_energy_and_is_temperature_independent(spd, rng):
    H = spd(5)
    g = rng.standard_normal(5)
    d = np.linspace(-0.2, 0.2, 9)
    chi = isr.compliance(H, g)
    for T in (100.0, 298.15, 1000.0):
        kT = kT_hartree(T)
        dA = F.fluctuation_free_energy(d, F.property_variance(H, g, kT), kT)
        assert np.allclose(dA, d ** 2 / (2 * chi))


def test_monte_carlo_sampling_confirms_identities(spd, rng):
    """Stochastic check of Var(P) and of the conditional mean (narrow slab around dP = Delta)."""
    H = spd(4, cond=10)
    g = rng.standard_normal(4)
    kT = 0.5
    q = F.sample_harmonic_displacements(H, kT, 400_000, rng=1)
    p = q @ g
    var = F.property_variance(H, g, kT)
    assert p.var() == pytest.approx(var, rel=0.01)
    delta = 0.8 * np.sqrt(var)
    sel = np.abs(p - delta) < 0.02 * np.sqrt(var)
    assert sel.sum() > 1000
    est = q[sel].mean(0)
    expect = isr.first_order_response(H, g, delta).displacement
    assert np.linalg.norm(est - expect) / np.linalg.norm(expect) < 0.08


def test_invalid_temperature():
    with pytest.raises(ValueError):
        kT_hartree(0.0)
    with pytest.raises(ValueError):
        F.property_variance(np.eye(2), [1.0, 0.0], -1.0)
