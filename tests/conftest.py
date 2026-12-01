from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def root():
    return ROOT


@pytest.fixture
def rng():
    return np.random.default_rng(20261130)


def random_spd(rng, n, cond=100.0):
    """Random symmetric positive-definite matrix with prescribed condition number."""
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    w = np.geomspace(1.0, cond, n)
    return (Q * w) @ Q.T


@pytest.fixture
def spd(rng):
    return lambda n, cond=100.0: random_spd(rng, n, cond)
