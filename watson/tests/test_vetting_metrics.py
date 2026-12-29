"""Vetting metrics and TRICERATOPS regression tests on synthetic light curves (offline)."""
import numpy as np
import pytest
from lcbuilder.star.starinfo import StarInfo

from watson.watson import Watson

pytestmark = pytest.mark.integration


def light_curve(depth, period, cadence_minutes=30, secondary=0.0, noise=5e-4, seed=0):
    rng = np.random.default_rng(seed)
    time = np.arange(1500, 1527, cadence_minutes / 1440)
    phase = np.abs((time - 1501 + period / 2) % period - period / 2)
    flux = 1 - depth * (phase < 0.06) - secondary * (np.abs(phase - period / 2) < 0.06)
    return time, flux + rng.normal(0, noise, time.size)


@pytest.mark.parametrize("depth, significant", ((0, False), (2e-3, True)))
def test_bootstrap_fap_tells_noise_from_transits(depth, significant):
    time, flux = light_curve(depth, 5.0)
    np.random.seed(0)
    fap = Watson.compute_bootstrap_fap(
        time,
        flux,
        5.0,
        0.12,
        StarInfo(radius=1.0, mass=1.0),
        np.full(time.size, 5e-4),
        bootstrap_scenarios=10,
    )
    assert (fap <= 0.1) == significant
