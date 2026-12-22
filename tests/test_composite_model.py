import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import composite_model as m  # noqa: E402


def test_plain_ceramic_matches_exact_solution():
    assert m.threshold_time(0.0) == pytest.approx(m.analytic_crossing(), rel=2e-3)


def test_energy_is_conserved():
    _, _, _, err = m.simulate(m.properties(0.2), 60.0)
    assert err < 1e-10


def test_enthalpy_and_temperature_are_inverses():
    p = m.properties(0.2)
    T = np.linspace(0, 800, 500)
    assert np.allclose(m.temperature(m.enthalpy(T, p), p), T)


def test_latent_heat_is_fully_counted():
    p = m.properties(0.2)
    dry = dict(p, latent=0.0)
    extra = m.enthalpy(np.array([100.0]), p) - m.enthalpy(np.array([100.0]), dry)
    assert extra[0] == pytest.approx(0.2 * m.RHO_P * m.LATENT)


def test_conductivity_limits():
    assert m.maxwell_k(0.0) == pytest.approx(m.K_C)
    assert m.maxwell_k(1.0) == pytest.approx(m.K_P)


def test_causes_add_up_to_total_delay():
    total = m.threshold_time(0.2) - m.threshold_time(0.0)
    assert sum(m.split_causes(0.2).values()) == pytest.approx(total)


def test_answer_does_not_depend_on_grid():
    assert m.threshold_time(0.2, cells=40) == pytest.approx(m.threshold_time(0.2, cells=120), rel=5e-3)
