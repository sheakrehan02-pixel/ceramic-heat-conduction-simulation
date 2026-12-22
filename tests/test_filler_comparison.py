import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import composite_model as cm
import filler_comparison as fc


def test_matches_exact_solution_and_first_solver():
    t, _ = fc.solve([fc.PLAIN], probe="mid", limit=100.0, cells=80)
    assert abs(t[0] - cm.analytic_crossing()) < 0.05
    p = fc.mix(0.2, fc.FILLERS["paraffin"])
    t, _ = fc.solve([p], probe="mid", limit=100.0, cells=80)
    assert abs(t[0] - cm.threshold_time(0.2)) / t[0] < 0.005


def test_energy_is_conserved_for_every_filler():
    assert all(v["energy_error"] < 1e-9 for v in fc.compare().values())


def test_grid_is_fine_enough():
    p = [fc.mix(0.2, fc.FILLERS["ATH"])]
    a, b = (fc.solve(p, cells=c)[0][0] for c in (60, 120))
    assert abs(a - b) / b < 0.005


def test_best_reaction_temperature_is_below_the_limit():
    s = fc.sweep_reaction_temperature()
    best = s["start_C"][max(range(len(s["time_s"])), key=s["time_s"].__getitem__)]
    assert 80 <= best <= 140 < fc.LIMIT
    assert max(s["time_s"]) > 2 * s["no_reaction_s"]


def test_zero_filler_is_plain_ceramic():
    t, _ = fc.solve([fc.PLAIN, fc.mix(0.0, fc.FILLERS["ATH"])])
    assert abs(t[0] - t[1]) < 1e-6
