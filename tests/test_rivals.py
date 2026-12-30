import math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "analysis"))
import numpy as np
from rivals import background, compare, formula, past


def test_formula_matches_numerical_integral():
    t = np.linspace(1, 8, 200001); r = 10 ** (-1.67 + .91 * 2) * (t + .05) ** -1.08
    assert abs(formula(6, 4, 1, 8) - float(((r[1:] + r[:-1]) / 2 * np.diff(t)).sum())) < 1e-6


def test_background_scaling(tmp_path):
    f = tmp_path / "h.csv"
    f.write_text("time,latitude,longitude,mag,type\n" + "2010-01-01T00:00:00Z,0,0.1,4.1,earthquake\n" * 20 + "2024-05-01T00:00:00Z,0,0,5,earthquake\n2010-01-01T00:00:00Z,0,3,6,earthquake\n2010-01-01T00:00:00Z,0,0,5,explosion\n")
    r = past(f, 0, 0, 50, 4.0)
    assert abs(r - 20.5 / 18.75) < 1e-9 and abs(background(r, 4, 5, 365.25) - r / 10) < 1e-9


def test_true_probabilities_beat_wrong_ones():
    rng = np.random.default_rng(1); p = rng.choice([.05, .4, .9], 3000); y = rng.random(3000) < p
    R = compare(p, np.full(3000, y.mean()), y, np.ones(3000), list(range(3000)), 100)
    assert R["gain_bits"]["ci"][0] > 0 and R["brier"] < R["brier_rival"]
