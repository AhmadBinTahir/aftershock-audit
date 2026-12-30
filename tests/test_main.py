import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "analysis"))
import numpy as np
from main import gap, ratio_boot, tail


def test_exact_tail():
    assert abs(tail([.5, .5], 0) - .25) < 1e-12 and abs(tail([.2, .3], 1) - .94) < 1e-12


def test_exact_test_is_right_for_honest_forecasts():
    rng = np.random.default_rng(2); p = rng.uniform(0, .5, 60)
    assert np.mean([tail(p, int((rng.random(60) < p).sum())) <= .025 for _ in range(1500)]) <= .035


def test_ratio_interval_covers_truth():
    rng = np.random.default_rng(5); hit = 0
    for i in range(200):
        p = rng.uniform(.1, .6, 150); y = (rng.random(150) < .5 * p).astype(float)
        c = ratio_boot(y, p, np.ones(150), list(range(150)), 400, i)["ci"]; hit += c[0] <= .5 <= c[1]
    assert hit >= 180


def test_gap_sign():
    mk = lambda e, p, k: dict(event=e, group=e, p=p, count=k)
    A = [mk(i, .5, int(i % 4 == 0)) for i in range(80)]; B = [mk(i, .5, int(i % 2 == 0)) for i in range(80)]
    assert gap(A, B)["ci"][1] < 0
