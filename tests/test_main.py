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


def test_distance():
    from main import km
    assert abs(km(0, 179.5, 0, -179.5) - 111.19) < .1 and km(10, 20, 10, 20) == 0


def test_forecast_of_another_earthquake_is_left_out(tmp_path, monkeypatch):
    import gzip, json, main
    m = {"t": 1000, "lat": 0, "lon": 0, "withdrawn": False}
    r = lambda created, lat: {"event": "e", "created": created, "par": {"regionType": "circle", "regionCenterLat": lat, "regionCenterLon": 0, "regionRadius": 10, "Mcat": 3, "magMain": 5}, "w": {}, "model": "x", "levels": 197}
    (tmp_path / "data").mkdir(); json.dump({"e": m}, open(tmp_path / "data/mainshocks.json", "w"))
    with gzip.open(tmp_path / "data/forecasts.jsonl.gz", "wt") as f:
        for x in (r(500, 0), r(2000, 5), r(3000, .1)):
            f.write(json.dumps(x) + "\n")
    monkeypatch.chdir(tmp_path); seen = {}
    monkeypatch.setattr(main.Catalogue, "read", classmethod(lambda c, p: None))
    monkeypatch.setattr(main, "cells", lambda F, *a: seen.update(n=[r["created"] for r in F]) or [])
    F, C, first, _, _, why = main.prepare("all")
    assert seen["n"] == [3000] and why["forecasts of another earthquake"] == 2
