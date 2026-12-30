import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "analysis"))
from collections import Counter
import numpy as np
import audit
from audit import cells, coverage, informative, ratio, reliability
from score import Catalogue, clusters, part

DAY = 864e5
T0 = 1_780_000_000_000


def fc(event, created, bins, lat=0., lon=0., km=50., mc=3.0, start=None):
    s = created if start is None else start
    return {"event": event, "code": event, "created": created, "model": "RJ", "levels": 197, "par": {"regionType": "circle", "regionCenterLat": lat, "regionCenterLon": lon, "regionRadius": km, "Mcat": mc, "magMain": 6.},
            "w": {"day": {"start": s, "end": s + DAY, "bins": bins}}}


def test_circle_time_and_date_line():
    c = Catalogue([(1, 0, 179.9, 4, "a"), (2, 0, -179.9, 5, "b"), (3, 0, 170, 6, "c"), (9, 0, 180, 7, "d")])
    assert sorted(c.mags(0, 180, 30, 0, 5)) == [4, 5]


def test_counts_exclusions_and_magnitude_levels():
    cat = Catalogue([(T0 + 10, 0, 0, 3.4, "a"), (T0 + 20, 0, .1, 4.0, "b"), (T0 - 5, 0, 0, 7, "before"), (T0 + 30, 3, 3, 7, "far")])
    why = Counter()
    C = cells([fc("x", T0, [[3.0, .5, 0, 3, 1, []], [4.0, .1, 0, 0, 0, []]])], cat, set(), why)
    assert [(c["m"], c["count"]) for c in C] == [(3.0, 2), (4.0, 1)]
    C = cells([fc("x", T0, [[3.0, .5, 0, 3, 1, []], [4.0, .1, 0, 0, 0, []]], mc=3.5)], cat, set(), why)
    assert [c["m"] for c in C] == [4.0] and why["below the completeness level"] == 1
    late = fc("x", audit.END - DAY / 2, [[3.0, .5, 0, 3, 1, []]])
    assert cells([late], cat, set(), why) == [] and why["window not over"] == 1


def test_overlapping_sequences_share_a_group():
    e = lambda lon, t: dict(lat=0, lon=lon, km=50, t0=t, t1=t + DAY)
    g = clusters({"a": e(0, 0), "b": e(.5, 0), "c": e(5, 0), "d": e(0, 100 * DAY)})
    assert g["a"] == g["b"] and len({g["a"], g["c"], g["d"]}) == 3


def test_honest_forecasts_score_as_honest_and_biased_ones_do_not():
    rng = np.random.default_rng(4)
    F, Q = [], [(T0 - 9, 80, 0, 3.5, "earlier"), (T0 + DAY, 80, 0, 3.5, "later")]
    for i in range(800):
        lam = float(rng.choice([.01, .5, 3.])); lat, lon = (i // 40) * 4 - 40., (i % 40) * 4 - 80.
        sim = np.sort(rng.poisson(lam, 20000)); lo, hi = np.quantile(sim, [.025, .975])
        F.append(fc(f"e{i}", T0, [[3.0, 1 - np.exp(-lam), lo, hi, np.median(sim), []]], lat, lon))
        Q += [(T0 + 1 + rng.random() * DAY / 2, lat, lon, 3.5, f"{i}-{k}") for k in range(rng.poisson(lam))]
    C = cells(F, Catalogue(Q), set(), Counter())
    r = ratio(C, 200); assert r["ci"][0] < 1 < r["ci"][1] and abs(r["est"] - 1) < .12
    assert coverage(C, 100)["inside"]["est"] > .94 and coverage(informative(C), 100)["events"] < 800
    for b in reliability(C):
        assert abs(b["forecast"] - b["happened"]) < .08
    for c in C:
        c["p"] = min(1, 2 * c["p"])
    assert ratio(C, 200)["ci"][1] < .9


def test_one_weight_per_event_and_stable_split():
    C = [dict(event="a", group="a", p=.5, count=1)] * 99 + [dict(event="b", group="b", p=.5, count=0)]
    assert ratio(C, 10)["observed"] == 1 and ratio(C, 10)["expected"] == 1
    assert .27 < np.mean([part(f"ev{i}") == "explore" for i in range(4000)]) < .33


def test_missing_outcomes_stop_the_run():
    import pytest
    late = Catalogue([(T0 + 5 * DAY, 0, 0, 4, "a"), (T0 + 9 * DAY, 0, 0, 4, "b")])
    with pytest.raises(SystemExit):
        cells([fc("x", T0, [[3.0, .5, 0, 3, 1, []]])], late, set(), Counter())
