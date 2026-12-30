import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "collect"))
from collect import forecasts, withdrawn

mk = lambda *v: {"properties": {"products": {"oaf": list(v)}}}
UP = {"code": "a", "status": "UPDATE", "updateTime": 1, "contents": {"forecast.json": {"url": "u"}}}
GONE = {"code": "a", "status": "DELETE", "updateTime": 2, "contents": []}


def test_withdrawn_forecast_is_still_read():
    d = mk(GONE, UP)
    assert withdrawn(d) and list(forecasts(d)) == [("a", "UPDATE", 1, "u")]


def test_reissued_forecast_is_live():
    assert not withdrawn(mk(GONE, dict(UP, updateTime=3))) and not withdrawn(mk())


def test_days_until_removal():
    from collect import removed
    d = mk(dict(GONE, updateTime=2 * 86400000), UP); d["properties"]["time"] = 0
    assert removed(d) == 2 and removed(mk(UP)) is None
