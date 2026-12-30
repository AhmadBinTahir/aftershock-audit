"""Collect every readable USGS aftershock forecast, live or withdrawn, and the catalogues used to score them.

Resumable. Standard library only. usage: collect.py OUTDIR   (several hours, a few GB, at a polite rate)
"""
import csv, json, os, sys, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date

API = "https://earthquake.usgs.gov/fdsnws/event/1/query"


def get(url, tries=4, **q):
    for k in range(tries):
        try:
            return urllib.request.urlopen(url + ("?" + urllib.parse.urlencode(q) if q else ""), timeout=100).read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(3 + 4 * k)


def save(path, make):
    if not os.path.exists(path):
        b = make(); open(path + ".part", "wb").write(b); os.replace(path + ".part", path)
    return path


def event_ids():
    """The ordinary query hides events whose forecast was withdrawn; includedeleted shows them."""
    ids = set()
    for q in ({"producttype": "oaf"}, {"producttype": "oaf", "includedeleted": "true", "starttime": "2024-06-01"}, {"producttype": "event-sequence", "includedeleted": "true", "starttime": "2024-06-01"}):
        ids |= {f["id"] for f in json.loads(get(API, **{"format": "geojson", "starttime": "2015-01-01", **q}))["features"]}
    return sorted(ids)


def forecasts(detail):
    """(code, status, updateTime, url) of each version; a withdrawal is a product without contents."""
    for o in sorted(detail["properties"]["products"].get("oaf", []), key=lambda o: o["updateTime"]):
        c = o["contents"].get("forecast.json") if isinstance(o["contents"], dict) else None
        if c:
            yield o["code"], o["status"], o["updateTime"], c["url"]


def withdrawn(detail):
    v = detail["properties"]["products"].get("oaf", [])
    return bool(v) and max(v, key=lambda o: o["updateTime"])["status"] == "DELETE"


def removed(detail):
    """Days from the earthquake to the withdrawal of its forecast."""
    v = detail["properties"]["products"].get("oaf", [])
    return round((max(o["updateTime"] for o in v) - detail["properties"]["time"]) / 864e5, 3) if withdrawn(detail) else None


def main(out):
    for d in ("detail", "catalogue", "history"):
        os.makedirs(f"{out}/{d}", exist_ok=True)
    D = {}
    for i in event_ids():
        try:
            D[i] = json.load(open(save(f"{out}/detail/{i}.json", lambda: get(API, eventid=i, format="geojson", includesuperseded="true")), encoding="utf8"))
        except urllib.error.HTTPError as e:
            print("skipped", i, e)
    M = {}
    for i, d in D.items():
        (lon, lat, depth), p = d["geometry"]["coordinates"], d["properties"]
        M[i] = dict(t=p["time"], lat=lat, lon=lon, depth=depth, mag=p["mag"], place=p["place"], net=p["net"], title=p["title"], type=p["type"], withdrawn=withdrawn(d), removed_after_days=removed(d))
        save(f"{out}/history/{i}.csv", lambda: get(API, format="csv", starttime="2005-01-01", endtime="2025-01-01", minmagnitude=2.95, latitude=lat, longitude=lon, maxradiuskm=150, limit=20000))
    json.dump(M, open(f"{out}/mainshocks.json", "w", encoding="utf8"), indent=0)
    y, m = 2023, 10        # before the earliest kept forecast
    while (y, m) < (2027, 1):
        n = (y + m // 12, m % 12 + 1)
        save(f"{out}/catalogue/{date(y, m, 1)}.csv", lambda: get(API, format="csv", starttime=date(y, m, 1), endtime=date(*n, 1), minmagnitude=2.95, orderby="time-asc", limit=20000)); y, m = n
    raw = f"{out}/fc.jsonl"; have = {json.loads(l)["url"] for l in open(raw, encoding="utf8")} if os.path.exists(raw) else set()
    jobs = [(i, *v) for i, d in D.items() for v in forecasts(d) if v[3] not in have]
    def one(j):
        try:
            return json.dumps(dict(event=j[0], code=j[1], status=j[2], update=j[3], url=j[4], fc=json.loads(get(j[4]))), separators=(",", ":"))
        except Exception as e:
            print("skipped", j[4], e)
    with ThreadPoolExecutor(5) as x, open(raw, "a", encoding="utf8") as f:
        for k in range(0, len(jobs), 200):
            for l in x.map(one, jobs[k:k + 200]):
                if l:
                    f.write(l + "\n")
            f.flush()


if __name__ == "__main__":
    main(sys.argv[1])
