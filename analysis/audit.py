"""Score published USGS aftershock forecasts against the catalogue.

usage: audit.py COMPACT_GZ CATALOGUE_GLOB {explore|test|all} OUT_JSON
"""
import gzip, json, math, sys
from collections import Counter, defaultdict
from datetime import datetime, timezone

import numpy as np

from score import Catalogue, boot, clusters, part

WINDOWS, MAGS = ("day", "week", "month"), (3.0, 4.0, 5.0, 6.0, 7.0)
END = datetime(2026, 12, 29, tzinfo=timezone.utc).timestamp() * 1000       # windows must be over by then
PROB_BINS = (0, .001, .01, .03, .1, .3, .6, .9, 1.0001)


def load(path, which, why):
    F = []
    for line in gzip.open(path, "rt", encoding="utf8"):
        r = json.loads(line); p = r["par"]
        if which != "all" and part(r["event"]) != which:
            continue
        if p.get("regionType") != "circle" or not p.get("regionRadius"):
            why["no circular region"] += 1
            continue
        F.append(r)
    return F


def cells(F, cat, withdrawn, why):
    """One row per forecast, window and magnitude."""
    out, per = [], defaultdict(list)
    for r in F:
        per[r["event"]].append(r)
    ev = {}
    for e, v in per.items():
        v.sort(key=lambda r: r["created"])
        p = v[0]["par"]
        ev[e] = {"lat": p["regionCenterLat"], "lon": p["regionCenterLon"], "km": max(r["par"]["regionRadius"] for r in v), "t0": v[0]["created"],
                 "t1": max(min(END, w["end"]) for r in v for k, w in r["w"].items() if k in WINDOWS)}
    group = clusters(ev)
    for e, v in per.items():
        for n, r in enumerate(v):
            p = r["par"]; mc = p.get("Mcat") or 0
            for k in WINDOWS:
                w = r["w"].get(k)
                if not w:
                    why["window missing"] += 1; continue
                if w["end"] > END:
                    why["window not over"] += 1; continue
                if w["start"] < cat.t[0] or w["end"] > cat.t[-1] + 864e5:
                    raise SystemExit(f"the outcome catalogue does not cover {e} {k}")
                if w["start"] < r["created"] - 60e3:
                    why["window starts before the forecast"] += 1; continue
                got = cat.mags(p["regionCenterLat"], p["regionCenterLon"], p["regionRadius"], w["start"], w["end"])
                for m, q, lo, hi, med, runs in w["bins"]:
                    if m < mc:
                        why["below the completeness level"] += 1; continue
                    if q is None or not 0 <= q <= 1.000001:
                        why["impossible probability"] += 1; continue
                    out.append({"event": e, "group": group[e], "n": n, "window": k, "m": m, "p": min(q, 1.), "lo": lo, "hi": hi, "median": med, "count": int((got >= m).sum()), "runs": runs,
                                "withdrawn": e in withdrawn, "model": r["model"], "lag": (w["start"] - v[0]["created"]) / 864e5, "main": p.get("magMain"), "levels": r["levels"], "mc": mc})
    return out


def weighted(C):
    n = Counter(c["event"] for c in C)
    return np.array([1 / n[c["event"]] for c in C])


def ratio(C, B=2000):
    """Observed over expected number of cells with at least one earthquake; every event has weight one."""
    if not C:
        return None
    w, p, y, g = weighted(C), np.array([c["p"] for c in C]), np.array([c["count"] > 0 for c in C], float), [c["group"] for c in C]
    r = boot(g, lambda b: (b * w * y).sum() / (b * w * p).sum() if (b * w * p).sum() else np.nan, B)
    return {"cells": len(C), "events": len({c["event"] for c in C}), "groups": len(set(g)), "expected": round(float((w * p).sum()), 3), "observed": round(float((w * y).sum()), 3), **{k: np.round(v, 4).tolist() for k, v in r.items()}}


def coverage(C, B=2000):
    """Share of counts inside, below and above the published 95% range."""
    C = [c for c in C if c["lo"] is not None and c["hi"] is not None]
    if not C:
        return None
    w, g = weighted(C), [c["group"] for c in C]
    x = {"inside": [c["lo"] <= c["count"] <= c["hi"] for c in C], "above": [c["count"] > c["hi"] for c in C], "below": [c["count"] < c["lo"] for c in C]}
    R = {"cells": len(C), "events": len({c["event"] for c in C}), "groups": len(set(g))}
    for k, v in x.items():
        v = np.array(v, float)
        R[k] = {a: np.round(b, 4).tolist() for a, b in boot(g, lambda b: (b * w * v).sum() / (b * w).sum(), B).items()}
    return R


def reliability(C):
    w, p, y = weighted(C), np.array([c["p"] for c in C]), np.array([c["count"] > 0 for c in C], float)
    R = []
    for a, b in zip(PROB_BINS, PROB_BINS[1:]):
        i = (p >= a) & (p < b)
        if i.any():
            s = [c for c, t in zip(C, i) if t]
            R.append({"from": a, "to": min(b, 1), "cells": int(i.sum()), "events": len({c["event"] for c in s}), "forecast": round(float((w * p)[i].sum() / w[i].sum()), 5), "happened": round(float((w * y)[i].sum() / w[i].sum()), 5)})
    return R


def informative(C):
    """Cells whose range could have been missed on both sides or whose upper end is above zero."""
    return [c for c in C if c["hi"] and c["hi"] > 0]


def analyse(C):
    R = {}
    first = [c for c in C if c["n"] == 0]
    for name, S in (("first", first), ("all", C)):
        R[name] = {}
        for k in WINDOWS:
            for m in MAGS:
                s = [c for c in S if c["window"] == k and c["m"] == m]
                if s:
                    R[name][f"{k} M{m:.0f}"] = {"p": ratio(s), "p_live_only": ratio([c for c in s if not c["withdrawn"]]), "range": coverage(s), "range_open": coverage(informative(s))}
        R[name]["reliability"] = reliability(S)
        R[name]["range_all"] = coverage(S); R[name]["range_open"] = coverage(informative(S))
    return R


if __name__ == "__main__":
    path, cat_glob, which, out = sys.argv[1:5]
    why = Counter(); F = load(path, which, why)
    withdrawn = set(json.load(open(sys.argv[5]))) if len(sys.argv) > 5 else set()
    C = cells(F, Catalogue.read(cat_glob), withdrawn, why)
    R = {"forecasts": len(F), "events": len({r["event"] for r in F}), "excluded": dict(why), "cells": len(C), "models": Counter(r["model"] for r in F), **analyse(C)}
    json.dump(R, open(out, "w", newline="\n", encoding="utf8"), indent=1)
    print(which, R["forecasts"], R["events"], "cells", R["cells"], R["excluded"]); print(dict(R["models"]))
    f = lambda x: "-" if not x else f"{x['est']:.2f} [{x['ci'][0]:.2f},{x['ci'][1]:.2f}]"
    for name in ("first", "all"):
        for k, v in R[name].items():
            if " M" in k:
                a = v["range_open"]
                print(f"{name:5} {k:9} ev {v['p']['events']:3} exp {v['p']['expected']:7.2f} obs {v['p']['observed']:6.2f} O/E {f(v['p'])} live {f(v['p_live_only'])} | range inside {f(v['range']['inside'])} | open {a['cells'] if a else 0}: in {f(a['inside']) if a else '-'} above {f(a['above']) if a else '-'} below {f(a['below']) if a else '-'}")
        print(name, *[(r["from"], r["to"], r["cells"], r["events"], r["forecast"], r["happened"]) for r in R[name]["reliability"]], sep="\n   ")
