"""Analyses added after the test was seen. usage: followup.py OUT_JSON"""
import json, math, sys

import numpy as np

from main import arrays, gap, larger, oe, prepare, ratio_boot, tail, weights, widened
from score import boot

F, C, first, M, cat, why = prepare("all")
group = {c["event"]: c["group"] for c in C}
f1 = {(e, r["created"]) for e, r in first.items()}; one = [c for c in C if (c["event"], c["created"]) in f1]
live = {e: r for e, r in first.items() if not M[e]["withdrawn"]}; gone = {e: r for e, r in first.items() if M[e]["withdrawn"]}
S = lambda X, k, m: [c for c in X if c["window"] == k and c["m"] == m]
R = {}
R["wide_by_status"] = {n: {str(m): {str(x): widened(E, cat, group, m, x) for x in (0, 10, 20, 30, 50)} for m in (4.0, 5.0)} for n, E in (("live", live), ("withdrawn", gone))}
R["larger_by_status"] = {n: larger(E, cat, group, "month") for n, E in (("live", live), ("withdrawn", gone))}
R["status_gap"] = {str(m): gap([c for c in S(one, "month", m) if not c["withdrawn"]], [c for c in S(one, "month", m) if c["withdrawn"]]) for m in (4.0, 5.0)}
# the visible record alone against the full record, resampling the same groups
R["visible_minus_full"] = {str(m): gap([c for c in S(one, "month", m) if not c["withdrawn"]], S(one, "month", m)) for m in (4.0, 5.0)}
# did a larger earthquake follow near a withdrawn event before its forecast was withdrawn?
near = {}
for n, E in (("live", live), ("withdrawn", gone)):
    k = 0
    for e, r in E.items():
        p = r["par"]; k += bool((cat.mags(p["regionCenterLat"], p["regionCenterLon"], 100, M[e]["t"] + 1000, M[e]["t"] + 60 * 864e5) > M[e]["mag"]).any())
    near[n] = {"events": len(E), "larger_within_100km_60d": k}
R["larger_near"] = near
# high chances: with and without the 20 km margin, first forecasts
hi = {}
for lab, X in (("first", one), ("all", C)):
    for a, b in ((.3, .6), (.6, .9), (.9, 1.01)):
        hi[f"{lab} {a}-{min(b, 1)}"] = {n: oe([c for c in X if a <= c["p"] < b and c["m"] in (4.0, 5.0) and f(c)]) for n, f in (("everything", lambda c: True), ("live", lambda c: not c["withdrawn"]), ("withdrawn", lambda c: c["withdrawn"]))}
R["high"] = hi
json.dump(R, open(sys.argv[1], "w", newline="\n"), indent=1)
f = lambda d: d and (d.get("events"), d.get("expected"), d.get("observed"), d["est"], d["ci"])
for n, v in R["wide_by_status"].items():
    for m, z in v.items():
        print(n, m, {x: f(d) for x, d in z.items()})
print({n: f(d) for n, d in R["larger_by_status"].items()}, R["status_gap"], R["visible_minus_full"], near, sep="\n")
for k, v in hi.items():
    print(k, {n: f(d) for n, d in v.items()})
