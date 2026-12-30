"""Added after the test: further checks. usage: checks.py OUT_JSON"""
import json, sys

import numpy as np

from main import oe, prepare, weights

F, C, first, M, cat, why = prepare("all")
f1 = {(e, r["created"]) for e, r in first.items()}; one = [c for c in C if (c["event"], c["created"]) in f1]
S = lambda X, m, f=lambda c: True: [c for c in X if c["window"] == "month" and c["m"] == m and f(c)]
R = {}
# counts drawn from the published distributions: what forecasts that are exactly right would score
rng = np.random.default_rng(7)
for lab, X in (("first", one), ("all", C)):
    for m in (3.0, 4.0, 5.0):
        s = [c for c in S(X, m) if c["runs"]]; w = weights(s); got = np.empty(len(s))
        for n, c in enumerate(s):
            i, v = np.array(c["runs"]).T
            x = v[np.searchsorted(i, np.floor((rng.random(40) - .01) / .005 + .5).clip(0, 196), "right").clip(1) - 1]     # 197 levels, .01 to .99
            got[n] = ((c["lo"] <= x) & (x <= c["hi"])).mean()
        R[f"honest_inside {lab} {m:.0f}"] = round(float((w * got).sum() / w.sum()), 4)
start = {}
for c in one:
    g = c["group"]; start[g] = min(start.get(g, (9e99, "")), (M[c["event"]]["t"], c["event"]))
lead = {e for _, e in start.values()}; T = 1748736000000
for m in (4.0, 5.0):
    R[f"one_per_group {m:.0f}"] = oe(S(one, m, lambda c: c["event"] in lead), True)
    R[f"before_june_2025 {m:.0f}"] = oe(S(one, m, lambda c: c["created"] < T), True)
    R[f"from_june_2025 {m:.0f}"] = oe(S(one, m, lambda c: c["created"] >= T), True)
    R[f"small_circle {m:.0f}"] = oe(S(one, m, lambda c: c["km"] <= 10.01), True)
    R[f"large_circle {m:.0f}"] = oe(S(one, m, lambda c: c["km"] > 10.01), True)
R["map"] = [[round(M[e]["lon"], 2), round(M[e]["lat"], 2), M[e]["mag"], int(M[e]["withdrawn"])] for e in sorted({r["event"] for r in F})]
R["small_circles"] = sum(r["par"]["regionRadius"] <= 10.01 for r in first.values()); R["firsts"] = len(first)
json.dump(R, open(sys.argv[1], "w", newline="\n"), indent=1)
for k, v in R.items():
    if k != "map": print(k, v)
