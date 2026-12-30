"""Added after the test: the Mariana Islands, where no M 5 forecast was met inside the circle. usage: islands.py OUT_JSON"""
import json, sys

import numpy as np

from audit import END
from main import prepare, tail

F, C, first, M, cat, why = prepare("all"); rows = []
for e, r in first.items():
    p, w = r["par"], r["w"].get("month")
    if not (140 < M[e]["lon"] < 150 and 10 < M[e]["lat"] < 25) or not w or w["end"] > END or w["start"] < r["created"] - 60e3 or 5 < (p.get("Mcat") or 0):
        continue
    q = [b[1] for b in w["bins"] if b[0] == 5][0]
    rows.append([q, M[e]["depth"]] + [int((cat.mags(p["regionCenterLat"], p["regionCenterLon"], k, w["start"], w["end"]) >= 5).any()) for k in (10, 20, 30, 50, 100)])
a = np.array(rows, float); s = a[:, 1] < 40
R = {"events": len(a), "expected": round(float(a[:, 0].sum()), 2), "km": [10, 20, 30, 50, 100], "hits": a[:, 2:].sum(0).astype(int).tolist(), "chance_of_none": tail(a[:, 0], 0),
     "shallow_events": int(s.sum()), "shallow_expected": round(float(a[s, 0].sum()), 2), "shallow_hits": a[s, 2:].sum(0).astype(int).tolist()}
json.dump(R, open(sys.argv[1], "w", newline="\n"), indent=1); print(R)
