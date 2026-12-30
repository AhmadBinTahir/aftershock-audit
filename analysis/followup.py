"""Analyses added after the test and after review: why forecasts miss. usage: followup.py OUT_JSON"""
import json, math, sys
from collections import Counter

import numpy as np

from audit import END
from main import DAY, gap, inside, km, larger, oe, prepare, ratio_boot, tail, widened
from rivals import background, past

F, C, first, M, cat, why = prepare("all")
group = {c["event"]: c["group"] for c in C}
f1 = {(e, r["created"]) for e, r in first.items()}; one = [c for c in C if (c["event"], c["created"]) in f1]
def kind(e):
    x = M[e]["removed_after_days"]
    return "online" if x is None else "expired" if x >= 700 else "removed"
KIND = {e: kind(e) for e in M}; first = {e: r for e, r in first.items() if e in group}
S = lambda m, f=lambda c: True: [c for c in one if c["window"] == "month" and c["m"] == m and f(c)]
R = {"kinds_all": Counter(KIND[r] for r in {r["event"] for r in F}), "kinds_first": Counter(KIND[e] for e in first)}
R["removed_within"] = {str(d): sum(M[e]["removed_after_days"] < d for e in first if KIND[e] == "removed") for d in (1, 7, 40, 700)}
for k in ("online", "expired", "removed"):
    E = {e: r for e, r in first.items() if KIND[e] == k}
    R[k] = {"4": oe(S(4.0, lambda c: KIND[c["event"]] == k), True), "5": oe(S(5.0, lambda c: KIND[c["event"]] == k), True), "larger": larger(E, cat, group, "month"),
            "wide": {str(m): {str(x): widened(E, cat, group, m, x) for x in (0, 10, 20, 30, 50)} for m in (4.0, 5.0)}}
keep = lambda c: KIND[c["event"]] != "removed"
R["not_removed"] = {str(m): oe(S(m, keep), True) for m in (4.0, 5.0)}
R["removed_gap"] = {str(m): gap(S(m, keep), S(m, lambda c: not keep(c))) for m in (4.0, 5.0)}

# when was a forecast removed, compared with larger earthquakes within 100 km?
T = Counter()
for e, r in first.items():
    if KIND[e] != "removed":
        T[KIND[e]] += 1
        continue
    m = M[e]; gone = m["t"] + m["removed_after_days"] * DAY; T["removed"] += 1
    i = [(t, x) for t, la, lo, x in zip(cat.t, cat.lat, cat.lon, cat.mag) if m["t"] - 365 * DAY < t < m["t"] + 60 * DAY and x > m["mag"] and abs(t - m["t"]) > 1000 and km(m["lat"], m["lon"], la, lo) <= 100]
    before, after = [t for t, _ in i if t < m["t"]], [t for t, _ in i if t > m["t"]]
    T["larger_before_removal"] += any(t < gone for t in after); T["within_a_day_of_it"] += any(0 <= gone - t < DAY for t in after)
    T["itself_after_larger"] += not any(t < gone for t in after) and bool(before); T["neither"] += not any(t < gone for t in after) and not before
R["timing"] = T

# the first circle against the final place and size of the mainshock
R["shift_km"] = {}; d = {e: km(M[e]["lat"], M[e]["lon"], r["par"]["regionCenterLat"], r["par"]["regionCenterLon"]) for e, r in first.items()}
R["shift_km"] = {"events": len(d), "median": round(float(np.median(list(d.values()))), 1), "over_10": sum(x > 10 for x in d.values()), "mainshock_outside": sum(x > first[e]["par"]["regionRadius"] for e, x in d.items())}
def redo(m, part=None, centre=False, size=False, f=lambda e: True):
    import score
    p, y, g = [], [], []
    for c in S(m, lambda c: f(c["event"]) and (part is None or score.part(c["event"]) == part)):
        e = c["event"]; r = first[e]; q, w = r["par"], r["w"]["month"]
        la, lo = (M[e]["lat"], M[e]["lon"]) if centre else (q["regionCenterLat"], q["regionCenterLon"])
        z = min(c["p"], 1 - 1e-9)
        if size:                    # expected number scales with the mainshock's magnitude
            z = 1 - (1 - z) ** (10 ** (q["b"] * (M[e]["mag"] - q["magMain"])))
        p.append(z); y.append(float((cat.mags(la, lo, q["regionRadius"], w["start"], w["end"]) >= m).any())); g.append(c["group"])
    p, y = np.array(p), np.array(y)
    return {"events": len(p), "expected": round(float(p.sum()), 3), "observed": int(y.sum()), **ratio_boot(y, p, np.ones(len(p)), g), "exact_low": tail(p, int(y.sum()))}
R["redo"] = {f"{m:.0f} {pt or 'all'} {n}": redo(m, pt, **k) for m in (4.0, 5.0) for pt in (None, "test") for n, k in (("as published", {}), ("final place", {"centre": True}), ("final size", {"size": True}), ("both", {"centre": True, "size": True}))}
marianas = lambda e: 140 < M[e]["lon"] < 150 and 10 < M[e]["lat"] < 25
R["redo"]["5 without Marianas"] = redo(5.0, f=lambda e: not marianas(e))
R["marianas_recentred"] = redo(5.0, centre=True, f=marianas)
MM = {e: r for e, r in first.items() if marianas(e)}; R["marianas_wide"] = {str(x): widened(MM, cat, group, 5.0, x) for x in (0, 10, 20)}

# is the usual activity of the added ring estimated well? six earlier one-month windows
R["placebo"] = {}
for m, x in ((4.0, 10), (4.0, 20), (5.0, 10), (5.0, 20)):
    ex = ob = 0
    for e, r in first.items():
        q = r["par"]; fl = max(q.get("Mcat") or 4.5, 3.0); la, lo, k = q["regionCenterLat"], q["regionCenterLon"], q["regionRadius"]
        if m < (q.get("Mcat") or 0): continue
        lam = max(0, background(past(f"data/history/{e}.csv", la, lo, k + x, fl), fl, m, 30) - background(past(f"data/history/{e}.csv", la, lo, k, fl), fl, m, 30))
        for j in range(1, 7):
            a = M[e]["t"] - (30 * j + 1) * DAY
            if a < cat.t[0]: continue
            n = (cat.mags(la, lo, k + x, a, a + 30 * DAY) >= m).sum() - (cat.mags(la, lo, k, a, a + 30 * DAY) >= m).sum(); ex += 1 - math.exp(-lam); ob += n > 0
    R["placebo"][f"{m:.0f} +{x}"] = {"expected": round(ex, 1), "observed": int(ob), "ratio": round(float(ob / ex), 2)}
json.dump(R, open(sys.argv[1], "w", newline="\n"), indent=1)
f = lambda v: (v.get("events"), v.get("expected"), v.get("observed"), v["est"], v["ci"], round(v.get("exact_low", -1), 4))
print(R["kinds_all"], R["kinds_first"], R["removed_within"], R["timing"], R["shift_km"], R["placebo"], R["removed_gap"], sep="\n")
for k in ("online", "expired", "removed"): print(k, f(R[k]["4"]), f(R[k]["5"]), f(R[k]["larger"]), "| +20", f(R[k]["wide"]["4.0"]["20"]), f(R[k]["wide"]["5.0"]["20"]))
print("not removed", {m: f(v) for m, v in R["not_removed"].items()})
for k, v in R["redo"].items(): print(k, f(v))
print("marianas", f(R["marianas_recentred"]), {k: f(v) for k, v in R["marianas_wide"].items()})
