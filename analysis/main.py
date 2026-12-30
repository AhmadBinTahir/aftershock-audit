"""The locked analysis. usage: main.py {explore|test|all} OUT_JSON   (reads data/)"""
import functools, gzip, json, math, sys
from collections import Counter

import numpy as np

import audit
from audit import END, MAGS, WINDOWS, cells, load
from rivals import background, formula, logscore, past
from score import R_EARTH, Catalogue

DAY = 864e5


@functools.lru_cache(maxsize=12)
def draws(n, B, seed):
    return np.random.default_rng(seed).multinomial(n, np.full(n, 1 / n), B).astype(np.float32)


def ratio_boot(num, den, w, groups, B=4000, seed=1, level=95):
    """sum(w num)/sum(w den), interval from resampling whole groups."""
    names = {g: i for i, g in enumerate(sorted(set(groups)))}; ix = np.array([names[g] for g in groups]); n = len(names)
    a, b = np.bincount(ix, np.asarray(w) * num, n), np.bincount(ix, np.asarray(w) * den, n)
    k = draws(n, B, seed)
    with np.errstate(all="ignore"):
        x = (k @ a) / (k @ b)
    x = x[np.isfinite(x)]; t = (100 - level) / 2
    return {"est": round(float(a.sum() / b.sum()), 4), "ci": [round(float(v), 4) for v in np.percentile(x, [t, 100 - t])]}


def tail(p, k):
    """Chance of k or fewer successes when the published probabilities are right (Poisson-binomial)."""
    d = np.array([1.0])
    for q in p:
        d = np.convolve(d, [1 - q, q])
    return float(d[:k + 1].sum())


def weights(C):
    n = Counter(c["event"] for c in C)
    return np.array([1 / n[c["event"]] for c in C])


def arrays(C):
    return np.array([c["p"] for c in C]), np.array([c["count"] > 0 for c in C], float), weights(C), [c["group"] for c in C]


def oe(C, exact=False):
    if not C:
        return None
    p, y, w, g = arrays(C)
    R = {"cells": len(C), "events": len({c["event"] for c in C}), "groups": len(set(g)), "expected": round(float((w * p).sum()), 3), "observed": round(float((w * y).sum()), 3), **ratio_boot(y, p, w, g)}
    if exact:                      # only when every event gives one cell
        R["exact_low"] = tail(p, int(y.sum()))
    return R


def inside(C):
    C = [c for c in C if c["lo"] is not None and c["hi"] is not None]
    if not C:
        return None
    w, g, one = weights(C), [c["group"] for c in C], np.ones(len(C)); R = {"cells": len(C), "events": len({c["event"] for c in C})}
    for k, f in (("inside", lambda c: c["lo"] <= c["count"] <= c["hi"]), ("above", lambda c: c["count"] > c["hi"]), ("below", lambda c: c["count"] < c["lo"])):
        R[k] = ratio_boot(np.array([f(c) for c in C], float), one, w, g)
    return R


def gain(C, rival):
    p, y, w, g = arrays(C); q = np.array([c[rival] for c in C]); one = np.ones(len(C))
    return {"cells": len(C), "events": len({c["event"] for c in C}), "bits": ratio_boot((logscore(p, y > 0) - logscore(q, y > 0)) / math.log(2), one, w, g),
            "brier": round(float((w * (p - y) ** 2).sum() / w.sum()), 5), "brier_rival": round(float((w * (q - y) ** 2).sum() / w.sum()), 5), "brier_gain": ratio_boot((q - y) ** 2 - (p - y) ** 2, one, w, g)}


def gap(A, B_, B=4000):
    """O/E of A minus O/E of B_, resampling the same groups in both."""
    names = {g: i for i, g in enumerate(sorted({c["group"] for c in A + B_}))}; n = len(names); S = []
    for C in (A, B_):
        p, y, w, g = arrays(C); ix = [names[x] for x in g]; S += [np.bincount(ix, w * y, n), np.bincount(ix, w * p, n)]
    k = draws(n, B, 1)
    with np.errstate(all="ignore"):
        x = (k @ S[0]) / (k @ S[1]) - (k @ S[2]) / (k @ S[3])
    x = x[np.isfinite(x)]
    return {"est": round(float(S[0].sum() / S[1].sum() - S[2].sum() / S[3].sum()), 4), "ci": [round(float(v), 4) for v in np.percentile(x, [2.5, 97.5])]}


def km(la1, lo1, la2, lo2):
    a, b, d = math.radians(la1), math.radians(la2), math.radians(lo1 - lo2)
    return 2 * R_EARTH * math.asin(min(1, math.sqrt(math.sin((a - b) / 2) ** 2 + math.cos(a) * math.cos(b) * math.sin(d / 2) ** 2)))


def prepare(which):
    why = Counter(); F = []; M = json.load(open("data/mainshocks.json", encoding="utf8"))
    for r in load("data/forecasts.jsonl.gz", which, why):
        m, p = M[r["event"]], r["par"]; d = km(m["lat"], m["lon"], p["regionCenterLat"], p["regionCenterLon"])
        if r["created"] < m["t"] or (d > 200 and d > p["regionRadius"]):       # filed under the wrong earthquake
            why["forecasts of another earthquake"] += 1; continue
        F.append(r)
    cat = Catalogue.read("data/catalogue/*.csv"); W = {e for e, m in M.items() if m["withdrawn"]}
    C = cells(F, cat, W, why); order = {}
    for r in sorted(F, key=lambda r: (r["event"], r["created"])):
        order.setdefault(r["event"], []).append(r)
    rate, first = {}, {}
    for c in C:
        r = order[c["event"]][c["n"]]; p, w, t0 = r["par"], r["w"][c["window"]], M[c["event"]]["t"]
        a, b = (w["start"] - t0) / DAY, (w["end"] - t0) / DAY; fl = max(p.get("Mcat") or 4.5, 3.0)
        key = (c["event"], p["regionCenterLat"], p["regionCenterLon"], p["regionRadius"], fl)
        if key not in rate:
            rate[key] = past(f"data/history/{c['event']}.csv", p["regionCenterLat"], p["regionCenterLon"], p["regionRadius"], fl)
        lam = background(rate[key], fl, c["m"], b - a)
        c.update(age=a, issued=(r["created"] - t0) / DAY, km=p["regionRadius"], bg=1 - math.exp(-lam), rule=1 - math.exp(-lam - formula(p["magMain"], c["m"], a, b)), created=r["created"])
    for e, v in order.items():
        if (v[0]["created"] - M[e]["t"]) / DAY < 1:
            first[e] = v[0]
    return F, C, first, M, cat, why


def widened(first, cat, group, m, extra, window="month", magshift=0.0):
    """First forecasts scored in a circle `extra` km wider, with the usual activity of the added ring put into the forecast."""
    p, y, g = [], [], []
    for e, r in first.items():
        w, q = r["w"].get(window), r["par"]
        if not w or w["end"] > END or w["start"] < r["created"] - 60e3 or m < (q.get("Mcat") or 0) or e not in group:
            continue
        d, fl, la, lo, R = (w["end"] - w["start"]) / DAY, max(q.get("Mcat") or 4.5, 3.0), q["regionCenterLat"], q["regionCenterLon"], q["regionRadius"]
        ring = 0
        if extra:
            ring = max(0, background(past(f"data/history/{e}.csv", la, lo, R + extra, fl), fl, m, d) - background(past(f"data/history/{e}.csv", la, lo, R, fl), fl, m, d))
        z = [b[1] for b in w["bins"] if b[0] == m][0]
        p.append(1 - (1 - min(1, z)) * math.exp(-ring)); y.append(float((cat.mags(la, lo, R + extra, w["start"], w["end"]) >= m - magshift).any())); g.append(group[e])
    p, y = np.array(p), np.array(y)
    return {"events": len(p), "expected": round(float(p.sum()), 3), "observed": int(y.sum()), **ratio_boot(y, p, np.ones(len(p)), g), "exact_low": tail(p, int(y.sum()))}


def larger(first, cat, group, window):
    p, y, g, who = [], [], [], []
    for e, r in first.items():
        w, q = r["w"].get(window), r["par"]
        if not w or w["end"] > END or w["start"] < r["created"] - 60e3 or w["above"] is None or e not in group:
            continue
        hit = bool((cat.mags(q["regionCenterLat"], q["regionCenterLon"], q["regionRadius"], w["start"], w["end"]) >= w["above_mag"]).any())
        p.append(w["above"]); y.append(float(hit)); g.append(group[e]); who += [e] if hit else []
    return {"events": len(p), "expected": round(float(sum(p)), 3), "observed": int(sum(y)), "which": who, **ratio_boot(np.array(y), np.array(p), np.ones(len(p)), g), "exact_low": tail(p, int(sum(y)))}


def run(which):
    F, C, first, M, cat, why = prepare(which)
    group = {c["event"]: c["group"] for c in C}
    f1 = {(e, r["created"]) for e, r in first.items()}
    one = [c for c in C if (c["event"], c["created"]) in f1]
    S = lambda X, k=None, m=None, f=lambda c: True: [c for c in X if (k is None or c["window"] == k) and (m is None or c["m"] == m) and f(c)]
    R = {"part": which, "forecasts": len(F), "events": len({r["event"] for r in F}), "withdrawn": sum(M[e]["withdrawn"] for e in {r["event"] for r in F}), "first_day_events": len(first), "excluded": dict(why), "cells": len(C), "models": dict(Counter(r["model"] for r in F))}
    H = R["H"] = {}
    H["H1"] = oe(S(one, "month", 4.0), True); H["H2"] = oe(S(one, "month", 5.0), True)
    H["H3"] = widened(first, cat, group, 4.0, 20)
    H["H4"] = {"early": oe(S(C, "week", 4.0, lambda c: c["issued"] < 1)), "late": oe(S(C, "week", 4.0, lambda c: c["issued"] >= 14)), "gap": gap(S(C, "week", 4.0, lambda c: c["issued"] < 1), S(C, "week", 4.0, lambda c: c["issued"] >= 14))}
    H["H5"] = oe([c for c in C if c["p"] >= .3 and c["m"] in (4.0, 5.0)])
    H["H6"] = inside(S(C, "month", 4.0)); H["H7"] = gain(S(one, "month", 4.0), "rule"); H["H8"] = gain(S(C, "month", 4.0), "bg"); H["H9"] = larger(first, cat, group, "month")
    H["H10"] = {"live": oe(S(one, "month", 4.0, lambda c: not c["withdrawn"])), "withdrawn": oe(S(one, "month", 4.0, lambda c: c["withdrawn"])), "live5": oe(S(one, "month", 5.0, lambda c: not c["withdrawn"])), "withdrawn5": oe(S(one, "month", 5.0, lambda c: c["withdrawn"]))}
    R["grid"] = {n: {f"{k} {m:.0f}": {"oe": oe(S(X, k, m)), "range": inside(S(X, k, m)), "range_open": inside(S(X, k, m, lambda c: (c["hi"] or 0) > 0))} for k in WINDOWS for m in MAGS} for n, X in (("first", one), ("all", C))}
    R["reliability"] = {n: audit.reliability([c for c in X if c["m"] in (4.0, 5.0)]) for n, X in (("first", one), ("all", C))}
    ages = (0, 1 / 24, .25, 1, 3, 7, 14, 30, 90, 400)
    R["age"] = {f"{m:.0f}": [{"from": a, "to": b, **(oe(S(C, "week", m, lambda c: a <= c["issued"] < b)) or {})} for a, b in zip(ages, ages[1:])] for m in (4.0, 5.0)}
    R["wider"] = {f"{m:.0f}": {str(x): widened(first, cat, group, m, x) for x in (0, 5, 10, 20, 30, 50)} for m in (4.0, 5.0)}
    R["magnitude_shift"] = {f"{m:.0f}": {str(x): widened(first, cat, group, m, 0, magshift=x) for x in (0, .1, .2, .3)} for m in (4.0, 5.0)}
    R["larger"] = {k: larger(first, cat, group, k) for k in WINDOWS}
    R["rivals"] = {f"{n} {k} {m:.0f}": {"bg": gain(s, "bg"), "rule": gain(s, "rule")} for n, X in (("first", one), ("all", C)) for k in WINDOWS for m in (4.0, 5.0) if (s := S(X, k, m))}
    R["model"] = {x: {f"{m:.0f}": oe(S(C, "week", m, lambda c: x in c["model"])) for m in (4.0, 5.0)} for x in ("(Generic)", "(Bayesian Combination)", "(Sequence Specific)", "Epidemic")}
    def place(e):
        la, lo = M[e]["lat"], M[e]["lon"]
        return "Alaska" if la > 50 or (la > 48 and abs(lo) > 160) else "Marianas" if 100 < lo < 160 else "Pacific coast offshore" if lo < -124.6 and la > 38 else "Lower 48" if -125 < lo < -66 and la > 24 else "Other"
    R["place"] = {x: {f"{m:.0f}": oe(S(one, "month", m, lambda c: place(c["event"]) == x)) for m in (4.0, 5.0)} for x in ("Alaska", "Marianas", "Pacific coast offshore", "Lower 48", "Other")}
    R["size"] = {n: {f"{m:.0f}": oe(S(one, "month", m, lambda c: a <= M[c["event"]]["mag"] < b)) for m in (4.0, 5.0)} for n, a, b in (("below 5", 0, 5), ("5 to 5.9", 5, 6), ("6 and up", 6, 11))}
    R["radius_km"] = [round(float(x), 1) for x in np.percentile([r["par"]["regionRadius"] for r in first.values()], [0, 25, 50, 75, 100])]
    return R


if __name__ == "__main__":
    R = run(sys.argv[1]); json.dump(R, open(sys.argv[2], "w", newline="\n", encoding="utf8"), indent=1)
    print({k: R[k] for k in ("part", "forecasts", "events", "withdrawn", "first_day_events", "cells", "radius_km")})
    for k, v in R["H"].items():
        print(k, json.dumps(v))
