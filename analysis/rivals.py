"""Two simple rivals for the published probabilities.

background: earthquakes in the same circle, 2005 to September 2023, as a steady rate.
formula:    background plus the generic aftershock formula of Reasenberg and Jones with their California values,
            using only the mainshock's magnitude and time. Nothing is fitted to the sequence.
"""
import csv, functools, math

import numpy as np

from score import R_EARTH, boot, ms

A, B, P, C = -1.67, .91, 1.08, .05
YEARS = 18.75            # January 2005 to September 2023: ends before the first scored forecast


@functools.lru_cache(maxsize=None)
def _history(path):
    rows = [(float(r["latitude"]), float(r["longitude"]), float(r["mag"])) for r in csv.DictReader(open(path, encoding="utf8")) if r["type"] == "earthquake" and r["mag"] and r["time"] < "2023-10"]
    return np.array(rows, float).reshape(-1, 3)


def past(path, lat, lon, km, floor):
    """Yearly rate of M >= floor in the circle; half an event is added so that a quiet place is not impossible."""
    h = _history(str(path)); a, b, d = np.radians(h[:, 0]), math.radians(lat), np.radians(h[:, 1] - lon)
    x = np.sin((a - b) / 2) ** 2 + np.cos(a) * math.cos(b) * np.sin(d / 2) ** 2
    n = int(((2 * R_EARTH * np.arcsin(np.sqrt(np.minimum(1, x))) <= km) & (h[:, 2] >= floor)).sum())
    return (n + .5) / YEARS


def background(rate, floor, m, days):
    return rate * 10 ** (floor - m) * days / 365.25


def formula(main, m, t1, t2):
    """Expected aftershocks of M >= m between t1 and t2 days after the mainshock."""
    F = lambda t: (t + C) ** (1 - P) / (1 - P)
    return 10 ** (A + B * (main - m)) * (F(max(0, t2)) - F(max(0, t1)))


def logscore(p, y, eps=1e-7):
    p = np.clip(p, eps, 1 - eps)
    return np.where(y, np.log(p), np.log1p(-p))


def compare(p, q, y, w, groups, B=2000):
    """Mean gain in log score (in bits per cell) of p over q, and both Brier scores."""
    p, q, y, w = (np.asarray(x, float) for x in (p, q, y, w))
    d = (logscore(p, y > 0) - logscore(q, y > 0)) / math.log(2)
    g = boot(groups, lambda b: (b * w * d).sum() / (b * w).sum(), B)
    br = boot(groups, lambda b: (b * w * ((q - y) ** 2 - (p - y) ** 2)).sum() / (b * w).sum(), B)
    return {"cells": len(y), "gain_bits": g, "brier_better_by": br, "brier": float((w * (p - y) ** 2).sum() / w.sum()), "brier_rival": float((w * (q - y) ** 2).sum() / w.sum())}
