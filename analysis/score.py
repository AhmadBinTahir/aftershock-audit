"""Shared parts: read the published forecasts, count what happened, score, resample."""
import csv, glob, gzip, hashlib, json, math
from collections import defaultdict
from datetime import datetime, timezone

import numpy as np

R_EARTH = 6371.0


def part(event):
    return "explore" if int(hashlib.sha256(("aftershock-audit:" + event).encode()).hexdigest(), 16) % 10 < 3 else "test"


def ms(iso):
    return datetime.fromisoformat(iso.replace("Z", "+00:00")).timestamp() * 1000


class Catalogue:
    def __init__(self, rows):
        rows = sorted(rows)
        self.t, self.lat, self.lon, self.mag = (np.array([r[i] for r in rows], float) for i in range(4))
        self.id = [r[4] for r in rows]

    @classmethod
    def read(cls, pattern):
        seen = {}
        for f in glob.glob(pattern):
            for r in csv.DictReader(open(f, encoding="utf8")):
                if r["type"] == "earthquake" and r["mag"]:
                    seen[r["id"]] = (ms(r["time"]), float(r["latitude"]), float(r["longitude"]), float(r["mag"]), r["id"])
        return cls(seen.values())

    def mags(self, lat, lon, km, t0, t1):
        """Magnitudes of the earthquakes inside a circle and a time window."""
        i, j = np.searchsorted(self.t, [t0, t1])
        la, lo = np.radians(self.lat[i:j]), np.radians(self.lon[i:j] - lon)
        a = np.sin((la - math.radians(lat)) / 2) ** 2 + np.cos(la) * math.cos(math.radians(lat)) * np.sin(lo / 2) ** 2
        return self.mag[i:j][2 * R_EARTH * np.arcsin(np.sqrt(np.minimum(1, a))) <= km]


def clusters(events, gap_days=30):
    """Join mainshocks whose regions overlap and whose forecasts overlap in time: they share aftershocks."""
    ids, up = sorted(events), {}
    find = lambda x: x if up.setdefault(x, x) == x else find(up[x])
    for n, a in enumerate(ids):
        for b in ids[n + 1:]:
            A, B = events[a], events[b]
            if abs(A["lat"] - B["lat"]) * 111 > A["km"] + B["km"] or A["t0"] > B["t1"] + gap_days * 864e5 or B["t0"] > A["t1"] + gap_days * 864e5:
                continue
            dl = math.radians((A["lon"] - B["lon"] + 180) % 360 - 180)
            p, q = math.radians(A["lat"]), math.radians(B["lat"])
            d = 2 * R_EARTH * math.asin(min(1, math.sqrt(math.sin((p - q) / 2) ** 2 + math.cos(p) * math.cos(q) * math.sin(dl / 2) ** 2)))
            if d <= A["km"] + B["km"]:
                up[find(a)] = find(b)
    return {i: find(i) for i in ids}


def boot(groups, stat, B=2000, seed=1):
    """95% interval of stat(weights) when whole groups are resampled."""
    names = {g: i for i, g in enumerate(sorted(set(groups)))}
    ix, rng = np.array([names[g] for g in groups]), np.random.default_rng(seed)
    out = [stat(np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names))[ix].astype(float)) for _ in range(B)]
    out = [x for x in out if np.isfinite(x)]
    return {"est": float(stat(np.ones(len(ix)))), "ci": [float(x) for x in np.percentile(out, [2.5, 97.5])]}
