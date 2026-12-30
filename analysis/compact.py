"""Reduce the raw forecast files to the numbers needed. usage: compact.py FC_JSONL OUT_JSONL_GZ"""
import gzip, json, sys

LABEL = {"1 Day": "day", "1 Week": "week", "1 Month": "month", "1 Year": "year"}
seen, n = set(), 0
with open(sys.argv[1], encoding="utf8") as f, gzip.open(sys.argv[2], "wt", encoding="utf8") as g:
    for line in f:
        r = json.loads(line); d = r["fc"]; key = (r["event"], d["creationTime"])
        if key in seen:
            continue
        seen.add(key); n += 1
        m = d["model"]; p = m["parameters"]; levels = d["fractileProbabilities"]
        w = {}
        for x in d["forecast"]:
            bins = []
            for b in x["bins"]:
                v, runs = b.get("fractileValues") or [], []      # counts at each level, as [first level index, value]
                for i, c in enumerate(v):
                    if not runs or runs[-1][1] != c:
                        runs.append([i, c])
                bins.append([b["magnitude"], b["probability"], b["p95minimum"], b["p95maximum"], b["median"], runs])
            w[LABEL.get(x["label"], x["label"])] = {"start": x["timeStart"], "end": x["timeEnd"], "bins": bins, "above": (x.get("aboveMainshockMag") or {}).get("probability"), "above_mag": (x.get("aboveMainshockMag") or {}).get("magnitude")}
        json.dump({"event": r["event"], "code": r["code"], "update": r["update"], "created": d["creationTime"], "model": m["name"], "par": p, "levels": len(levels), "template": d.get("template"), "text": bool(d.get("injectableText")), "advisory": d.get("advisoryTimeFrame"), "w": w}, g, separators=(",", ":")); g.write("\n")
print("forecasts", n)
