# Did the aftershocks come?

A test of the aftershock forecasts that the U.S. Geological Survey (USGS) gave to the public, including those later removed from view.

**Paper:** [did-the-aftershocks-come.pdf](paper/did-the-aftershocks-come.pdf) (preprint, not peer reviewed)

20,582 forecast versions for 457 earthquakes, November 2023 to December 2026, scored against the USGS catalogue.

| First forecasts, one month, inside the forecast circle | Expected | Happened |
|---|---|---|
| Magnitude 4 or more | 85 | 60 |
| of which forecasts not removed early | 59 | 31 |
| of which forecasts removed early | 26 | 29 |

- First forecasts promised more than came. Early errors in the place and size of the mainshock explain part of it.
- Forecasts that were removed early did better than those that stayed. Collecting only what is online gives a biased verdict.
- The forecasts beat the usual activity of a place and a simple 1989 formula.

The first run of the locked test was invalid because our outcome data had a gap. [PROTOCOL.md](PROTOCOL.md) records the error and both corrections, and `results/invalid/` keeps the wrong output. The corrected run is therefore not a clean blind test.

C. Dexter was first to [recover the withdrawn forecasts](https://www.alphaxiv.org/abs/2612.usgs-aftershock-forecast-archive) and to score the first ones for magnitude 5.

## Repeat it

Python 3.10 or newer.

```
pip install -r requirements.txt
python collect/collect.py raw                                   # hours, about 700 MB
mkdir data; cp -r raw/mainshocks.json raw/catalogue raw/history data/
python analysis/compact.py raw/fc.jsonl data/forecasts.jsonl.gz
python analysis/main.py test results/test.json                  # also: explore, all
python analysis/followup.py results/followup.json
python analysis/islands.py results/islands.json
python analysis/checks.py results/checks.json
pytest
```

The release holds the collected data, so the first step can be skipped. USGS removes old forecasts after about two years, so a new collection will differ.

This is not safety advice. After an earthquake, follow the USGS and local authorities. The author is not affiliated with the USGS.

Code: MIT. Data: USGS, public domain.
