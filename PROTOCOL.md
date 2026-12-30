# Protocol, fixed before the test part was scored

30 December 2026. Retrospective evaluation of prospectively issued forecasts.

## Question
Did the aftershock forecasts that the U.S. Geological Survey (USGS) gave to the public match what then happened?

## Data
- Every readable version of every `oaf` product in ComCat, collected 29 to 30 December 2026, including those later withdrawn. Withdrawn events are found with `includedeleted=true` and their versions read with `includesuperseded=true`.
- Outcomes: the ComCat catalogue, M 2.95 and up, June 2025 to December 2026, downloaded 29 December 2026.
- Past activity: ComCat 2005 to 2024 within 150 km of each mainshock.

## Split
SHA-256 of `aftershock-audit:` plus the event id, modulo 10. Values 0 to 2 are the exploration part (133 events, 132 usable). The rest is the test part. Everything below was chosen on the exploration part.

## What was already known about the test part
- No forecast of the test part was scored by us before this file was committed.
- C. Dexter (alphaXiv, 25 December 2026) scored the first readable version for M 5 and up in one month on 285 events, many of which are in our test part, and reported 23.29 expected and 15 observed, with 18.31 and 6 for live and 4.98 and 9 for withdrawn events. A count of larger earthquakes was also given. H2, H9 and H10 are therefore not blind.

## Scoring
- A cell is one forecast, one window (day, week, month) and one magnitude (M and up).
- Outcome: earthquakes in the circle written in the forecast file, from the start to the end of the window.
- Left out: windows not over by 29 December 2026, windows starting more than one minute before the forecast was made, magnitudes below the completeness level in the file, files without a circle. The year window is not scored.
- Each event has weight one, however many versions it has. Intervals (95%) resample groups of events whose circles overlap within 30 days.
- "First forecast": the earliest kept version, only if made less than one day after the mainshock.
- With one cell per event we also give the exact chance of so few hits if the published probabilities were right.

## Predictions
"Ratio" is events that happened divided by events expected.

| | Statement | Supported if |
|---|---|---|
| H1 | First forecasts, M 4+, month: ratio below 1 | interval below 1 and exact chance at most 0.025 |
| H2 | The same for M 5+ | the same |
| H3 | H1 holds when the circle is 20 km wider and the usual activity of the added ring is put into the forecast | the same |
| H4 | M 4+, week: the ratio is lower for forecasts made in the first day than after day 14 | interval of the difference below 0 |
| H5 | All versions, M 4+ and M 5+, chance of 30% or more: ratio below 1 | interval below 1 |
| H6 | All versions, M 4+, month: the 95% range holds the count at least 95% of the time | lower end at least 0.95 |
| H7 | First forecasts, M 4+, month, beat the simple 1989 formula in log score | interval above 0 |
| H8 | All versions, M 4+, month, against the steady past rate of the same circle | no prediction, reported either way |
| H9 | First forecasts, month: chance of an earthquake as large as the mainshock or larger: ratio below 1 | interval below 1 and exact chance at most 0.025 |
| H10 | Live and withdrawn events differ in ratio (first forecasts, month) | no prediction, reported either way |

"Leaning" means the estimate is on the predicted side but the rule is not met. Drawing counts from the published distributions shows that perfectly honest forecasts would hold the count in the 95% range 99.3% of the time for M 4+ (counts are whole numbers), so H6 is a low bar and is reported next to that figure.

## Checks on the exploration part
- Counts made by our code equal those written by USGS in the same files in 231 of 246 comparisons.
- Results: `results/explore.json`.

The test part is scored once with `analysis/main.py` as committed here. Any later analysis is labelled as such.
