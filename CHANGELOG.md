# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/).

## [2.0.3] – 2026-12-13

### Fixed

- `panelmipolate()`: `missing`, `filled` and `stats` list Boolean IDs stored as objects in the order `False`, `True`, missing, regardless of row order. Numeric IDs no longer need conversion to floating point to put missing values last.
- In a panel variable containing both numbers and text, IDs sort by spelling. Numeric `2` and text `"2"` remain separate panels, in that order.

## [2.0.2] – 2026-12-13

### Fixed

- `panelmipolate()`: date-times and durations are measured in whole milliseconds (date-times since 1 January 1960), as Stata's `%tc`, so that equal distances stay equal; before, they were fractional days, and a tie of `method="nearest"` (e.g. hourly 10, missing, 30) could take one neighbor instead of the mean of both. Dates give the same results as before.
- `panelmipolate()`: numeric panel IDs stored as objects with `None` or `pd.NA` are ordered as numbers (missing last), as by Stata's `egen group()`; before, `missing`, `filled` and `stats` could list such panels in another order. The completed values were not affected.

## [2.0.1] – 2026-12-13

### Fixed

- `panelmipolate()`: panels defined by several variables are ordered as by Stata's `egen group()` also when an ID is missing (missing values last), whatever the order of the rows; before, `missing`, `filled` and `stats` could list such panels in another order. The completed values were not affected.

## [2.0.0] – 2026-12-12

The first release: the Python implementation of Stata's `xtmipolateu` 2.0.0 and of Nicholas J. Cox's `mipolate` 1.2.0, which is its core. The preparation of version 2.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `panelmipolate()`: interpolates (and optionally extrapolates) the missing values of several variables along the time dimension within every panel, never changes observed values, and returns the completed data with a summary, the number of missing and filled values per panel, and the statistics of the original and the completed series per panel.
- `mipolate()`: the methods of Stata's `mipolate` — linear, cubic, natural cubic spline, pchip, inverse distance weighting, forward, backward, nearest (with `ties`), groupwise — and linear extrapolation (`epolate`) for linear, cubic and spline results.
- Options `generate` and `flag` (prefixes for completed copies and 0/1 markers of filled values), `rows` (a subset of the observations) and `on_error` (`"stop"`, `"warn"`, `"skip"`).
- Dates and durations as the time dimension (measured in days).
- Tests against reference results of Stata 19 (`mipolate` and `xtmipolateu`).

### Differences from Stata's mipolate

- An empty panel stays empty with `nearest` (Stata fills it from another panel).
- `pchip` also works on panels with none or exactly one missing value (Stata stops with r(3200) or r(3201)).
- `cubic` with `epolate` works (Stata stops with r(110)).
