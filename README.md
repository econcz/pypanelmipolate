# pypanelmipolate — Interpolate and Extrapolate Missing Values in Time Series and Panels

**pypanelmipolate** fills the missing values of selected variables along the time dimension within every panel of a data set, with the methods of Nicholas J. Cox's Stata command `mipolate` 1.2.0: **linear**, **cubic**, natural cubic **spline**, shape-preserving piecewise cubic Hermite (**pchip**), inverse distance weighting (**idw**), **forward**, **backward**, **nearest** and **groupwise**, with optional linear **extrapolation** of linear, cubic and spline results. The methods are implemented in Python and tested against Stata/MP 19. Observed values are never changed. The completed series replace the variables or are stored in new variables with a prefix; optional 0/1 variables mark the filled values. The result reports how many values were missing and filled — in total and per panel — and the statistics of the original and the completed series per panel.

Version 2.0.2 corresponds to Stata's [`xtmipolateu`](https://github.com/econcz/stata-xtmipolateu) 2.0.2, to the R package [rpanelmipolate](https://github.com/econcz/rpanelmipolate) 2.0.2 and to the Julia package [PanelMipolate.jl](https://github.com/econcz/PanelMipolate.jl) 2.0.2; it complements [pypanelauto](https://github.com/econcz/pypanelauto) (Stata: [`xtarimau`](https://github.com/econcz/stata-xtarimau) and [`xtetsu`](https://github.com/econcz/stata-xtetsu)) and [pypanelrev](https://github.com/econcz/pypanelrev) (Stata: [`xtrevu`](https://github.com/econcz/stata-xtrevu)). Changes between versions are listed in [CHANGELOG.md](https://github.com/econcz/pypanelmipolate/blob/main/CHANGELOG.md).

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [How pypanelmipolate Works](#how-pypanelmipolate-works): [In Plain Terms](#in-plain-terms), [Notation](#notation), [Repeated Times](#repeated-times), [The Methods](#the-methods), [Extrapolation](#extrapolation), [Panels and Rows](#panels-and-rows), [The Results](#the-results)
- [Examples](#examples):
  [1. A Panel with Gaps](#1-a-panel-with-gaps),
  [2. The Methods on One Series](#2-the-methods-on-one-series),
  [3. Spline with Extrapolation, New Variables and Flags](#3-spline-with-extrapolation-new-variables-and-flags),
  [4. Nearest Values and Ties](#4-nearest-values-and-ties),
  [5. Inverse Distance Weights](#5-inverse-distance-weights),
  [6. Carrying Values Forward and Backward](#6-carrying-values-forward-and-backward),
  [7. Constants of a Panel and Failing Variables](#7-constants-of-a-panel-and-failing-variables),
  [8. Statistics of the Original and the Completed Series](#8-statistics-of-the-original-and-the-completed-series),
  [9. A Subset of Rows](#9-a-subset-of-rows),
  [10. Repeated Times](#10-repeated-times),
  [11. Several Panel Dimensions](#11-several-panel-dimensions),
  [12. Arrays and Groups: `mipolate()`](#12-arrays-and-groups-mipolate),
  [13. The Examples of Stata's `xtmipolateu`](#13-the-examples-of-statas-xtmipolateu)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Correspondence with R, Julia and Stata](#correspondence-with-r-julia-and-stata)
- [Limitations](#limitations)
- [What's New in 2.0.2](#whats-new-in-202)
- [What's New in 2.0.1](#whats-new-in-201)
- [Citing](#citing) · [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

```bash
python -m pip install https://github.com/econcz/pypanelmipolate/archive/refs/tags/v2.0.2.zip
```

or, from the conda channel `ilyabolotov`,

```bash
conda install -c ilyabolotov pypanelmipolate=2.0.2
```

The package requires Python ≥ 3.11, NumPy ≥ 2.0 and pandas ≥ 2.2. Run `python -m pytest tests` from the repository root to test the package. The panel examples use a CSV file relative to that directory. If you installed the package alone, download the linked CSV and adjust the path.

## Quick Start

```python
import panelmipolate as pm

pm.mipolate([1, 4, None, 2, 7, None, None], [1, 2, 3, 4, 5, 6, 7],
            method="spline", epolate=True)
# array([ 1.   ,  4.   ,  2.625,  2.   ,  7.   , 12.   , 17.   ])
```

`mipolate()` completes one series (or several groups of it); `panelmipolate()` completes the variables of a data frame panel by panel and reports what it did.

## How pypanelmipolate Works

### In Plain Terms

Economic and statistical series often have gaps: a year without a survey, a country that did not report, a product that was not sold. Many methods need complete series, and the gaps have to be filled from the neighboring values of the same series. `panelmipolate()` does this for every series of a panel at once — every country, firm or person separately — and tells you exactly how many values it filled and how the series changed. It is the Python version of Stata's `xtmipolateu`, which runs Cox's `mipolate` by panel.

### Notation

Within one panel, let x₁ < x₂ < … < xₙ be the distinct times (positions) of the rows used and yᵢ the value at xᵢ. A time is *observed* if yᵢ is not missing and *missing* otherwise. For a missing time x, let (x₋, y₋) be the nearest observed time before x and (x₊, y₊) the nearest observed time after x; x₋₂ and x₊₂ are the second nearest ones.

### Repeated Times

Where several rows of a panel share one time, their nonmissing values are averaged, and the average is the value of that time; all these rows receive the same completed value. This is what `mipolate` does, and it makes panels with duplicate times usable without aggregating them first (see [Example 10](#10-repeated-times)).

### The Methods

A missing time x is filled as follows:

| Method | The value at a missing `x` | Before the first and after the last observed time |
|---|---|---|
| `linear` (default) | y₋ + (x − x₋)(y₊ − y₋)/(x₊ − x₋) | missing |
| `cubic` | the Lagrange cubic through (x₋₂, y₋₂), (x₋, y₋), (x₊, y₊), (x₊₂, y₊₂) | missing |
| `spline` | the natural cubic spline through all observed times (only if a panel has more than one missing time) | missing |
| `pchip` | the piecewise cubic Hermite interpolation through all observed times (at least three) | extrapolated by the end polynomials |
| `idw` | Σ wᵢyᵢ / Σ wᵢ with wᵢ = \|x − xᵢ\|^(−p) over all observed times; p = `power` (default 2) | extrapolated |
| `forward` | y₋ | after the last observed time only |
| `backward` | y₊ | before the first observed time only |
| `nearest` | the value of the nearest observed time; between two equally near, `ties` decides (`after` = y₊, `before` = y₋, `min`, `max`; default their mean) | extrapolated |
| `groupwise` | the only nonmissing value of the panel (an error if there are several) | extrapolated |

**Cubic.** The interpolating cubic is evaluated in Lagrange form; if one of the four points is absent (near the ends of a series), the value stays missing.

**Spline.** The natural cubic spline has second derivatives zero at the first and last observed times; it is computed with the tridiagonal system of Stata's `spline3()` and evaluated only within the observed range. As in `mipolate`, a panel in which only one time is missing is not filled by `spline`.

**Pchip.** The slopes dᵢ at the observed times are the weighted harmonic means of the neighboring secant slopes δᵢ₋₁ and δᵢ when these have the same sign, and zero otherwise (Fritsch and Carlson, 1980; Fritsch and Butland, 1984); the end slopes use the three-point formula with the shape-preserving corrections of Moler (2004). The Hermite polynomial of the interval containing x — the first or the last one beyond the ends — gives the value. The method preserves monotonicity and does not overshoot within the observed range.

**Nearest.** Distances are measured in x; a missing time beyond the ends takes the value of the first or last observed time.

### Extrapolation

With `epolate=True`, linear, cubic and spline results are extrapolated linearly: the values before the first completed time lie on the line through the first two consecutive completed values, those after the last on the line through the last two. The other methods ignore `epolate`, as in Stata: pchip, idw, nearest and groupwise extrapolate by themselves, and forward and backward fill only in their direction.

### Panels and Rows

The `dimensions` name the panel variables followed by the time variable; with one name, the data form a single series. The time variable may be numeric, a date or a duration (dates, date-times and durations are measured in milliseconds, date-times since January 1, 1960, as Stata's `%tc`; daily dates give the same results as Stata's `%td`). Panels are sorted by the panel variables. A missing ID forms a panel of its own and sorts last. The empty string sorts first. Stata represents a missing string by the empty string, so use the same representation when comparing panel order. Categorical IDs follow the category order, so compare them with Stata's numeric codes, not its value labels. Rows with a missing time are neither used nor changed, nor are rows outside `rows`.

In an `object` panel variable, numbers sort numerically and `False` precedes `True`. Missing IDs come last. If the variable contains both numbers and text, the order is by spelling (e.g. `"03"`, `10`, `2`, `"A"`). For sorting, a whole-valued float such as `2.0` is written as `2`, and a Boolean as `0` or `1`. A number and its spelling as text (e.g. `2` and `"2"`) identify separate panels, the number first. The original IDs are retained.

For date-times with a time zone, the local clock readings determine the distances. Two occurrences of the same local time count as one time. To measure elapsed time across a daylight-saving change, convert the time variable to UTC first (`d["t"] = d["t"].dt.tz_convert("UTC")`).

### The Results

For every variable, `panelmipolate()` counts the rows used (`N`), the missing values among them (`missing`), the filled values (`filled`), the values that remain missing (`remaining`), the share filled (`filled / missing`) and the error code (`rc`, 0 if the variable was completed). The same counts per panel are in `missing` and `filled`. The table `stats` gives, per variable and panel, the number of observations, the mean, the standard deviation, the minimum and the maximum of the original series and of the completed one, and the number of filled values — the table that Stata's `export()` option writes.

## Examples

Examples 1, 3, 8, 9 and 11 use Stata's `xtline1` data (calories consumed by three persons on the 365 days of 2002) with every fifth and every fourteenth value removed, as in the help file of Stata's `xtmipolateu`; the file is [tests/data/xtline1.csv](https://github.com/econcz/pypanelmipolate/blob/main/tests/data/xtline1.csv). Each example is self-contained after the lines

```python
import pandas as pd
import panelmipolate as pm

d = pd.read_csv("tests/data/xtline1.csv", parse_dates=["day"])
```

and the output shown was produced by running it with pypanelmipolate 2.0.2.

### 1. A Panel with Gaps

```python
r = pm.panelmipolate(d, "calories", ["person", "day"])
print(r)
print(r.filled)
```

```
PanelMipolateResult: linear on 1 variable(s) in 3 panel(s)
             N  missing  filled  remaining     share  rc
variable
calories  1095      282     278          4  0.985816   0
        calories
person
Arnold        93
Sam           93
Tess          92
```

Four values remain missing: they lie after the last observed day of a person, where linear interpolation has no neighbor.

### 2. The Methods on One Series

```python
x = [1, 2, 3, 4, 5, 6, 7]
y = [1, 4, None, 2, 7, None, None]
t = {m: pm.mipolate(y, x, method=m) for m in
     ["linear", "cubic", "spline", "pchip", "idw", "forward", "backward",
      "nearest"]}
t["spline, epolate"] = pm.mipolate(y, x, method="spline", epolate=True)
print(pd.DataFrame(t, index=x).round(3).T)
```

```
                   1    2      3    4    5      6       7
linear           1.0  4.0  3.000  2.0  7.0    NaN     NaN
cubic            1.0  4.0  2.667  2.0  7.0    NaN     NaN
spline           1.0  4.0  2.625  2.0  7.0    NaN     NaN
pchip            1.0  4.0  3.000  2.0  7.0  10.00  -7.000
idw              1.0  4.0  3.200  2.0  7.0   5.76   5.036
forward          1.0  4.0  4.000  2.0  7.0   7.00   7.000
backward         1.0  4.0  2.000  2.0  7.0    NaN     NaN
nearest          1.0  4.0  3.000  2.0  7.0   7.00   7.000
spline, epolate  1.0  4.0  2.625  2.0  7.0  12.00  17.000
```

At time 3, the nearest values 4 and 2 are equally near, so `nearest` takes their mean. The pchip extrapolation shows why values beyond the ends should be checked: the end polynomial turns down after time 6.

### 3. Spline with Extrapolation, New Variables and Flags

```python
r = pm.panelmipolate(d, "calories", ["person", "day"], method="spline",
                     epolate=True, generate="c_", flag="f_")
print(r.summary)
print(r.data.head(6))
print(r.data.f_calories.value_counts())
```

```
             N  missing  filled  remaining  share  rc
variable
calories  1095      282     282          0    1.0   0
  person        day  calories   c_calories  f_calories
0   Tess 2002-01-01    3700.0  3700.000000           0
1   Tess 2002-01-02    3700.0  3700.000000           0
2   Tess 2002-01-03    3718.0  3718.000000           0
3   Tess 2002-01-04    3702.4  3702.400000           0
4   Tess 2002-01-05       NaN  3676.814652           1
5   Tess 2002-01-06    3655.8  3655.800000           0
f_calories
0    813
1    282
Name: count, dtype: Int64
```

The original variable is kept; `c_calories` holds the completed series and `f_calories` marks the 282 filled values.

### 4. Nearest Values and Ties

```python
x = [1, 2, 3, 4, 5, 6]
y = [10, None, 20, None, None, 40]
t = {"nearest": pm.mipolate(y, x, method="nearest")}
for s in ["after", "before", "min", "max"]:
    t[s] = pm.mipolate(y, x, method="nearest", ties=s)
print(pd.DataFrame(t, index=x).T)
```

```
            1     2     3     4     5     6
nearest  10.0  15.0  20.0  20.0  40.0  40.0
after    10.0  20.0  20.0  20.0  40.0  40.0
before   10.0  10.0  20.0  20.0  40.0  40.0
min      10.0  10.0  20.0  20.0  40.0  40.0
max      10.0  20.0  20.0  20.0  40.0  40.0
```

Only time 2 is a tie (10 and 20 are both one step away); times 4 and 5 have a unique nearest value.

### 5. Inverse Distance Weights

```python
x = [1, 2, 3, 4, 5]
y = [10, None, 20, None, 40]
t = {p: pm.mipolate(y, x, method="idw", power=p) for p in [1, 2, 3]}
print(pd.DataFrame(t, index=x).round(3).T)
```

```
      1       2     3       4     5
1  10.0  18.571  20.0  27.143  40.0
2  10.0  16.316  20.0  28.947  40.0
3  10.0  15.455  20.0  29.636  40.0
```

All observed values contribute; a higher `power` gives the nearest values more weight.

### 6. Carrying Values Forward and Backward

```python
s = pd.DataFrame({"firm": ["A"] * 5 + ["B"] * 5,
                  "year": list(range(2001, 2006)) * 2,
                  "staff": [None, 12, None, None, 15, 30, None, None, 28, None]})
s["forward"] = pm.panelmipolate(s, "staff", ["firm", "year"],
                                method="forward").data.staff
s["backward"] = pm.panelmipolate(s, "staff", ["firm", "year"],
                                 method="backward").data.staff
print(s)
```

```
  firm  year  staff  forward  backward
0    A  2001    NaN      NaN      12.0
1    A  2002   12.0     12.0      12.0
2    A  2003    NaN     12.0      15.0
3    A  2004    NaN     12.0      15.0
4    A  2005   15.0     15.0      15.0
5    B  2001   30.0     30.0      30.0
6    B  2002    NaN     30.0      28.0
7    B  2003    NaN     30.0      28.0
8    B  2004   28.0     28.0      28.0
9    B  2005    NaN     28.0       NaN
```

Values are never carried from one firm to the other.

### 7. Constants of a Panel and Failing Variables

`groupwise` fills a panel with its only nonmissing value. With `on_error="warn"`, a variable that cannot be completed is reported and left as it is:

```python
g = pd.DataFrame({"country": ["CZ"] * 4 + ["SK"] * 4,
                  "year": list(range(2020, 2024)) * 2,
                  "region": [1, None, 1, None, None, 2, None, 2],
                  "eu": [1, 1, None, 1, None, 1, 1, 0]})
r = pm.panelmipolate(g, ["region", "eu"], ["country", "year"],
                     method="groupwise", on_error="warn")
print(r.data)
print(r.summary)
```

```
UserWarning: eu: mipolate failed (different nonmissing values of y within groups)
  country  year  region   eu
0      CZ  2020     1.0  1.0
1      CZ  2021     1.0  1.0
2      CZ  2022     1.0  NaN
3      CZ  2023     1.0  1.0
4      SK  2020     2.0  NaN
5      SK  2021     2.0  1.0
6      SK  2022     2.0  1.0
7      SK  2023     2.0  0.0
          N  missing  filled  remaining  share   rc
variable
region    8        4       4          0    1.0    0
eu        8        2       0          2    0.0  498
```

With the default `on_error="stop"`, the same call raises `PanelMipolateError('eu: different nonmissing values of y within groups (Code: 498)')`.

### 8. Statistics of the Original and the Completed Series

```python
pd.set_option("display.max_columns", None)
r = pm.panelmipolate(d, "calories", ["person", "day"], method="nearest")
print(r.stats.round(1))
```

```
   variable   panel    N    mean     sd     min     max  N_hat  mean_hat  sd_hat  min_hat  max_hat  filled
0  calories  Arnold  271  4097.8  156.6  3943.2  5069.8    365    4099.3   155.6   3943.2   5069.8      94
1  calories     Sam  271  3823.3   76.0  3746.4  4407.6    365    3823.5    74.4   3746.4   4407.6      94
2  calories    Tess  271  3655.9   20.2  3617.6  3728.8    365    3655.9    19.9   3617.6   3728.8      94
```

`r.stats` is the table that Stata's `export()` option writes; save it with `r.stats.to_csv(...)` or `r.stats.to_excel(...)`.

### 9. A Subset of Rows

```python
r = pm.panelmipolate(d, "calories", ["person", "day"],
                     rows="day <= '2002-06-30'")
print(r.summary)
print(r.data.iloc[178:184])
```

```
            N  missing  filled  remaining     share  rc
variable
calories  543      139     137          2  0.985612   0
    person        day  calories
178   Tess 2002-06-28    3660.8
179   Tess 2002-06-29    3650.2
180   Tess 2002-06-30    3639.6
181   Tess 2002-07-01       NaN
182   Tess 2002-07-02    3635.4
183   Tess 2002-07-03    3622.2
```

Only the first half of the year is used and completed; July 1 stays missing. `rows` also accepts a boolean vector.

### 10. Repeated Times

```python
dd = pd.DataFrame({"t": [1, 2, 2, 3, 4], "y": [1, 3, 5, None, 10]})
print(pm.panelmipolate(dd, "y", "t").data)
```

```
   t     y
0  1   1.0
1  2   3.0
2  2   5.0
3  3   7.0
4  4  10.0
```

The two rows at time 2 count as one value, their mean 4, so time 3 lies halfway between 4 and 10. Observed values are kept as they are.

### 11. Several Panel Dimensions

```python
d["half"] = (d.day > "2002-06-30").astype(int)
r = pm.panelmipolate(d, "calories", ["person", "half", "day"],
                     method="pchip")
print(r.missing)
print(r.info)
```

```
             calories
person half
Arnold 0           46
       1           48
Sam    0           47
       1           47
Tess   0           46
       1           48
{'method': 'pchip', 'epolate': False, 'power': None, 'ties': None, 'vars': ['calories'], 'panelvars': ['person', 'half'], 'timevar': 'day', 'N_groups': 6, 'rows': 1095}
```

### 12. Arrays and Groups: `mipolate()`

```python
pm.mipolate([1, None, 3, 10, None, 30], [1, 2, 3, 1, 2, 3],
            by=[1, 1, 1, 2, 2, 2])
# array([ 1.,  2.,  3., 10., 20., 30.])
```

`by` is one vector of group identifiers or a list of several vectors.

### 13. The Examples of Stata's `xtmipolateu`

| Stata | pypanelmipolate |
|---|---|
| `xtset person day` and `xtmipolateu calories` | `pm.panelmipolate(d, "calories", ["person", "day"])` (Example 1) |
| `xtmipolateu calories, i(person) t(day) spline epolate gen(c_) flag(f_)` | `pm.panelmipolate(d, "calories", ["person", "day"], method="spline", epolate=True, generate="c_", flag="f_")` (Example 3) |
| `matrix list r(filled)` | `r.filled` |
| `xtmipolateu calories, i(person) t(day) nearest export(delimited using stats.csv, replace)` | `r = pm.panelmipolate(d, "calories", ["person", "day"], method="nearest")`, `r.stats.to_csv("stats.csv", index=False)` (Example 8) |
| `xtmipolateu calories, i(person half) t(day) pchip` | `pm.panelmipolate(d, "calories", ["person", "half", "day"], method="pchip")` (Example 11) |
| `xtmipolateu calories if day <= td(30jun2002), i(person) t(day)` | `rows="day <= '2002-06-30'"` (Example 9) |
| `mipolate calories day, by(person) gen(c) idw2(3)` | `pm.mipolate(d.calories, (d.day - d.day.min()).dt.days, by=d.person, method="idw", power=3)` |

## User Reference

### Panels: `panelmipolate()`

```python
panelmipolate(data, vars, dimensions, method="linear", epolate=False,
              power=None, ties=None, generate=None, flag=None, rows=None,
              on_error="stop")
```

- `data` : *pandas.DataFrame*<br>The data; it is not changed, a completed copy is returned.
- `vars` : *str or list of str*<br>The numeric variables to complete.
- `dimensions` : *str or list of str*<br>The panel variables followed by the time variable (numeric, dates or durations; dates and durations are measured in milliseconds, as Stata's `%tc`). One name: a single series.
- `method` : *str, default `"linear"`*<br>`"linear"`, `"cubic"`, `"spline"`, `"pchip"`, `"idw"`, `"forward"`, `"backward"`, `"nearest"` or `"groupwise"` (case-insensitive).
- `epolate` : *bool, default `False`*<br>Extrapolate linear, cubic and spline results linearly (ignored by the other methods, as in Stata).
- `power` : *float, optional*<br>The power of `"idw"` (default 2; Stata's `idw2(#)`); must be nonnegative.
- `ties` : *str, optional*<br>`"after"`, `"before"`, `"min"` or `"max"`; only with `"nearest"`.
- `generate` : *str, optional*<br>A prefix: the completed series are stored in new variables and the original variables are kept.
- `flag` : *str, optional*<br>A prefix: new 0/1 variables mark the filled values (missing in the rows that are not used, as in Stata).
- `rows` : *boolean vector or query string, optional*<br>The rows to use, e.g. `"year >= 2000"` (evaluated by `DataFrame.eval()`); a missing value counts as `False`. The other rows are neither used nor changed.
- `on_error` : *str, default `"stop"`*<br>`"stop"` raises an error when a variable cannot be completed, `"warn"` warns and continues, `"skip"` continues silently; the summary records the error code in `rc`.

### Results of `panelmipolate()`

A `PanelMipolateResult`, a dictionary whose keys can also be read as attributes:

- `data` : *pandas.DataFrame*<br>The completed data (variables completed in place, or the new `generate` and `flag` variables added). Integer variables that receive filled values become floats.
- `summary` : *pandas.DataFrame*<br>Per variable `N` (rows used), `missing`, `filled`, `remaining`, `share` (filled / missing; missing if nothing was missing) and `rc` (Stata's `r(summary)`).
- `missing`, `filled` : *pandas.DataFrame*<br>The number of missing and filled values per panel (rows) and variable (columns); the index holds the panel values (Stata's `r(missing)` and `r(filled)`).
- `stats` : *pandas.DataFrame*<br>Per variable and panel: `N`, `mean`, `sd`, `min`, `max` of the original series, `N_hat`, `mean_hat`, `sd_hat`, `min_hat`, `max_hat` of the completed series and `filled`.
- `info` : *dict*<br>`method` (with `epolate`, e.g. `"spline epolate"`), `epolate`, `power`, `ties`, `vars`, `panelvars`, `timevar`, `N_groups` and `rows` (the number of rows used).

### One Series: `mipolate()`

```python
mipolate(y, x, by=None, method="linear", epolate=False, power=None,
         ties=None)
```

- `y` : *array_like*<br>The values, missing as `None` or NaN.
- `x` : *array_like*<br>The times or positions; rows with a missing `x` are not used and get a missing result.
- `by` : *array_like or list of array_like, optional*<br>Group identifiers; every group is completed on its own.
- `method`, `epolate`, `power`, `ties` : as in `panelmipolate()`.

Returns a NumPy array: the value of every row's time (the mean of `y` over rows with the same `x` and group), the interpolated value where it was missing, and missing where `x` is missing or nothing could be computed. `METHODS` lists the method names.

## Warnings and Troubleshooting

### Warnings

| Message | Meaning |
|---|---|
| *v: mipolate failed (…)* | `on_error="warn"`: variable `v` could not be completed; it is left as it is, and `rc` in the summary holds the error code. |

### Errors (*PanelMipolateError*)

`PanelMipolateError` has the attributes `message` and `code`, the code of the corresponding Stata error:

| Code | Cause and remedy |
|---|---|
| 198 | an invalid option: an unknown method, `ties` without `method="nearest"`, an unknown `ties`, a negative `power`, an unknown `on_error`, a variable listed among the `dimensions`, a `rows` vector of the wrong length, `y` and `x` of different lengths. |
| 111 | a variable or dimension is not in the data. |
| 109 | a variable or the time dimension is not numeric (dates and durations are accepted as time). |
| 110 | `generate` or `flag` would create a variable that exists already; choose another prefix. |
| 498 | `"groupwise"` found different nonmissing values within a panel. |
| 2000 | no row has a nonmissing time (within `rows`). |

### Values that Remain Missing

Values remain missing where a method has nothing to work with: at the ends of a series with `linear`, `cubic` or `spline` without `epolate`; before the first observed time with `forward` and after the last with `backward`; in panels without observed values; in panels with fewer than three observed times with `pchip`; within two observed times of the ends with `cubic`; and with `spline` in panels where only one time is missing (as in `mipolate`). The summary reports them as `remaining`.

## Correspondence with R, Julia and Stata

| | Python | R | Julia | Stata |
|---|---|---|---|---|
| Package | pypanelmipolate | rpanelmipolate | PanelMipolate.jl | xtmipolateu (+ mipolate) |
| Main function | `panelmipolate()` | `panelmipolate()` | `panelmipolate()` | `xtmipolateu` |
| One series | `mipolate()` | `mipolate()` | `mipolate()` | `mipolate` |
| Panels and time | `dimensions` | `dimensions` | `dimensions` | `i()`, `t()` or `xtset` |
| New variables, flags | `generate`, `flag` | `generate`, `flag` | `generate`, `flag` | `generate()`, `flag()` |
| Subset | `rows` | `rows` | `rows` | `if`, `in` |
| Errors | `on_error` | `on_error` | `on_error` | `onerror()` |
| Counts | `summary`, `missing`, `filled` | `summary`, `missing`, `filled` | `summary`, `missing`, `filled` | `r(summary)`, `r(missing)`, `r(filled)` |
| Statistics | `stats` | `stats` | `stats` | `export()`, `put()` |

The tests compare values, fill indicators, counts, panel order, and descriptive statistics with Stata/MP 19. For numeric results, the cross-language comparison uses an absolute tolerance of `1e-9 × (1 + |Stata value|)`. A nearest-neighbor decision must agree exactly.

- `panelmipolate()` returns a copy. Stata changes the data in memory unless `generate()` is specified. The ports return tables rather than creating Stata report documents.
- At repeated times, `mipolate()` returns the mean of the observed values at that time. `panelmipolate()` uses the same mean for interpolation but keeps each observed value.
- A panel with no observations stays empty under `nearest` in the reference tests. The Stata wrapper `xtmipolateu` handles complete and single-gap `pchip` panels and single-time `idw` panels. Calling the underlying `mipolate` 1.2.0 directly can fail on these inputs.
- With `cubic epolate`, the ports can compute results where Stata's `mipolate` 1.2.0 returns `r(110)`. Inspect the return code before comparing estimates.
- On one-second grids far from the clock origin, spline extrapolation can lose significant digits. Five tested endpoints differed from Stata by up to about `1.53e-5`. Use offsets from a nearby origin, for example `d["seconds"] = (d["t"] - d["t"].min()).dt.total_seconds()` on a zone-free time axis, then use `seconds` as the time variable. This preserves spacing and reduces cancellation.

## Limitations

- The methods interpolate within series; they do not model the data. Long gaps filled by `spline` or `pchip`, and especially extrapolated values, should be checked.
- Report documents (Stata's `put()`) and graphs are not produced; the statistics are returned as a data frame.
- Pandas' nullable integer and boolean variables are completed as floats.

## What's New in 2.0.2

- `missing`, `filled` and `stats` now list Boolean IDs in the order `False`, `True`, missing, even in an `object` column. A mixture of numbers and text is ordered as text. Previously, the order could depend on the input rows or put all numbers before all strings.
- date-times and durations are measured in whole milliseconds (date-times since January 1, 1960), as Stata's `%tc`, so that equal distances stay equal; before, they were fractional days, and a tie of `method="nearest"` (e.g. hourly 10, missing, 30) could take one neighbor instead of the mean of both. Dates give the same results as before.
- numeric panel IDs stored as objects with `None` or `pd.NA` are ordered as numbers (missing last), as by Stata's `egen group()`; before, `missing`, `filled` and `stats` could list such panels in another order. The completed values were not affected.

## What's New in 2.0.1

- Panels defined by several variables come in the order of Stata's `egen group()` also when an ID is missing (missing values last), whatever the order of the rows; before, the tables of counts and statistics could list such panels in another order (the completed values were right).

## What's New in 2.0.0

The first release:

- `mipolate()`: Cox's `mipolate` 1.2.0 with all its methods and options in Python.
- `panelmipolate()`: Stata's `xtmipolateu` 2.0.0 — completion by panel, new variables, flags, rows, error handling, counts per variable and panel, statistics of the original and completed series.

See [CHANGELOG.md](https://github.com/econcz/pypanelmipolate/blob/main/CHANGELOG.md).

## Citing

Bolotov, I. (2026). *pypanelmipolate: Interpolate and Extrapolate Missing Values in Time Series and Multidimensional Panels*. Python package version 2.0.2. <https://github.com/econcz/pypanelmipolate>

```bibtex
@software{pypanelmipolate,
  author  = {Bolotov, Ilya},
  title   = {pypanelmipolate: Interpolate and Extrapolate Missing Values in Time Series and Multidimensional Panels},
  version = {2.0.2},
  year    = {2026},
  url     = {https://github.com/econcz/pypanelmipolate}
}
```

Please also cite `mipolate`: Cox, N. J. (2015). MIPOLATE: Stata module to interpolate values. Statistical Software Components, Boston College Department of Economics.

## Acknowledgments

The port of Stata's `xtmipolateu` and `mipolate` — code, tests and documentation — was prepared with the assistance of Claude (Anthropic), an AI assistant. OpenAI's ChatGPT assisted with regression testing and documentation for version 2.0.2.

## Bibliography

- Cox, N. J. (2015). MIPOLATE: Stata module to interpolate values. Statistical Software Components, Boston College Department of Economics.
- Fritsch, F. N., & Butland, J. (1984). A method for constructing local monotone piecewise cubic interpolants. *SIAM Journal on Scientific and Statistical Computing*, 5(2), 300–304.
- Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic interpolation. *SIAM Journal on Numerical Analysis*, 17(2), 238–246.
- Moler, C. (2004). *Numerical Computing with MATLAB*. SIAM.
- Shepard, D. (1968). A two-dimensional interpolation function for irregularly-spaced data. *Proceedings of the 1968 ACM National Conference*, 517–524.

## License

MIT © Ilya Bolotov. See [LICENSE](https://github.com/econcz/pypanelmipolate/blob/main/LICENSE).
