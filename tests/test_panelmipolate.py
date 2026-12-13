import pathlib
import warnings
import numpy  as np
import pandas as pd
import pytest
import panelmipolate as pm

# reference results of Stata 19 with mipolate 1.2.0 (Cox) and xtmipolateu
# 2.0.0: mipolate_stata.csv holds the results of every method on 42 groups
# of mipolate_data.csv (z1-z18), panel_stata*.csv, stats_stata*.csv and
# summary/missing/filled_stata*.csv the results of three xtmipolateu calls
# on panel_data.csv

DATA    = pathlib.Path(__file__).parent / "data"
METHODS = ["linear", "linear epolate", "cubic", "cubic epolate", "spline",
           "spline epolate", "pchip", "idw", "idw2(1)", "idw2(3)", "forward",
           "backward", "nearest", "nearest ties(after)",
           "nearest ties(before)", "nearest ties(min)", "nearest ties(max)"]
CALLS   = {1: (["c"],        "spline", True),
           2: (["c", "reg"], "linear", False),
           3: (["reg", "c"], "pchip",  False)}
STATS   = ["N", "mean", "sd", "min", "max", "N_hat", "mean_hat", "sd_hat",
           "min_hat", "max_hat", "filled"]


def _close(a, b, rtol=1e-9):
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float),
                               rtol=rtol, atol=1e-12, equal_nan=True)


def _spec(m):
    w      = m.split()
    method = w[0]
    power  = float(method[5:-1]) if method.startswith("idw2") else None
    ties   = w[1][5:-1] if len(w) > 1 and w[1].startswith("ties") else None
    return ("idw" if power is not None else method, "epolate" in w, power,
            ties)


@pytest.mark.parametrize("k,m", list(enumerate(METHODS, 1)))
def test_mipolate_as_stata(k, m):
    d = pd.read_csv(DATA / "mipolate_data.csv")
    o = pd.read_csv(DATA / "mipolate_stata.csv").set_index("id").loc[d.id]
    if f"z{k}" not in o:                 # cubic epolate fails in Stata
        pytest.skip("Stata's mipolate fails")
    method, epolate, power, ties = _spec(m)
    z = pm.mipolate(d.y, d.x, by=d.g, method=method, epolate=epolate,
                    power=power, ties=ties)
    s = o[f"z{k}"].to_numpy()
    if method == "nearest":              # Stata fills an empty group from
        keep = d.g.to_numpy() != 41      # another group
        z, s = z[keep], s[keep]
    _close(z, s)


def test_groupwise_as_stata():
    d = pd.read_csv(DATA / "mipolate_data.csv")
    o = pd.read_csv(DATA / "mipolate_stata.csv").set_index("id").loc[d.id]
    _close(pm.mipolate(d.w, d.x, by=d.g, method="groupwise"), o.z18)


@pytest.mark.parametrize("k", [1, 2, 3])
def test_panelmipolate_as_xtmipolateu(k):
    ids, method, epolate = CALLS[k]
    d  = pd.read_csv(DATA / "panel_data.csv")
    r  = pm.panelmipolate(d, ["y", "z"], ids + ["t"], method=method,
                          epolate=epolate, generate="h_", flag="f_",
                          on_error="skip")
    o  = pd.read_csv(DATA / f"panel_stata{k}.csv").sort_values("id")
    p  = r.data.sort_values("id")
    vs = ["y"] if k == 3 else ["y", "z"]   # pchip of z fails in Stata
    for v in vs:
        _close(p["h_" + v], o["h_" + v])
        _close(p["f_" + v], o["f_" + v])
    s  = pd.read_csv(DATA / f"stats_stata{k}.csv")
    s  = s[s.variable.isin(vs)].reset_index(drop=True)
    q  = r.stats[r.stats.variable.isin(vs)].reset_index(drop=True)
    for c in STATS:
        _close(q[c], s[c])
    n  = len(vs)
    _close(r.summary.to_numpy()[:n, :5],
           pd.read_csv(DATA / f"summary_stata{k}.csv").to_numpy()[:n, :5],
           rtol=1e-6)                     # shares have 7 digits in the csv
    _close(r.missing.to_numpy()[:, :n],
           pd.read_csv(DATA / f"missing_stata{k}.csv").to_numpy()[:, :n])
    _close(r.filled.to_numpy()[:, :n],
           pd.read_csv(DATA / f"filled_stata{k}.csv").to_numpy()[:, :n])


def test_observed_values_unchanged_and_in_place():
    d = pd.read_csv(DATA / "panel_data.csv")
    r = pm.panelmipolate(d, "y", ["c", "t"], method="pchip")
    o = d.y.notna()
    _close(r.data.y[o], d.y[o])
    assert r.data.y.isna().sum() == r.summary.loc["y", "remaining"]
    assert d.y.isna().sum() == r.summary.loc["y", "missing"]


def test_rows_limit_use_and_change():
    d = pd.read_csv(DATA / "panel_data.csv")
    r = pm.panelmipolate(d, "y", ["c", "t"], rows="t >= 2005")
    early = d.t < 2005
    _close(r.data.y[early], d.y[early])
    assert r.info["rows"] == int((~early).sum())


def test_single_series():
    d = pd.DataFrame({"t": [1, 2, 3, 4, 5, 6, 7],
                      "y": [1, 4, np.nan, 2, 7, np.nan, np.nan]})
    r = pm.panelmipolate(d, "y", "t", method="linear", epolate=True)
    _close(r.data.y, [1, 4, 3, 2, 7, 12, 17])
    assert r.info["N_groups"] == 1
    _close(pm.mipolate(d.y, d.t, method="pchip"), [1, 4, 3, 2, 7, 10, -7])
    _close(pm.mipolate(d.y, d.t, method="spline")[2], 2.625)


def test_errors():
    d = pd.read_csv(DATA / "panel_data.csv")
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "y", ["c", "t"], method="nearest", ties="up")
    assert e.value.code == 198
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "y", ["c", "t"], ties="min")
    assert e.value.code == 198
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "nope", ["c", "t"])
    assert e.value.code == 111
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "reg", ["c", "t"])
    assert e.value.code == 109
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "y", ["c", "t"], generate="")
    assert e.value.code == 110
    d["w"] = d.c.astype(float)
    d.loc[d.index[0], "w"] = 99
    with pytest.raises(pm.PanelMipolateError) as e:
        pm.panelmipolate(d, "w", ["c", "t"], method="groupwise")
    assert e.value.code == 498
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = pm.panelmipolate(d, ["w", "y"], ["c", "t"], method="groupwise",
                             on_error="warn")
    assert len(w) == 2                    # y differs within panels too
    assert (r.summary.rc == 498).all() and (r.summary.filled == 0).all()


def test_dates_as_xtmipolateu_help():
    # the examples of Stata's help file: 282 values missing, 278 filled by
    # linear interpolation (92, 93 and 93 per person), all by spline epolate
    d = pd.read_csv(DATA / "xtline1.csv", parse_dates=["day"])
    r = pm.panelmipolate(d, "calories", ["person", "day"])
    assert r.summary.loc["calories", ["missing", "filled", "remaining"]]    \
            .tolist() == [282, 278, 4]
    assert r.filled.loc[["Tess", "Sam", "Arnold"], "calories"].tolist()    \
           == [92, 93, 93]
    r = pm.panelmipolate(d, "calories", ["person", "day"], method="spline",
                         epolate=True)
    assert r.summary.loc["calories", "filled"] == 282


def test_by_vector_and_readme_examples():
    # by as one vector of scalars or as several vectors; the README examples
    z = pm.mipolate([1, None, 3, 10, None, 30], [1, 2, 3, 1, 2, 3],
                    by=[1, 1, 1, 2, 2, 2])
    assert np.allclose(z, [1, 2, 3, 10, 20, 30])
    z = pm.mipolate([1, None, 3, 10, None, 30], [1, 2, 3, 1, 2, 3],
                    by=[[1, 1, 1, 2, 2, 2], ["a"] * 6])
    assert np.allclose(z, [1, 2, 3, 10, 20, 30])
    z = pm.mipolate([10, None, 20, None, None, 40], [1, 2, 3, 4, 5, 6],
                    method="nearest")
    assert np.allclose(z, [10, 15, 20, 20, 40, 40])
    z = pm.mipolate([10, None, 20, None, 40], [1, 2, 3, 4, 5],
                    method="idw", power=1)
    assert np.allclose(z[[1, 3]], [130 / 7, 190 / 7])
    d = pd.DataFrame({"t": [1, 2, 2, 3, 4], "y": [1, 3, 5, None, 10]})
    assert pm.panelmipolate(d, "y", "t").data.y.tolist() == [1, 3, 5, 7, 10]


def test_composite_panels_with_missing_ids():
    # panels in the order of Stata's egen group(), missing IDs last, for
    # any order of the rows
    d = pd.DataFrame({"p": [1] * 3 + [None] * 3 + [0] * 3,
                      "q": list("BBBAAAAAA"), "t": [1, 2, 3] * 3,
                      "y": [10, None, 30, 40, None, None, 1, 2, 3]})
    for o in (d, d.sort_values(["p", "q", "t"]),
              d.sample(frac=1, random_state=3)):
        r = pm.panelmipolate(o, "y", ["p", "q", "t"])
        assert r.missing.y.tolist() == [0, 1, 2]
        assert r.filled.y.tolist() == [0, 1, 0]
        assert r.stats.N.tolist() == [3, 2, 1]
        assert r.data.y.sort_index().tolist()[1] == 20


def test_date_times_in_milliseconds():
    # date-times are measured in whole milliseconds, as Stata's %tc, so
    # that equal distances stay equal (a tie of nearest gives the mean)
    t = pd.to_datetime(["2026-01-01 00:00", "2026-01-01 01:00",
                        "2026-01-01 02:00"])
    for x in (t, t - t[0]):
        d = pd.DataFrame({"t": x, "y": [10, None, 30]})
        r = pm.panelmipolate(d, "y", "t", method="nearest")
        assert r.data.y.tolist() == [10, 20, 30]


def test_numeric_ids_stored_as_objects():
    # numbers in an object column with None or pd.NA are ordered as
    # numbers, missing last, as in Stata
    d = pd.DataFrame({"a": pd.Series([2, None, 1, 2, None, 1] * 2,
                                     dtype=object),
                      "b": pd.Series([1, 1, pd.NA, 2, 2, pd.NA] * 2,
                                     dtype=object),
                      "t": [1] * 6 + [2] * 6,
                      "y": [1.0] * 6 + [None] * 6})
    r = pm.panelmipolate(d, "y", ["a", "b", "t"])
    assert [tuple(None if pd.isna(v) else v for v in k)
            for k in r.missing.index] == [(1, None), (2, 1), (2, 2),
                                          (None, 1), (None, 2)]


@pytest.mark.parametrize("null", [None, np.nan, pd.NA])
def test_boolean_ids_with_missing_values(null):
    d = pd.DataFrame({"p": pd.Series([null, True, np.bool_(False)] * 3,
                                     dtype=object),
                      "q": "A", "t": [1] * 3 + [2] * 3 + [3] * 3,
                      "y": [2, 10, 1, None, None, 2, None, 30, 3]})
    for o in (d, d.iloc[::-1], d.sample(frac=1, random_state=3)):
        r = pm.panelmipolate(o, "y", ["p", "q", "t"])
        for keys in (r.missing.index, r.filled.index, r.stats.panel):
            assert [None if pd.isna(p) else p for p, q in keys] == [
                False, True, None]
        assert r.missing.y.tolist() == [0, 1, 2]
        assert r.filled.y.tolist() == [0, 1, 0]
        assert r.data.y.sort_index()[4] == 20


def test_mixed_ids_in_text_order():
    ids = [10, 2, "A", "03", "B", "a", "2", 1.0, "1.0"]
    expected = ["03", 1.0, "1.0", 10, 2, "2", "A", "B", "a"]
    d = pd.DataFrame({"p": pd.Series(ids * 2, dtype=object),
                      "t": [1] * len(ids) + [2] * len(ids),
                      "y": list(range(len(ids))) + [None] * len(ids)})
    for o in (d, d.iloc[::-1], d.sample(frac=1, random_state=7)):
        r = pm.panelmipolate(o, "y", ["p", "t"], method="forward")
        for keys in (r.missing.index, r.filled.index, r.stats.panel):
            assert list(keys) == expected
        # A numeric ID and its spelling as text remain distinct panels.
        assert r.data.y.sort_index().tolist() == list(range(len(ids))) * 2
        pd.testing.assert_series_equal(r.data.p, o.p)
