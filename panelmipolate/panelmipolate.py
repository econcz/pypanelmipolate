import warnings
import numpy  as np
import pandas as pd
from .errors   import PanelMipolateError
from .mipolate import mipolate, _check

# panelmipolate() is the Python version of Stata's xtmipolateu (2.0.2) and of
# panelmipolate() of the R package rpanelmipolate and the Julia package
# PanelMipolate.jl: the missing values of every variable are interpolated
# (and optionally extrapolated) along the time dimension within every panel
# with the methods of Stata's mipolate, observed values are never changed,
# and the result reports how many values were missing and filled.


class PanelMipolateResult(dict):
    """
    The result of panelmipolate(): a dictionary whose keys can also be read
    as attributes.

    Keys
    ----
    data : pandas.DataFrame
        The data with the completed variables.
    summary : pandas.DataFrame
        One row per variable: N, missing, filled, remaining, share, rc.
    missing, filled : pandas.DataFrame
        The number of missing and of filled values per panel and variable.
    stats : pandas.DataFrame
        Per variable and panel: N, mean, sd, min and max of the original and
        of the completed series, and the number of filled values.
    info : dict
        method, options, variables, panel and time dimensions, N_groups.
    """
    __getattr__ = dict.get

    def __repr__(self):
        i = self["info"]
        s = self["summary"]
        return (f"PanelMipolateResult: {i['method']} on {len(s)} "
                f"variable(s) in {i['N_groups']} panel(s)\n"
                f"{s.to_string()}")


def _rows(data, rows):
    if rows is None:
        return np.ones(len(data), dtype=bool)
    if isinstance(rows, str):
        rows = data.eval(rows)
    r = pd.Series(rows).astype("boolean").fillna(False).to_numpy(dtype=bool) \
        if not isinstance(rows, np.ndarray) or rows.dtype != bool            \
        else rows
    if len(r) != len(data):
        raise PanelMipolateError("'rows' must be None, a boolean vector with "
                                 "one value per row or a query string",
                                 code=198)
    return r


def panelmipolate(data, vars, dimensions, method="linear", epolate=False,
                  power=None, ties=None, generate=None, flag=None, rows=None,
                  on_error="stop"):
    """
    Interpolate and extrapolate missing values in panel data like Stata's
    xtmipolateu.

    Parameters
    ----------
    data : pandas.DataFrame
        The data (left unchanged; a completed copy is returned).

    vars : str or list of str
        The numeric variables to complete.

    dimensions : str or list of str
        The panel dimensions followed by the time dimension (the last
        name); with one name the data form a single time series. Missing
        IDs sort last. Mixed numbers and text sort by their spelling;
        a number and its spelling as text remain distinct IDs. Categorical
        IDs follow the category order. Date-times use local clock readings
        in milliseconds; convert to UTC first to measure elapsed time.

    method, epolate, power, ties
        The method and options of mipolate(): "linear" (default),
        "cubic", "spline", "pchip", "idw", "forward", "backward",
        "nearest" or "groupwise"; epolate extrapolates linear, cubic and
        spline results linearly; power is the power of "idw"; ties decides
        between two equally near values with "nearest".

    generate : str, optional
        A prefix: the completed series are stored in new variables
        (prefix + name) and the original variables are kept.

    flag : str, optional
        A prefix: new 0/1 variables mark the filled values (missing in the
        rows that are not used, as in Stata).

    rows : array_like of bool or str, optional
        The rows to use (a boolean vector or a query string); the other
        rows are neither used nor changed.

    on_error : {"stop", "warn", "skip"}, default "stop"
        What happens when a variable cannot be interpolated (e.g.
        "groupwise" with different values in a panel): raise an error,
        warn and continue, or continue silently.

    Returns
    -------
    PanelMipolateResult

    Notes
    -----
    Observations at the same time supply their mean for interpolation.
    Only missing values are filled. Neither excluded rows nor rows with
    missing times supply values or receive estimates.

    Examples
    --------
    >>> import pandas as pd
    >>> from panelmipolate import panelmipolate
    >>> d = pd.DataFrame({"id": [1, 1, 1], "t": [1, 2, 3],
    ...                   "y": [10, None, 30]})
    >>> r = panelmipolate(d, "y", ["id", "t"], method="nearest",
    ...                   generate="c_", flag="f_")
    >>> r.data.c_y.tolist()
    [10.0, 20.0, 30.0]
    >>> r.data.f_y.tolist()
    [0, 1, 0]
    >>> r.summary.filled.tolist()
    [1]
    """
    if not isinstance(data, pd.DataFrame):
        raise PanelMipolateError("data must be a pandas DataFrame", code=198)
    vars = [vars] if isinstance(vars, str) else list(vars)
    dims = [dimensions] if isinstance(dimensions, str) else list(dimensions)
    if not vars or not dims:
        raise PanelMipolateError("vars and dimensions are required", code=198)
    miss = [v for v in vars + dims if v not in data.columns]
    if miss:
        raise PanelMipolateError(f"variable {miss[0]} not found", code=111)
    t, ids = dims[-1], dims[:-1]
    if set(vars) & set(dims) or len(set(dims)) < len(dims):
        raise PanelMipolateError("a variable may not be a dimension, and the "
                                 "dimensions must differ", code=198)
    if on_error not in ("stop", "warn", "skip"):
        raise PanelMipolateError("on_error must be 'stop', 'warn' or 'skip'",
                                 code=198)
    method = _check(method, epolate, power, ties)
    for v in vars + [t]:
        if v == t and _istime(data[v]):
            continue
        if not pd.api.types.is_numeric_dtype(data[v])                         \
           or pd.api.types.is_bool_dtype(data[v]):
            raise PanelMipolateError(f"{v} must be numeric", code=109)
    out  = data.copy()
    for pre in (generate, flag):
        if pre is not None:
            taken = [pre + v for v in vars if pre + v in out.columns]
            if taken:
                raise PanelMipolateError(f"variable {taken[0]} already "
                                         "defined", code=110)
    use  = _rows(data, rows) & data[t].notna().to_numpy()
    if not use.any():
        raise PanelMipolateError("no observations", code=2000)
    if ids:                                 # codes per ID, missing last
        g = np.column_stack([_id_codes(data[c]) for c in ids])
        g = np.unique(g, axis=0, return_inverse=True)[1].ravel()
    else:
        g = np.zeros(len(data), dtype=np.int64)
    panels = np.unique(g[use])
    label  = method + (" epolate" if epolate and method in
                       ("linear", "cubic", "spline") else "")
    if ids:
        first = pd.Series(np.arange(len(data)))[use].groupby(g[use]).first()
        index = pd.MultiIndex.from_frame(data[ids].iloc[first.to_numpy()])    \
                if len(ids) > 1 else pd.Index(data[ids[0]]                    \
                .iloc[first.to_numpy()].to_numpy(), name=ids[0])
    else:
        index = pd.Index([1], name="panel")
    summ, nmis, nfil, stats = [], {}, {}, []
    x = _time(data[t])
    for v in vars:
        y  = data[v].to_numpy(dtype=float, na_value=np.nan)
        rc = 0
        try:
            yi = np.where(use, y, np.nan)
            z  = mipolate(yi, np.where(use, x, np.nan), by=g, method=method,
                          epolate=epolate, power=power, ties=ties)
        except PanelMipolateError as e:
            if on_error == "stop":
                raise PanelMipolateError(f"{v}: {e.message}", code=e.code)
            rc = e.code if isinstance(e.code, int) else 498
            if on_error == "warn":
                warnings.warn(f"{v}: mipolate failed ({e.message})")
            z  = np.full(len(y), np.nan)
        m0 = use & np.isnan(y)
        f0 = m0 & ~np.isnan(z)
        c  = np.where(f0, z, y)
        name = v if generate is None else generate + v
        out[name] = c if generate is not None or                              \
                         not pd.api.types.is_integer_dtype(data[v])           \
                    else pd.array(np.where(np.isnan(c), None, c),
                                  dtype="Float64")
        if flag is not None:
            out[flag + v] = pd.array(np.where(use, f0.astype(np.int8), 0),  \
                                     dtype="Int8")
            out.loc[~use, flag + v] = pd.NA      # missing outside the rows
        n0, n1 = int(m0.sum()), int(f0.sum())
        summ.append([int(use.sum()), n0, n1, n0 - n1,
                     n1 / n0 if n0 else np.nan, rc])
        nmis[v] = [int((m0 & (g == k)).sum()) for k in panels]
        nfil[v] = [int((f0 & (g == k)).sum()) for k in panels]
        for k, p in zip(panels, index):
            s  = use & (g == k)
            yo, yc = y[s], c[s]
            stats.append([v, p, *_st(yo), *_st(yc), int(f0[s].sum())])
    summary = pd.DataFrame(summ, index=pd.Index(vars, name="variable"),
                           columns=["N", "missing", "filled", "remaining",
                                    "share", "rc"])
    cols = ["variable", "panel", "N", "mean", "sd", "min", "max", "N_hat",
            "mean_hat", "sd_hat", "min_hat", "max_hat", "filled"]
    info = {"method": label, "epolate": bool(epolate), "power": power,
            "ties": ties, "vars": vars, "panelvars": ids, "timevar": t,
            "N_groups": len(panels), "rows": int(use.sum())}
    return PanelMipolateResult(
        data=out, summary=summary,
        missing=pd.DataFrame(nmis, index=index),
        filled=pd.DataFrame(nfil, index=index),
        stats=pd.DataFrame(stats, columns=cols), info=info)


def _istime(s):
    return pd.api.types.is_datetime64_any_dtype(s)                            \
           or pd.api.types.is_timedelta64_dtype(s)


def _text_key(v):
    # Break ties in favor of the number, without pooling 2 and "2".
    if isinstance(v, (bool, np.bool_)) or (
            isinstance(v, (float, np.floating)) and v.is_integer()):
        v = int(v)
    return str(v), isinstance(v, str)


def _id_codes(s):
    # Keep missing values out of the sort, even for object-backed IDs.
    mixed = (s.dtype == object and pd.api.types.infer_dtype(s) in
             ("mixed", "mixed-integer") and any(isinstance(v, str) for v in s))
    codes, levels = pd.factorize(s, sort=not mixed)
    n = len(levels)
    codes[codes == -1] = n
    if mixed:
        # Stata stores a column of numbers and text as strings. Sort only
        # the distinct labels; the last rank is reserved for missing IDs.
        order = sorted(range(n), key=lambda i: _text_key(levels[i]))
        rank = np.arange(n + 1)
        rank[order] = np.arange(n)
        codes = rank[codes]
    return codes


def _time(s):
    # date-times and durations are measured in whole milliseconds, as
    # Stata's %tc values (date-times since 1 January 1960), so that equal
    # distances are exactly equal
    if not _istime(s):
        return s.to_numpy(dtype=float, na_value=np.nan)
    v = s.dt.tz_localize(None) if getattr(s.dt, "tz", None) is not None       \
        else s
    n = v.isna().to_numpy()
    x = v.to_numpy().astype("datetime64[ns]" if                               \
        pd.api.types.is_datetime64_any_dtype(s) else "timedelta64[ns]")       \
        .view(np.int64) // 1_000_000
    if pd.api.types.is_datetime64_any_dtype(s):
        x = x + 315_619_200_000             # 1970 -> 1960, as %tc
    return np.where(n, np.nan, x)


def _st(a):
    a = a[~np.isnan(a)]
    if not len(a):
        return [0, np.nan, np.nan, np.nan, np.nan]
    return [len(a), a.mean(), a.std(ddof=1) if len(a) > 1 else np.nan,
            a.min(), a.max()]
