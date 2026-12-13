import numpy  as np
import pandas as pd
from .errors import PanelMipolateError

# The interpolation methods of Nicholas J. Cox's Stata command mipolate
# (1.2.0), which is the core of Stata's xtmipolateu: a missing value of y is
# computed from the nonmissing values of y in the same group, ordered by x.
# Rows with the same x share one value of y, the mean of its nonmissing
# values. See README.md for differences from the Stata command and for
# numerical limitations when extrapolating on absolute clock scales.

METHODS = ("linear", "cubic", "spline", "pchip", "idw", "forward",
           "backward", "nearest", "groupwise")
TIES    = ("after", "before", "min", "max")


def _check(method, epolate, power, ties):
    """Validate the options of a method; return the method in lower case."""
    if not isinstance(method, str) or method.lower() not in METHODS:
        raise PanelMipolateError(f"method must be one of {', '.join(METHODS)}",
                                 code=198)
    method = method.lower()
    if ties is not None:
        if method != "nearest":
            raise PanelMipolateError("ties may only be used with the nearest "
                                     "method", code=198)
        if ties not in TIES:
            raise PanelMipolateError(f"ties must be one of {', '.join(TIES)}",
                                     code=198)
    if power is not None and (not np.isscalar(power) or not power >= 0):
        raise PanelMipolateError("power must be a number of 0 or more",
                                 code=198)
    return method


def _spline(x, y, u):
    """Natural cubic spline through (x, y) at u; missing outside x."""
    n = len(x)
    z = np.full(len(u), np.nan)
    if n < 2:
        return z
    h = np.diff(x)
    s = np.zeros(n)                          # second derivatives
    if n > 2:
        a = h[:-1] / 6                       # below the diagonal
        b = (h[:-1] + h[1:]) / 3             # the diagonal
        c = h[1:] / 6                        # above the diagonal
        r = np.diff(y[1:]) / h[1:] - np.diff(y[:-1]) / h[:-1]
        for i in range(1, n - 2):            # tridiagonal elimination
            w     = a[i] / b[i - 1]
            b[i] -= w * c[i - 1]
            r[i] -= w * r[i - 1]
        m = np.zeros(n - 2)
        m[-1] = r[-1] / b[-1]
        for i in range(n - 4, -1, -1):
            m[i] = (r[i] - c[i] * m[i + 1]) / b[i]
        s[1:-1] = m
    inside = (u >= x[0]) & (u <= x[-1])
    k = np.clip(np.searchsorted(x, u[inside], side="right") - 1, 0, n - 2)
    t, hk = u[inside] - x[k], h[k]
    z[inside] = (s[k] * (hk - t) ** 3 + s[k + 1] * t ** 3) / (6 * hk)        \
              + (y[k] / hk - s[k] * hk / 6) * (hk - t)                       \
              + (y[k + 1] / hk - s[k + 1] * hk / 6) * t
    return z


def _pchip_end(h1, h2, del1, del2):
    d = ((2 * h1 + h2) * del1 - h1 * del2) / (h1 + h2)
    if np.sign(d) != np.sign(del1):
        d = 0.0
    elif np.sign(del1) != np.sign(del2) and abs(d) > abs(3 * del1):
        d = 3 * del1
    return d


def _pchip(x, y, u):
    """Piecewise cubic Hermite interpolation of mipolate (extrapolates)."""
    n     = len(x)
    h     = np.diff(x)
    delta = np.diff(y) / h
    d     = np.zeros(n)
    for k in range(1, n - 1):
        if np.sign(delta[k - 1]) * np.sign(delta[k]) > 0:
            w1, w2 = 2 * h[k] + h[k - 1], h[k] + 2 * h[k - 1]
            d[k]   = (w1 + w2) / (w1 / delta[k - 1] + w2 / delta[k])
    d[0]  = _pchip_end(h[0], h[1], delta[0], delta[1])
    d[-1] = _pchip_end(h[-1], h[-2], delta[-1], delta[-2])
    c = (3 * delta - 2 * d[:-1] - d[1:]) / h
    b = (d[:-1] - 2 * delta + d[1:]) / h ** 2
    k = np.clip(np.searchsorted(x[1:n - 1], u, side="right"), 0, n - 2)
    s = u - x[k]
    return y[k] + s * (d[k] + s * (c[k] + s * b[k]))


def _carry(v):
    """Carry the last nonmissing value forward."""
    idx = np.where(np.isnan(v), 0, np.arange(len(v)))
    np.maximum.accumulate(idx, out=idx)
    out = v[idx]
    out[np.isnan(v[0]) & (idx == 0)] = np.nan
    return out


def _epolate(x, z):
    """Extend z linearly at both ends from the first and last valid pair."""
    m  = np.diff(z) / np.diff(x)
    ok = np.flatnonzero(~np.isnan(m))
    if not len(ok):
        return z
    obs = np.flatnonzero(~np.isnan(z))
    z   = z.copy()
    i   = ok[0]
    head = np.arange(obs[0])
    z[head] = m[i] * x[head] + (z[i] - m[i] * x[i])
    i   = ok[-1]
    tail = np.arange(obs[-1] + 1, len(z))
    z[tail] = m[i] * x[tail] + (z[i] - m[i] * x[i])
    return z


def _cubic(ux, uy, cnt):
    """Lagrange cubic through two observed rows before and two after."""
    obs = ~np.isnan(uy)
    ox  = np.repeat(ux[obs], cnt[obs])       # observed rows, by x
    oy  = np.repeat(uy[obs], cnt[obs])
    z   = uy.copy()
    for j in np.flatnonzero(~obs):
        lo = np.searchsorted(ox, ux[j])      # rows before: ox[:lo]
        if lo < 2 or len(ox) - lo < 2:
            continue
        xs, ys = ox[[lo - 2, lo - 1, lo, lo + 1]], oy[[lo - 2, lo - 1, lo,
                                                       lo + 1]]
        v = 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            for a in range(4):
                o  = [b for b in range(4) if b != a]
                v += ys[a] * np.prod(ux[j] - xs[o]) / np.prod(xs[a] - xs[o])
        z[j] = v if np.isfinite(v) else np.nan
    return z


def _group(ux, uy, cnt, method, epolate, power, ties):
    """Fill the missing values of one group, given on its distinct x."""
    obs = ~np.isnan(uy)
    mis = ~obs
    z   = uy.copy()
    if not obs.any() or not mis.any():
        if method == "spline" or not obs.any():
            return z
    if method == "linear":
        prev = _carry(np.where(obs, np.arange(len(uy)), np.nan))
        nxt  = _carry(np.where(obs, np.arange(len(uy)), np.nan)[::-1])[::-1]
        j    = mis & ~np.isnan(prev) & ~np.isnan(nxt)
        lo, hi = prev[j].astype(int), nxt[j].astype(int)
        m    = (uy[hi] - uy[lo]) / (ux[hi] - ux[lo])
        z[j] = m * ux[j] + (uy[lo] - m * ux[lo])
    elif method == "cubic":
        z = _cubic(ux, uy, cnt)
    elif method == "nearest":
        idx  = np.arange(len(uy), dtype=float)
        prev = _carry(np.where(obs, idx, np.nan))
        nxt  = _carry(np.where(obs, idx, np.nan)[::-1])[::-1]
        for j in np.flatnonzero(mis):
            p, q = prev[j], nxt[j]
            if np.isnan(p) and np.isnan(q):
                continue
            if np.isnan(p) or np.isnan(q):
                z[j] = uy[int(q if np.isnan(p) else p)]
                continue
            p, q   = int(p), int(q)
            dp, dq = ux[j] - ux[p], ux[q] - ux[j]
            if dq < dp:
                z[j] = uy[q]
            elif dp < dq:
                z[j] = uy[p]
            elif ties == "after":
                z[j] = uy[q]
            elif ties == "before":
                z[j] = uy[p]
            elif ties == "min":
                z[j] = min(uy[p], uy[q])
            elif ties == "max":
                z[j] = max(uy[p], uy[q])
            else:
                z[j] = (uy[p] + uy[q]) / 2
    elif method == "forward":
        z = _carry(uy)
    elif method == "backward":
        z = _carry(uy[::-1])[::-1]
    elif method == "groupwise":
        v = np.unique(uy[obs])
        if len(v) > 1:
            raise PanelMipolateError("different nonmissing values of y "
                                     "within groups", code=498)
        z[mis] = v[0]
    elif method == "spline":
        if mis.sum() > 1:                    # as mipolate: two or more
            z[mis] = _spline(ux[obs], uy[obs], ux[mis])
    elif method == "pchip":
        if obs.sum() > 2:
            z[mis] = _pchip(ux[obs], uy[obs], ux[mis])
    elif method == "idw":
        p = 2.0 if power is None else float(power)
        with np.errstate(divide="ignore", invalid="ignore"):
            w = np.abs(ux[mis][:, None] - ux[obs][None, :]) ** -p
            z[mis] = (w * uy[obs]).sum(axis=1) / w.sum(axis=1)
    if epolate and method in ("linear", "cubic", "spline"):
        z = _epolate(ux, z)
    return z


def mipolate(y, x, by=None, method="linear", epolate=False, power=None,
             ties=None):
    """
    Interpolate and extrapolate missing values like Stata's mipolate.

    Parameters
    ----------
    y : array_like
        The values, with missing values as NaN.

    x : array_like
        Numeric positions (e.g. time); rows with a missing x are not used and
        get a missing result.

    by : array_like or list of array_like, optional
        Group identifiers; every group is interpolated on its own.

    method : str, default "linear"
        One of "linear", "cubic", "spline", "pchip", "idw", "forward",
        "backward", "nearest" and "groupwise".

    epolate : bool, default False
        Extrapolate linearly at both ends (linear, cubic and spline only).

    power : float, optional
        The power of the inverse distance weights of "idw" (default 2).

    ties : str, optional
        With "nearest": "after", "before", "min" or "max" (default: the
        mean of the two nearest values).

    Returns
    -------
    numpy.ndarray
        The nonmissing values of y (the mean of y for rows with the same x)
        and the interpolated values.

    Examples
    --------
    >>> from panelmipolate import mipolate
    >>> mipolate([1, 3, None, 8], [1, 1, 2, 3]).tolist()
    [2.0, 2.0, 5.0, 8.0]
    >>> mipolate([10, None, 30], [1, 2, 3], method="nearest",
    ...          ties="after").tolist()
    [10.0, 30.0, 30.0]
    """
    method = _check(method, epolate, power, ties)
    y = np.asarray(pd.to_numeric(pd.Series(np.asarray(y, dtype=object)),
                                 errors="coerce"), dtype=float)
    x = np.asarray(pd.to_numeric(pd.Series(np.asarray(x, dtype=object)),
                                 errors="coerce"), dtype=float)
    if len(x) != len(y):
        raise PanelMipolateError("y and x must have the same length",
                                 code=198)
    if by is None:
        g = np.zeros(len(y), dtype=np.int64)
    else:
        keys = by if isinstance(by, (list, tuple)) and len(by)               \
                    and not np.isscalar(by[0]) and by[0] is not None         \
                    else [by]                     # one key or several keys
        g = pd.MultiIndex.from_arrays([np.asarray(k) for k in keys])          \
              .factorize()[0] if len(keys) > 1                               \
              else pd.factorize(np.asarray(keys[0]), use_na_sentinel=False)[0]
    use = ~np.isnan(x)
    if not use.any():
        raise PanelMipolateError("no observations", code=2000)
    z = np.full(len(y), np.nan)
    for k in np.unique(g[use]):
        rows = np.flatnonzero(use & (g == k))
        ux, inv, cnt = np.unique(x[rows], return_inverse=True,
                                 return_counts=True)
        yv  = y[rows]
        ok  = ~np.isnan(yv)
        s   = np.bincount(inv, weights=np.where(ok, yv, 0), minlength=len(ux))
        c   = np.bincount(inv, weights=ok, minlength=len(ux))
        with np.errstate(invalid="ignore", divide="ignore"):
            uy = np.where(c > 0, s / c, np.nan)
        z[rows] = _group(ux, uy, cnt, method, epolate, power, ties)[inv]
    return z
