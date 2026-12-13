"""Element-by-element comparison of two runs of the same model.

Run B is interpolated linearly in time onto run A's report times, over the span both cover,
so engines with different report times can be compared. For each element common to both:

- ``peak_a``, ``peak_b``: the largest value (for flow, the largest magnitude, with its sign);
- ``d_peak``: ``peak_b - peak_a``; ``d_peak_pct``: that as a percentage of ``|peak_a|``;
- ``t_peak_a``, ``d_t_peak``: when A peaks, and how much later B does (s);
- ``max_abs_diff``: the largest ``|B - A|`` at any common time; ``rmse``;
- ``nse``: Nash-Sutcliffe efficiency of B against A (1 is identical; NaN where A is flat).
"""

from __future__ import annotations

import math

import numpy as np

from .results import Results


def resample(r: Results, kind: str, var: str, times: np.ndarray) -> np.ndarray | None:
    """``r``'s values of ``var`` at ``times`` (T', N), NaN outside ``r``'s span."""
    tab = r.table(kind)
    if var not in tab:
        return None
    a = tab[var]
    out = np.full((len(times), a.shape[1]), np.nan)
    if len(r.times) == 0:
        return out
    inside = (times >= r.times[0] - 1e-6) & (times <= r.times[-1] + 1e-6)
    tt = times[inside]
    j = np.clip(np.searchsorted(r.times, tt), 1, max(len(r.times) - 1, 1))
    if len(r.times) == 1:
        out[inside] = a[0]
        return out
    t0, t1 = r.times[j - 1], r.times[j]
    w = np.where(t1 > t0, (tt - t0) / np.where(t1 > t0, t1 - t0, 1), 0.0)
    out[inside] = a[j - 1] * (1 - w[:, None]) + a[j] * w[:, None]
    return out


def _peak(x: np.ndarray, t: np.ndarray, signed: bool) -> tuple[float, float]:
    ok = ~np.isnan(x)
    if not ok.any():
        return math.nan, math.nan
    xs, ts = x[ok], t[ok]
    i = int(np.argmax(np.abs(xs))) if signed else int(np.argmax(xs))
    return float(xs[i]), float(ts[i])


def _num(v: float) -> float | None:
    return None if v is None or not math.isfinite(v) else float(v)


def compare(a: Results, b: Results, kind: str, var: str) -> dict:
    """Per-element metrics of B against A, and a summary over all elements."""
    if var not in a.table(kind) or var not in b.table(kind):
        return {"rows": [], "summary": {}, "missing": True}
    ia, ib = a.index(kind), b.index(kind)
    common = [e for e in a.ids(kind) if e in ib]
    av = a.table(kind)[var]
    bv = resample(b, kind, var, a.times)
    signed = kind == "link"
    rows = []
    for e in common:
        x = av[:, ia[e]]
        y = bv[:, ib[e]]
        both = ~np.isnan(x) & ~np.isnan(y)
        if not both.any():
            continue
        xb, yb, tb = x[both], y[both], a.times[both]
        pa, tpa = _peak(xb, tb, signed)
        pb, tpb = _peak(yb, tb, signed)
        d = yb - xb
        rmse = float(np.sqrt(np.mean(d * d)))
        var_a = float(np.sum((xb - xb.mean()) ** 2))
        nse = 1.0 - float(np.sum(d * d)) / var_a if var_a > 1e-12 else math.nan
        rows.append(
            {
                "id": e,
                "peak_a": _num(pa),
                "peak_b": _num(pb),
                "d_peak": _num(pb - pa),
                "d_peak_pct": _num(100.0 * (pb - pa) / abs(pa)) if abs(pa) > 1e-9 else None,
                "t_peak_a": _num(tpa),
                "d_t_peak": _num(tpb - tpa),
                "max_abs_diff": _num(float(np.max(np.abs(d)))),
                "rmse": _num(rmse),
                "nse": _num(nse),
            }
        )
    mad = [r["max_abs_diff"] for r in rows if r["max_abs_diff"] is not None]
    nses = [r["nse"] for r in rows if r["nse"] is not None]
    summary = {
        "elements_a": len(a.ids(kind)),
        "elements_b": len(b.ids(kind)),
        "common": len(rows),
        "only_a": [e for e in a.ids(kind) if e not in ib][:50],
        "only_b": [e for e in b.ids(kind) if e not in ia][:50],
        "max_abs_diff": max(mad) if mad else None,
        "mean_abs_diff_of_peaks": _num(float(np.mean([abs(r["d_peak"]) for r in rows if r["d_peak"] is not None])))
        if rows
        else None,
        "median_nse": _num(float(np.median(nses))) if nses else None,
        "worst_nse": min(nses) if nses else None,
    }
    return {"rows": rows, "summary": summary, "missing": False}
