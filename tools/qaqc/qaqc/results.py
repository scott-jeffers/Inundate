"""One run's results in a common form: report times in seconds after the simulation start,
and per-variable arrays over (time, element) for nodes and links, in the model's own units."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from . import swmmout
from .inp import Network

SWMM_EPOCH = datetime(1899, 12, 30)


@dataclass
class Results:
    times: np.ndarray  # (T,) seconds after the simulation start
    node_ids: list[str]
    link_ids: list[str]
    node: dict[str, np.ndarray] = field(default_factory=dict)  # var -> (T, N)
    link: dict[str, np.ndarray] = field(default_factory=dict)  # var -> (T, L)

    # ---- storage -------------------------------------------------------------------------
    def save(self, path: str | Path) -> None:
        arrays = {
            "times": self.times,
            "node_ids": np.array(self.node_ids, dtype=str),
            "link_ids": np.array(self.link_ids, dtype=str),
        }
        for k, v in self.node.items():
            arrays[f"node__{k}"] = v.astype(np.float32)
        for k, v in self.link.items():
            arrays[f"link__{k}"] = v.astype(np.float32)
        np.savez_compressed(path, **arrays)

    @classmethod
    def load(cls, path: str | Path) -> "Results":
        z = np.load(path, allow_pickle=False)
        r = cls(z["times"].astype(float), [str(s) for s in z["node_ids"]], [str(s) for s in z["link_ids"]])
        for k in z.files:
            if k.startswith("node__"):
                r.node[k[6:]] = z[k].astype(np.float64)
            elif k.startswith("link__"):
                r.link[k[6:]] = z[k].astype(np.float64)
        return r

    # ---- access --------------------------------------------------------------------------
    def table(self, kind: str) -> dict[str, np.ndarray]:
        return self.node if kind == "node" else self.link

    def ids(self, kind: str) -> list[str]:
        return self.node_ids if kind == "node" else self.link_ids

    def index(self, kind: str) -> dict[str, int]:
        return {k: i for i, k in enumerate(self.ids(kind))}

    def series(self, kind: str, element: str, var: str) -> np.ndarray | None:
        tab = self.table(kind)
        if var not in tab:
            return None
        i = self.index(kind).get(element)
        return None if i is None else tab[var][:, i]

    def at(self, kind: str, var: str, t: float) -> np.ndarray | None:
        """Every element's value at ``t`` seconds, linear in time; NaN outside the run."""
        tab = self.table(kind)
        if var not in tab or len(self.times) == 0:
            return None
        a = tab[var]
        if t < self.times[0] - 1e-6 or t > self.times[-1] + 1e-6:
            return np.full(a.shape[1], np.nan)
        j = int(np.searchsorted(self.times, t))
        if j < len(self.times) and abs(self.times[j] - t) < 1e-6:
            return a[j]
        j = min(max(j, 1), len(self.times) - 1)
        t0, t1 = self.times[j - 1], self.times[j]
        w = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
        return a[j - 1] * (1 - w) + a[j] * w

    def envelope(self, kind: str, var: str, how: str = "max") -> np.ndarray | None:
        tab = self.table(kind)
        if var not in tab:
            return None
        a = tab[var]
        if how == "absmax":
            return np.nanmax(np.abs(a), axis=0)
        if how == "min":
            return np.nanmin(a, axis=0)
        return np.nanmax(a, axis=0)


def from_swmm_out(path: str | Path, start: datetime | None) -> Results:
    """Results from an EPA SWMM 5 or OpenSWMM 6 ``.out`` file. ``start`` is the simulation
    start from the ``.inp``; without it, times count from the first reporting period."""
    o = swmmout.read(path)
    if start is not None:
        t = (o.dates - (start - SWMM_EPOCH) / timedelta(days=1)) * 86400.0
    else:
        t = (o.dates - o.dates[0]) * 86400.0
    # SWMM's report step is whole seconds, but a date stored as a double in days drifts by up
    # to a millisecond (EPA SWMM writes 00:00:30.001); round to the second.
    t = np.round(t)
    return Results(t, o.node_ids, o.link_ids, dict(o.node), dict(o.link))


# Model flow units per m³/s, for results written in SI (EPA SWMM 5's Qcf over its 1/35.31467).
PER_CMS = {"CFS": 35.31467, "GPM": 15850.32, "MGD": 22.82447, "CMS": 1.0, "LPS": 1000.0, "MLD": 86.4}


def from_inundate_csv(path: str | Path, net: Network) -> Results:
    """Results from Inundate's results contract (``t,element_id,element_type,h,Q`` from
    ``inundate run``, or the longer rows of ``inundate couple``), in ``net``'s units. Node head
    is the node's invert from the ``.inp`` plus its depth.

    ``inundate run`` writes an ``.inp``'s results in the file's own units. ``inundate couple``
    always writes SI (metres, m³/s), so a coupled run read against a US ``.inp`` is converted
    to its feet and flow units here."""
    times: list[float] = []
    tindex: dict[float, int] = {}
    nodes: dict[str, int] = {}
    links: dict[str, int] = {}
    hv: list[tuple[int, int, float]] = []
    qv: list[tuple[int, int, float]] = []
    with open(path, newline="") as f:
        rd = csv.reader(f)
        head = next(rd)
        col = {name: i for i, name in enumerate(head)}
        ih, iq = col.get("h"), col.get("Q")
        si = "x" in col  # the longer rows of `inundate couple`, always SI
        for row in rd:
            if len(row) < 3:
                continue
            t = float(row[0])
            ti = tindex.get(t)
            if ti is None:
                ti = tindex[t] = len(times)
                times.append(t)
            kind = row[2]
            if kind == "node" and ih is not None and row[ih] != "":
                ni = nodes.setdefault(row[1], len(nodes))
                hv.append((ti, ni, float(row[ih])))
            elif kind == "link" and iq is not None and row[iq] != "":
                li = links.setdefault(row[1], len(links))
                qv.append((ti, li, float(row[iq])))
    T = len(times)
    depth = np.full((T, len(nodes)), np.nan)
    flow = np.full((T, len(links)), np.nan)
    for ti, ni, v in hv:
        depth[ti, ni] = v
    for ti, li, v in qv:
        flow[ti, li] = v
    if si and net.flow_units != "CMS":
        depth /= 0.3048 if net.us_units else 1.0
        flow *= PER_CMS.get(net.flow_units, 1.0)
    order = np.argsort(times)
    node_ids = list(nodes)
    inv = np.array([net.nodes[n].invert if n in net.nodes else np.nan for n in node_ids])
    r = Results(np.array(times)[order], node_ids, list(links))
    r.node["depth"] = depth[order]
    r.node["head"] = depth[order] + inv[None, :]
    r.link["flow"] = flow[order]
    return r
