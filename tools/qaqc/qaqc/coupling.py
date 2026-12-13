"""Read an Inundate coupled model (Benchmark1D2D ``coupling.json``) for the map: its drainage
network, its manholes, and its Cartesian surface.

The network is the file's ``network_inp`` (an EPA SWMM ``.inp``, relative to the coupling
file) or its inline ``network``. Inline networks have no map coordinates, so a node takes its
manhole's position where it has one. Positions in the coupling file are in the surface's own
frame (metres); a model's map transform (``origin_x``, ``origin_y``, ``metres_per_unit``)
moves them into the ``.inp``'s map units, as for a model converted by
``scripts/openswmm2d.py`` (``x_map = x / 0.3048 + lidar_x0``).
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from . import inp
from .inp import Link, Network, Node


@dataclass
class Coupling:
    path: Path
    raw: dict
    network: Network
    cell_size: float
    extent: tuple[float, float, float, float]  # x0, y0, x1, y1 in the surface frame
    manholes: list[dict]


def is_coupling(path: str | Path) -> bool:
    return Path(path).suffix.lower() == ".json"


def parse(path: str | Path, origin_x: float = 0.0, origin_y: float = 0.0, metres_per_unit: float = 1.0) -> Coupling:
    p = Path(path)
    raw = json.loads(p.read_text())
    if "surface" not in raw:
        raise ValueError(f"{p}: not a coupling file (no 'surface')")
    sf = raw["surface"]
    to_map = lambda x, y: (x / metres_per_unit + origin_x, y / metres_per_unit + origin_y)  # noqa: E731
    manholes = raw.get("manholes", [])
    if raw.get("network_inp"):
        net = inp.parse(p.parent / raw["network_inp"])
    else:
        nw = raw.get("network") or {}
        nodes: dict[str, Node] = {}
        for j in nw.get("junctions", []):
            nodes[j["id"]] = Node(j["id"], "junction", float(j["invert"]), j.get("max_depth"))
        for o in nw.get("outfalls", []):
            nodes[o["id"]] = Node(o["id"], "outfall", float(o["invert"]))
        for s in nw.get("storages", []):
            nodes[s["id"]] = Node(s["id"], "storage", float(s.get("invert", 0.0)), s.get("max_depth"))
        links: dict[str, Link] = {}
        for c in nw.get("conduits", []):
            lk = Link(c["id"], "conduit", c["from"], c["to"], float(c["length"]))
            lk.in_offset, lk.out_offset = str(c.get("in_offset", 0.0)), str(c.get("out_offset", 0.0))
            lk.shape, lk.geom1 = "CIRCULAR", float(c["D"])
            links[c["id"]] = lk
        units = (nw.get("units") or "SI").upper()
        net = Network(raw.get("title", p.stem), {"FLOW_UNITS": "CMS" if units == "SI" else "CFS"}, nodes, links, {})
        for m in manholes:
            if m["id"] in net.nodes and net.nodes[m["id"]].x is None:
                net.nodes[m["id"]].x, net.nodes[m["id"]].y = to_map(m["x"], m["y"])
    x0, y0 = to_map(sf["x0"], sf["y0"])
    x1, y1 = to_map(sf["x1"], sf["y1"])
    return Coupling(p, raw, net, float(sf["cell_size"]), (x0, y0, x1, y1), manholes)
