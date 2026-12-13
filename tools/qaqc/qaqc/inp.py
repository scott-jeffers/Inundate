"""Read the parts of an EPA SWMM 5 ``.inp`` file the dashboard draws: nodes, links, their
levels and shapes, the map coordinates, and the options that set units and the clock."""

from __future__ import annotations

import re
import shlex
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

NODE_SECTIONS = {"JUNCTIONS": "junction", "OUTFALLS": "outfall", "STORAGE": "storage", "DIVIDERS": "divider"}
LINK_SECTIONS = {
    "CONDUITS": "conduit",
    "PUMPS": "pump",
    "ORIFICES": "orifice",
    "WEIRS": "weir",
    "OUTLETS": "outlet",
}
US_UNITS = {"CFS", "GPM", "MGD"}


@dataclass
class Node:
    id: str
    kind: str
    invert: float
    max_depth: float | None = None  # rim is invert + max_depth; None for outfalls
    x: float | None = None
    y: float | None = None


@dataclass
class Link:
    id: str
    kind: str
    from_node: str
    to_node: str
    length: float | None = None
    in_offset: str | None = None  # as written: a number or "*"
    out_offset: str | None = None
    shape: str | None = None
    geom1: float | None = None  # full height
    vertices: list[tuple[float, float]] = field(default_factory=list)


@dataclass
class Network:
    title: str
    options: dict[str, str]
    nodes: dict[str, Node]
    links: dict[str, Link]
    polygons: dict[str, list[tuple[float, float]]]
    mesh_file: str | None = None  # OpenSWMM's [2D_MESH_FILE], if any
    crs: str | None = None  # "EPSG:nnnn" from OpenSWMM's CRS option or SOURCE_CRS header

    has_2d: bool = False  # OpenSWMM [2D_*] sections
    options_2d: dict[str, str] = field(default_factory=dict)  # OpenSWMM [2D_OPTIONS]

    @property
    def flow_units(self) -> str:
        return self.options.get("FLOW_UNITS", "CFS").upper()

    @property
    def us_units(self) -> bool:
        return self.flow_units in US_UNITS

    @property
    def length_unit(self) -> str:
        return "ft" if self.us_units else "m"

    @property
    def offsets_are_elevations(self) -> bool:
        return self.options.get("LINK_OFFSETS", "DEPTH").upper() == "ELEVATION"

    def start(self) -> datetime | None:
        return _datetime(self.options.get("START_DATE"), self.options.get("START_TIME", "00:00:00"))

    def link_inverts(self, link: Link) -> tuple[float, float]:
        """The invert levels at a link's two ends, from its offsets (SWMM's LINK_OFFSETS rule)."""
        ends = []
        for node_id, off in ((link.from_node, link.in_offset), (link.to_node, link.out_offset)):
            base = self.nodes[node_id].invert if node_id in self.nodes else 0.0
            if off is None or off == "*":
                ends.append(base)
                continue
            try:
                v = float(off)
            except ValueError:
                ends.append(base)
                continue
            ends.append(max(v, base) if self.offsets_are_elevations else base + v)
        return ends[0], ends[1]

    def to_json(self) -> dict:
        """The network as the browser draws it, with each link's inverts and crown."""
        links = []
        for lk in self.links.values():
            if lk.from_node not in self.nodes or lk.to_node not in self.nodes:
                continue
            up, dn = self.link_inverts(lk)
            links.append(
                {
                    "id": lk.id,
                    "kind": lk.kind,
                    "from": lk.from_node,
                    "to": lk.to_node,
                    "length": lk.length,
                    "shape": lk.shape,
                    "height": lk.geom1,
                    "inv_up": up,
                    "inv_dn": dn,
                    "vertices": lk.vertices,
                }
            )
        return {
            "title": self.title,
            "flow_units": self.flow_units,
            "length_unit": self.length_unit,
            "mesh_file": self.mesh_file,
            "has_2d": self.has_2d,
            "start": self.start().isoformat() if self.start() else None,
            "crs": self.crs,
            "nodes": [
                {"id": n.id, "kind": n.kind, "invert": n.invert, "max_depth": n.max_depth, "x": n.x, "y": n.y}
                for n in self.nodes.values()
            ],
            "links": links,
            "polygons": [{"id": k, "xy": v} for k, v in self.polygons.items()],
        }


def _datetime(date: str | None, time: str) -> datetime | None:
    if not date:
        return None
    for fmt in ("%m/%d/%Y %H:%M:%S", "%m/%d/%Y %H:%M"):
        try:
            return datetime.strptime(f"{date} {time}", fmt)
        except ValueError:
            pass
    return None


def _float(s: str) -> float | None:
    try:
        return float(s)
    except ValueError:
        return None


def _fields(line: str) -> list[str]:
    line = line.split(";", 1)[0].strip()
    if not line:
        return []
    if '"' in line:
        try:
            return shlex.split(line, posix=True)
        except ValueError:
            pass
    return line.split()


def sections(text: str) -> dict[str, list[list[str]]]:
    """Each section's data rows, split into fields, comments dropped."""
    out: dict[str, list[list[str]]] = {}
    cur = None
    for raw in text.splitlines():
        m = re.match(r"\s*\[([^\]]+)\]", raw)
        if m:
            cur = m.group(1).strip().upper()
            out.setdefault(cur, [])
            continue
        if cur is None:
            continue
        f = _fields(raw)
        if f:
            out[cur].append(f)
    return out


def parse(path: str | Path) -> Network:
    text = Path(path).read_text(errors="replace")
    sec = sections(text)
    title = " ".join(" ".join(r) for r in sec.get("TITLE", []))[:200]
    options = {r[0].upper(): " ".join(r[1:]) for r in sec.get("OPTIONS", []) if r}

    nodes: dict[str, Node] = {}
    for name, kind in NODE_SECTIONS.items():
        for r in sec.get(name, []):
            if len(r) < 2:
                continue
            inv = _float(r[1]) or 0.0
            depth = None
            if kind == "junction" and len(r) > 2:
                depth = _float(r[2])
            elif kind == "storage" and len(r) > 2:
                depth = _float(r[2])
            elif kind == "divider":
                # Name Elev DivLink Type ... then Ymax Y0 Ysur Apond at the end.
                tail = [_float(x) for x in r[-4:]] if len(r) >= 7 else []
                depth = tail[0] if tail else None
            nodes[r[0]] = Node(r[0], kind, inv, depth)

    links: dict[str, Link] = {}
    for name, kind in LINK_SECTIONS.items():
        for r in sec.get(name, []):
            if len(r) < 3:
                continue
            lk = Link(r[0], kind, r[1], r[2])
            if kind == "conduit" and len(r) >= 7:
                lk.length = _float(r[3])
                lk.in_offset, lk.out_offset = r[5], r[6]
            elif kind in ("orifice", "weir", "outlet") and len(r) >= 5:
                lk.in_offset = r[4]
            links[r[0]] = lk
    for r in sec.get("XSECTIONS", []):
        if r[0] in links and len(r) >= 3:
            links[r[0]].shape = r[1].upper()
            links[r[0]].geom1 = _float(r[2])

    for r in sec.get("COORDINATES", []):
        if r[0] in nodes and len(r) >= 3:
            nodes[r[0]].x, nodes[r[0]].y = _float(r[1]), _float(r[2])
    for r in sec.get("VERTICES", []):
        if r[0] in links and len(r) >= 3:
            x, y = _float(r[1]), _float(r[2])
            if x is not None and y is not None:
                links[r[0]].vertices.append((x, y))
    polygons: dict[str, list[tuple[float, float]]] = {}
    for r in sec.get("POLYGONS", []):
        if len(r) >= 3:
            x, y = _float(r[1]), _float(r[2])
            if x is not None and y is not None:
                polygons.setdefault(r[0], []).append((x, y))

    mesh = sec.get("2D_MESH_FILE")
    mesh_file = None
    if mesh:
        row = mesh[0][1:] if mesh[0][0].upper() == "FILE" and len(mesh[0]) > 1 else mesh[0]
        mesh_file = " ".join(row)
    has_2d = mesh_file is not None or "2D_TRIANGLES" in sec
    crs = None
    m = re.search(r"EPSG:\s*(\d+)", options.get("CRS", ""), re.I) or re.search(
        r"^;;\s*SOURCE_CRS:\s*EPSG:\s*(\d+)", text, re.I | re.M
    )
    if m:
        crs = f"EPSG:{m.group(1)}"
    net = Network(title, options, nodes, links, polygons, mesh_file, crs)
    net.has_2d = has_2d
    net.options_2d = {r[0].upper(): " ".join(r[1:]) for r in sec.get("2D_OPTIONS", []) if r}
    return net
