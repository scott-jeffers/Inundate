"""Read an EPA SWMM 5 binary output file (``.out``), as EPA SWMM 5.2 and OpenSWMM 6 write it.

The layout follows EPA SWMM 5.2.4 ``output.c`` (public domain): a header of seven 4-byte
integers, the element names, the element properties, the codes of the reported variables,
the report start date and step, then one record per reporting period (an 8-byte date, then
4-byte floats for every subcatchment, node, link and system variable), and a closing record
of six integers. Read with numpy alone, so the dashboard does not depend on either engine's
own reader.
"""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

MAGIC = 516114522

# Variable codes, EPA SWMM 5.2.4 enums.h (SubcatchResultType, NodeResultType, LinkResultType).
NODE_VARS = ["depth", "head", "volume", "lateral_inflow", "total_inflow", "flooding"]
LINK_VARS = ["flow", "depth", "velocity", "volume", "capacity"]
# Flow units codes, EPA SWMM 5.2.4 enums.h (FlowUnitsType).
FLOW_UNITS = ["CFS", "GPM", "MGD", "CMS", "LPS", "MLD"]


@dataclass
class SwmmOut:
    """The contents of one ``.out`` file that the dashboard uses."""

    version: int
    flow_units: str
    node_ids: list[str]
    link_ids: list[str]
    dates: np.ndarray  # (T,) days since 1899-12-30, SWMM's DateTime
    node: dict[str, np.ndarray] = field(default_factory=dict)  # var -> (T, N)
    link: dict[str, np.ndarray] = field(default_factory=dict)  # var -> (T, L)
    error_code: int = 0


def _ints(buf: bytes, pos: int, n: int) -> tuple[list[int], int]:
    return list(struct.unpack_from(f"<{n}i", buf, pos)), pos + 4 * n


def read(path: str | Path) -> SwmmOut:
    """Read every node and link result of ``path``."""
    buf = Path(path).read_bytes()
    if len(buf) < 52:
        raise ValueError(f"{path}: too short for a SWMM output file")
    (magic, version, units, n_sub, n_node, n_link, n_pol), _ = _ints(buf, 0, 7)
    id_pos, in_pos, out_pos, n_per, err, magic2 = struct.unpack_from("<6i", buf, len(buf) - 24)
    if magic != MAGIC or magic2 != MAGIC:
        raise ValueError(f"{path}: not a complete SWMM output file (magic numbers do not match)")

    pos = id_pos
    names: list[str] = []
    for _ in range(n_sub + n_node + n_link + n_pol):
        (k,), pos = _ints(buf, pos, 1)
        names.append(buf[pos : pos + k].decode("utf-8", "replace"))
        pos += k
    node_ids = names[n_sub : n_sub + n_node]
    link_ids = names[n_sub + n_node : n_sub + n_node + n_link]

    # Element properties: each block is a count, that many codes, then the values.
    pos = in_pos
    (k,), pos = _ints(buf, pos, 1)
    pos += 4 * k + 4 * k * n_sub
    (k,), pos = _ints(buf, pos, 1)
    pos += 4 * k + 4 * k * n_node
    (k,), pos = _ints(buf, pos, 1)
    pos += 4 * k + 4 * k * n_link

    (n_sv,), pos = _ints(buf, pos, 1)
    pos += 4 * n_sv
    (n_nv,), pos = _ints(buf, pos, 1)
    node_codes, pos = _ints(buf, pos, n_nv)
    (n_lv,), pos = _ints(buf, pos, 1)
    link_codes, pos = _ints(buf, pos, n_lv)
    (n_yv,), pos = _ints(buf, pos, 1)
    pos += 4 * n_yv

    floats = n_sub * n_sv + n_node * n_nv + n_link * n_lv + n_yv
    rec = 8 + 4 * floats
    body = buf[out_pos : out_pos + rec * n_per]
    if len(body) < rec * n_per:
        raise ValueError(f"{path}: truncated, {n_per} periods expected")
    dt = np.dtype([("date", "<f8"), ("v", "<f4", (floats,))])
    arr = np.frombuffer(body, dtype=dt, count=n_per)
    vals = arr["v"]
    o = n_sub * n_sv
    nodes = vals[:, o : o + n_node * n_nv].reshape(n_per, n_node, n_nv)
    o += n_node * n_nv
    links = vals[:, o : o + n_link * n_lv].reshape(n_per, n_link, n_lv)

    res = SwmmOut(
        version=version,
        flow_units=FLOW_UNITS[units] if 0 <= units < len(FLOW_UNITS) else str(units),
        node_ids=node_ids,
        link_ids=link_ids,
        dates=arr["date"].astype(float),
        error_code=err,
    )
    for i, code in enumerate(node_codes):
        if code < len(NODE_VARS):
            res.node[NODE_VARS[code]] = np.ascontiguousarray(nodes[:, :, i], dtype=np.float64)
    for i, code in enumerate(link_codes):
        if code < len(LINK_VARS):
            res.link[LINK_VARS[code]] = np.ascontiguousarray(links[:, :, i], dtype=np.float64)
    return res
