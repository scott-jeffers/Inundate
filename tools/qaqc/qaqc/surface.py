"""2D surface results in a common form: a mesh of faces (triangles, quadrilaterals or square
cells) in the model's map coordinates, and per-face fields over time.

Two sources:

- OpenSWMM 6's ``<model>.2d.h5`` (CF-1.11 / UGRID-1.0): ``Mesh2_node_x/y``,
  ``Mesh2_face_nodes``, ``Mesh2_face_depth/head/vx/vy`` over ``time`` (days since 1899-12-30).
  Coordinates are stored in metres; dividing by the ``crs`` variable's
  ``metres_per_model_unit`` gives the model's own map units.
- Inundate's ``couple`` results: the ``cell`` rows (``x, y, h, u, v, z``) of a Cartesian
  surface of ``cell_size`` squares, in the coupling file's surface frame. A per-model
  transform (``map = x / metres_per_unit + origin``) puts them in the map's units.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

SWMM_EPOCH = datetime(1899, 12, 30)
FIELDS = {"depth": "m", "head": "m", "speed": "m/s"}


@dataclass
class Surface:
    node_x: np.ndarray  # (V,) map units
    node_y: np.ndarray
    faces: np.ndarray  # (F, 4) vertex indices, -1 where a face has 3
    times: np.ndarray  # (T,) seconds after the simulation start
    fields: dict[str, np.ndarray] = field(default_factory=dict)  # name -> (T, F)
    bed: np.ndarray | None = None  # (F,) bed level, m

    @property
    def n_faces(self) -> int:
        return len(self.faces)

    def centroids(self) -> tuple[np.ndarray, np.ndarray]:
        f = self.faces
        ok = f >= 0
        cnt = ok.sum(axis=1)
        fx = np.where(ok, self.node_x[np.where(ok, f, 0)], 0.0).sum(axis=1) / cnt
        fy = np.where(ok, self.node_y[np.where(ok, f, 0)], 0.0).sum(axis=1) / cnt
        return fx, fy

    def save(self, path: str | Path) -> None:
        arrays = {"node_x": self.node_x, "node_y": self.node_y, "faces": self.faces.astype(np.int32), "times": self.times}
        if self.bed is not None:
            arrays["bed"] = self.bed
        for k, v in self.fields.items():
            arrays[f"f__{k}"] = v.astype(np.float32)
        np.savez_compressed(path, **arrays)

    @classmethod
    def load(cls, path: str | Path) -> "Surface":
        z = np.load(path, allow_pickle=False)
        s = cls(z["node_x"], z["node_y"], z["faces"], z["times"].astype(float), bed=z["bed"] if "bed" in z.files else None)
        for k in z.files:
            if k.startswith("f__"):
                s.fields[k[3:]] = z[k]
        return s

    def at(self, name: str, t: float) -> np.ndarray | None:
        """Every face's value at ``t`` seconds, linear in time; NaN outside the run."""
        a = self.fields.get(name)
        if a is None or len(self.times) == 0:
            return None
        if t < self.times[0] - 1e-6 or t > self.times[-1] + 1e-6:
            return np.full(a.shape[1], np.nan, dtype=np.float32)
        j = int(np.searchsorted(self.times, t))
        if j < len(self.times) and abs(self.times[j] - t) < 1e-6:
            return a[j]
        j = min(max(j, 1), len(self.times) - 1)
        t0, t1 = self.times[j - 1], self.times[j]
        w = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
        return (a[j - 1] * (1 - w) + a[j] * w).astype(np.float32)

    def peak(self, name: str) -> np.ndarray | None:
        a = self.fields.get(name)
        return None if a is None else np.nanmax(a, axis=0)


def from_openswmm_h5(path: str | Path, start: datetime | None) -> Surface:
    """Read an OpenSWMM 6 2D result file (needs the ``openswmm`` package's own reader)."""
    from openswmm.engine import Output2DReader

    r = Output2DReader(str(path))
    try:
        names = set(r.datasets()) if callable(getattr(r, "datasets", None)) else set()
        per_unit = 1.0
        try:
            per_unit = float(r.attributes("crs").get("metres_per_model_unit", 1.0)) or 1.0
        except Exception:  # noqa: BLE001 - files without a crs variable are in metres
            pass
        nx = np.asarray(r.read("Mesh2_node_x"), dtype=float) / per_unit
        ny = np.asarray(r.read("Mesh2_node_y"), dtype=float) / per_unit
        faces = np.asarray(r.read("Mesh2_face_nodes"), dtype=np.int64)
        if faces.ndim == 2 and faces.shape[1] == 3:
            faces = np.hstack([faces, -np.ones((len(faces), 1), dtype=np.int64)])
        days = np.asarray(r.read("time"), dtype=float)
        if start is not None:
            t = (days - (start - SWMM_EPOCH) / timedelta(days=1)) * 86400.0
        else:
            t = (days - days[0]) * 86400.0
        s = Surface(nx, ny, faces, np.round(t))

        def get(name):
            if names and name not in names:
                return None
            try:
                return np.asarray(r.read(name), dtype=np.float32)
            except Exception:  # noqa: BLE001 - optional variables
                return None

        for key, name in (("depth", "Mesh2_face_depth"), ("head", "Mesh2_face_head")):
            v = get(name)
            if v is not None:
                s.fields[key] = v
        vx, vy = get("Mesh2_face_vx"), get("Mesh2_face_vy")
        if vx is not None and vy is not None:
            s.fields["speed"] = np.hypot(vx, vy).astype(np.float32)
        z = get("Mesh2_face_z")
        s.bed = None if z is None else z.astype(float)
        return s
    finally:
        r.close()


def from_inundate_cells(path: str | Path, cell_size: float) -> Surface | None:
    """The surface of an ``inundate couple`` results file, in its own frame (metres)."""
    times: list[float] = []
    tindex: dict[float, int] = {}
    cells: dict[str, int] = {}
    xy: list[tuple[float, float]] = []
    rows: list[tuple[int, int, float, float, float]] = []
    bed: dict[int, float] = {}
    with open(path, newline="") as f:
        rd = csv.reader(f)
        col = {n: i for i, n in enumerate(next(rd))}
        if "x" not in col:
            return None
        ix, iy, ih, iu, iv, iz = (col.get(k) for k in ("x", "y", "h", "u", "v", "z"))
        for row in rd:
            if len(row) < 3 or row[2] != "cell":
                continue
            t = float(row[0])
            ti = tindex.get(t)
            if ti is None:
                ti = tindex[t] = len(times)
                times.append(t)
            ci = cells.get(row[1])
            if ci is None:
                ci = cells[row[1]] = len(xy)
                xy.append((float(row[ix]), float(row[iy])))
                if iz is not None and row[iz] != "":
                    bed[ci] = float(row[iz])
            u = float(row[iu]) if iu is not None and row[iu] != "" else 0.0
            v = float(row[iv]) if iv is not None and row[iv] != "" else 0.0
            rows.append((ti, ci, float(row[ih]), u, v))
    if not xy:
        return None
    T, F = len(times), len(xy)
    depth = np.full((T, F), np.nan, dtype=np.float32)
    speed = np.full((T, F), np.nan, dtype=np.float32)
    for ti, ci, h, u, v in rows:
        depth[ti, ci] = h
        speed[ti, ci] = (u * u + v * v) ** 0.5
    c = np.array(xy)
    half = cell_size / 2
    corners = np.stack(
        [c + [-half, -half], c + [half, -half], c + [half, half], c + [-half, half]], axis=1
    ).reshape(-1, 2)
    faces = np.arange(4 * F).reshape(F, 4)
    order = np.argsort(times)
    zb = np.array([bed.get(i, np.nan) for i in range(F)])
    s = Surface(corners[:, 0], corners[:, 1], faces, np.array(times)[order], bed=zb)
    s.fields["depth"] = depth[order]
    s.fields["head"] = (depth[order] + zb[None, :]).astype(np.float32)
    s.fields["speed"] = speed[order]
    return s


def transform(s: Surface, origin_x: float = 0.0, origin_y: float = 0.0, metres_per_unit: float = 1.0) -> Surface:
    """Put a surface in metres from a local origin into map units: ``x / mpu + origin``."""
    s.node_x = s.node_x / metres_per_unit + origin_x
    s.node_y = s.node_y / metres_per_unit + origin_y
    return s
