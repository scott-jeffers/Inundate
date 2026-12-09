#!/usr/bin/env python3
"""Transcribe EPA SWMM 5.2.4's cross-section tables (src/solver/xsect.dat, public domain)
into crates/inundate-geom/src/swmm_tables.rs.

    python3 scripts/port_xsect_tables.py /path/to/swmm/src/solver/xsect.dat \
        crates/inundate-geom/src/swmm_tables.rs
"""

import re
import sys

WANT = [
    "A_Egg", "R_Egg", "A_Horseshoe", "R_Horseshoe", "Y_Gothic", "S_Gothic", "Y_Catenary",
    "S_Catenary", "Y_SemiEllip", "S_SemiEllip", "A_Baskethandle", "R_Baskethandle",
    "Y_SemiCirc", "S_SemiCirc", "MinorAxis_Ellipse", "MajorAxis_Ellipse", "Afull_Ellipse",
    "Rfull_Ellipse", "A_HorizEllipse", "R_HorizEllipse", "A_VertEllipse", "R_VertEllipse",
    "Yfull_Arch", "Wmax_Arch", "Afull_Arch", "Rfull_Arch", "A_Arch", "R_Arch",
    "W_Egg", "W_Horseshoe", "W_Gothic", "W_Catenary", "W_SemiEllip", "W_BasketHandle",
    "W_SemiCirc", "W_HorizEllipse", "W_VertEllipse", "W_Arch",
]

HEADER = """//! EPA SWMM 5.2.4's relative geometry tables for its tabulated cross-sections, from
//! `src/solver/xsect.dat` (L. Rossman, U.S. EPA; public domain), transcribed by
//! `scripts/port_xsect_tables.py`. Do not edit by hand.
//!
//! `A_*`: area / full area against depth / full depth; `R_*`: hydraulic radius / full
//! hydraulic radius against depth / full depth; `Y_*`: depth / full depth against area / full
//! area; `S_*`: section factor / full section factor against area / full area; `W_*`: top
//! width / widest width against depth / full depth. Every table
//! has equally spaced abscissae on `[0, 1]`. The `*_ELLIPSE` and `*_ARCH` tables give the
//! standard pipe sizes by size code (axes and arch dimensions in inches, areas in ft², radii
//! in ft).

#![allow(
    clippy::unreadable_literal,
    clippy::excessive_precision,
    clippy::approx_constant
)]
"""


def main(dat, out):
    src = open(dat).read()
    src = re.sub(r"/\*.*?\*/", "", src, flags=re.S)
    src = re.sub(r"//[^\n]*", "", src)
    parts = [HEADER]
    for name in WANT:
        m = re.search(r"double\s+" + name + r"\s*\[(\d+)\]\s*=\s*\{(.*?)\}\s*;", src, re.S)
        n = int(m.group(1))
        vals = [v.strip() for v in m.group(2).split(",") if v.strip()]
        assert len(vals) == n, (name, len(vals), n)
        for v in vals:
            float(v)
        vals = ["0" + v if v.startswith(".") else v for v in vals]
        vals = [v + ".0" if re.fullmatch(r"-?\d+", v) else v for v in vals]
        rust = re.sub(r"(?<=[a-z])(?=[A-Z])", "_", name).upper()
        lines, cur = [], "   "
        for v in vals:
            if len(cur) + len(v) + 2 > 99:
                lines.append(cur)
                cur = "   "
            cur += " " + v + ","
        lines.append(cur)
        parts.append(f"pub(crate) const {rust}: [f64; {n}] = [\n" + "\n".join(lines) + "\n];\n")
    open(out, "w").write("\n".join(parts))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
