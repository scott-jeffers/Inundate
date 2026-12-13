"""Writes the LID underdrain control curve decks into crates/inundate-io/tests/swmm, from the
runoff_features (SI) and drexel_campus (US) decks already there."""
import os, re, sys
out = sys.argv[1]

def edit(src, dst, title, drains, curves):
    text = open(os.path.join(out, src)).read()
    text = re.sub(r"(\[TITLE\]\n)[^\n]*\n", lambda m: m.group(1) + title + "\n", text, count=1)
    for old, new in drains:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    text = text.replace("[TIMESERIES]", "[CURVES]\n;;Name Type X-Value Y-Value\n" + curves + "\n[TIMESERIES]", 1)
    assert "[CURVES]" in text
    open(os.path.join(out, dst), "w").write(text)

# SI: heads in mm. Curves of several types (EPA SWMM takes any type), points beyond and
# within the heads reached, a step, a curve given over two lines, and a name in other case.
edit("runoff_features.inp", "lid_curves.inp",
     "LID underdrain control curves (SI), on the hydrology features deck",
     [("Cell   DRAIN    3.0  0.5  150  0  0  0", "Cell   DRAIN    3.0  0.5  150  0  0  0  CellQ"),
      ("Trench DRAIN    5.0  0.5  300  0  250  100", "Trench DRAIN    5.0  0.5  300  0  250  100  trenchq"),
      ("Pave   DRAIN    2.0  0.5  50   0", "Pave   DRAIN    2.0  0.5  50   0  0  0  PaveQ"),
      ("Barrel DRAIN    20   0.5  0    6", "Barrel DRAIN    20   0.5  0    6  0  0  BarrelQ"),
      ("Discon DRAIN    12   0.5  0    6", "Discon DRAIN    12   0.5  0    6  0  0  DisconQ")],
     "\n".join([
         "CellQ    CONTROL  0     0.2   50   0.6   150  1.0   400  0.7",
         "TrenchQ  RATING   0     1.0   10   0.5   100  0.25",
         "TrenchQ           600   0.0",
         "PaveQ    CONTROL  20    1.0   20.0000001  0.3   250  0.3",
         "BarrelQ  DIVERSION 100  0.9   500  0.4   1200  0.1",
         "DisconQ  CONTROL  5     0.5",
     ]) + "\n")

# US: heads in inches.
edit("drexel_campus.inp", "lid_curves_us.inp",
     "Drexel_Campus with underdrain control curves (US)",
     [("PermPave         DRAIN      0.5        0.5        6          6",
       "PermPave         DRAIN      0.5        0.5        6          6   0  0  PaveQ"),
      ("BioCell          DRAIN      0.5        0.5        6          6",
       "BioCell          DRAIN      0.5        0.5        6          6   1  0.5  CellQ")],
     "\n".join([
         "PaveQ    CONTROL  0   1.0   2   0.8   6   0.4   12  0.2",
         "CellQ    CONTROL  1   0.1   4   1.0   10  0.6",
     ]) + "\n")

# LID report files: every unit of the SI features deck and two Drexel_Campus units write one,
# into lid_reports/ (EPA SWMM opens them relative to its working folder, so write the
# references from crates/inundate-io/tests/swmm).
def with_reports(src, dst, title, prefix, only=None):
    lines = open(os.path.join(out, src)).read().split("\n")
    sect, done = None, 0
    for i, l in enumerate(lines):
        t = l.split()
        if t and t[0].startswith("["):
            sect = t[0].upper()
            continue
        if sect == "[TITLE]" and t and not t[0].startswith(";") and title is not None:
            lines[i] = title
            title = None
            continue
        if sect != "[LID_USAGE]" or not t or t[0].startswith(";"):
            continue
        if only is not None and (t[0], t[1]) not in only:
            continue
        name = f"lid_reports/{prefix}_{t[0]}_{t[1]}.txt"
        if len(t) >= 9:
            t[8] = name
        else:
            t += ["0"] * (8 - len(t)) + [name]
        lines[i] = "  ".join(t)
        done += 1
    assert done > 0
    open(os.path.join(out, dst), "w").write("\n".join(lines))

with_reports("runoff_features.inp", "lid_reports.inp",
             "  LID report files (SI); every LID type\t", "si")
with_reports("drexel_campus.inp", "lid_reports_us.inp", None, "us",
             only={("P001", "GreenRoof"), ("P010", "PermPave")})
os.makedirs(os.path.join(out, "lid_reports"), exist_ok=True)
