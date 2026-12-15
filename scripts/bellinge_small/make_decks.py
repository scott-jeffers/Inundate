#!/usr/bin/env python3
"""Small Bellinge-like pipe decks: a real Bellinge sub-network over a short storm window.

usage: make_decks.py COMPAT_DECK ROOT START END OUT.inp

ROOT ALL keeps the whole network and cuts only the time window.

COMPAT_DECK is an Inundate-compatible Bellinge deck with direct [INFLOWS] (made by
scripts/bellinge/bellinge_decks.py and compat.py; see docs/results/bellinge-small.md). The
sub-network is ROOT and everything upstream of it. Every link that leaves it (ROOT's own outlet
links, overflows and diversions to the rest of the network) keeps its geometry and discharges
to a FREE outfall of its own, named OF_<link>, at its old downstream node's invert. Control
rules that name only kept objects are kept.

The window START to END (HH:MM, on the deck's start date) becomes the simulation period. The
deck's time series use times relative to its start, as bellinge_decks.py writes them; they are
shifted to the new start, and points outside the window (one minute's margin) are dropped. The
pipes start empty, as every Bellinge run does.

Data: DTU Bellinge (CC BY 4.0, Pedersen et al. 2021, doi:10.11583/DTU.c.5029124).
"""
import collections
import re
import sys

LINK_SECTIONS = ["CONDUITS", "PUMPS", "ORIFICES", "WEIRS", "OUTLETS"]
NODE_SECTIONS = ["JUNCTIONS", "OUTFALLS", "STORAGE", "DIVIDERS", "COORDINATES", "DWF", "INFLOWS", "RDII"]
PER_LINK = LINK_SECTIONS + ["XSECTIONS", "LOSSES", "VERTICES"]
DROPPED = ["SUBCATCHMENTS", "SUBAREAS", "INFILTRATION", "POLYGONS", "RAINGAGES", "SYMBOLS",
           "LABELS", "MAP", "BACKDROP", "TAGS"]


def minutes(hhmm):
    h, m = hhmm.split(":")[:2]
    return int(h) * 60 + int(m)


def main(deck, root, start, end, out):
    sections = collections.OrderedDict()
    cur = "_HEAD"
    sections[cur] = []
    for line in open(deck).read().replace("\r", "").split("\n"):
        m = re.match(r"^\s*\[([A-Z0-9_]+)\]", line)
        if m:
            cur = m.group(1)
            sections[cur] = []
        else:
            sections[cur].append(line)

    def rows(name):
        return [l.split() for l in sections.get(name, []) if l.strip() and not l.strip().startswith(";")]

    links = {r[0]: (s, r[1], r[2]) for s in LINK_SECTIONS for r in rows(s)}
    upstream = collections.defaultdict(list)
    for name, (_, a, b) in links.items():
        upstream[b].append(name)
    nodes, kept = {root}, set()
    if root == "ALL":  # the whole network, only cut in time
        nodes = {r[0] for s in ["JUNCTIONS", "OUTFALLS", "STORAGE", "DIVIDERS"] for r in rows(s)}
    queue = collections.deque([] if root == "ALL" else [root])
    while queue:
        n = queue.popleft()
        for name in upstream[n]:
            kept.add(name)
            a = links[name][1]
            if a not in nodes:
                nodes.add(a)
                queue.append(a)
    leaving = sorted(k for k, (_, a, b) in links.items() if a in nodes and b not in nodes)
    kept.update(k for k, (_, a, b) in links.items() if a in nodes and b in nodes)
    kept.update(leaving)

    res = collections.OrderedDict()
    for name, body in sections.items():
        if name in DROPPED:
            continue
        keep = []
        for line in body:
            t = line.split()
            if not t or t[0].startswith(";") or name not in NODE_SECTIONS + PER_LINK:
                keep.append(line)
            elif (name in NODE_SECTIONS and t[0] in nodes) or (name in PER_LINK and t[0] in kept):
                keep.append(line)
        res[name] = keep

    # Each leaving link discharges to an outfall of its own at its old downstream invert.
    invert = {r[0]: r[1] for r in rows("JUNCTIONS") + rows("STORAGE") + rows("OUTFALLS")}
    for name in leaving:
        sec, _, b = links[name]
        body = []
        for line in res[sec]:
            t = line.split()
            if t and t[0] == name:
                t[2] = "OF_" + name
                line = " ".join(t)
            body.append(line)
        res[sec] = body
        res.setdefault("OUTFALLS", []).append(f"OF_{name} {invert[b]} FREE NO")

    if "CONTROLS" in res:
        text = "\n".join(res["CONTROLS"])
        rules = re.split(r"(?=^RULE\s)", text, flags=re.M)
        keep = [r for r in rules if not r.lstrip().startswith("RULE")]
        for r in rules:
            if r.lstrip().startswith("RULE"):
                objs = re.findall(
                    r"\b(?:NODE|LINK|CONDUIT|PUMP|ORIFICE|WEIR|OUTLET|JUNCTION|STORAGE|OUTFALL)\s+(\S+)", r)
                if all(o in nodes or o in kept for o in objs):
                    keep.append(r)
        res["CONTROLS"] = "\n".join(keep).split("\n")

    # The window: shift relative time series, drop points outside it.
    t0 = None
    for line in res["OPTIONS"]:
        if line.startswith("START_TIME"):
            t0 = minutes(line.split()[1])
    shift = minutes(start) - t0
    span = minutes(end) - minutes(start)
    opts = []
    for line in res["OPTIONS"]:
        t = line.split()
        if t and t[0] in ("START_TIME", "REPORT_START_TIME"):
            line = f"{t[0]} {start}:00"
        elif t and t[0] == "END_TIME":
            line = f"END_TIME {end}:00"
        opts.append(line)
    res["OPTIONS"] = opts
    refs = set()
    for name in ["INFLOWS", "STORAGE", "PUMPS", "OUTLETS", "OUTFALLS", "CONTROLS", "DWF", "XSECTIONS"]:
        for line in res.get(name, []):
            refs.update(line.split())
    for name in ["TIMESERIES", "CURVES"]:
        body = []
        for line in res.get(name, []):
            t = line.split()
            if t and not t[0].startswith(";") and t[0] not in refs:
                continue
            if name == "TIMESERIES" and len(t) == 3 and ":" in t[1] and not t[0].startswith(";"):
                m = minutes(t[1]) - shift
                if m < -1 or m > span + 1:
                    continue
                line = f"{t[0]} {m // 60}:{m % 60:02d} {t[2]}" if m >= 0 else None
                if line is None:
                    continue
            body.append(line)
        res[name] = body

    with open(out, "w") as f:
        what = "network" if root == "ALL" else f"sub-network upstream of {root}"
        f.write(f";; Bellinge {what}, {start} to {end}, made by "
                "scripts/bellinge_small/make_decks.py.\n;; Data: DTU Bellinge, CC BY 4.0, "
                "doi:10.11583/DTU.c.5029124.\n")
        for name, body in res.items():
            if name != "_HEAD":
                f.write(f"[{name}]\n")
            while body and not body[-1].strip():
                body.pop()
            f.write("\n".join(body) + "\n\n")
    kinds = collections.Counter(links[k][0] for k in kept)
    print(f"{out}: {len(nodes)} nodes, {dict(kinds)}, {len(leaving)} outlets to the cut")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
