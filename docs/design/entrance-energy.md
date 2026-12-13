# Proposal: entrance energy at conduit inlets (adopted in part)

Status: **adopted for still water** (SPEC 3.1, *Entrance energy*; measurements in `docs/results/entrance-energy.md`). The proposal below took the energy from every node's arrival speed. The prototype did that and oscillated near critical, with a spurious drop one node downstream; the adopted rule applies the entrance only where no conduit flows into the node, so the arriving speed is zero. The rest of this note is the proposal as written.

## Problem

A node's level is used directly as the depth at the upstream end of each conduit it feeds. That is right where water arrives at the node already moving at the conduit's speed, as in a chain of equal pipes. It is wrong where the water arrives still: a pond, a storage unit, or a manhole fed from the surface. There the water must accelerate into the pipe, and the level drops by the velocity head across the entrance, so the pipe's entrance depth is below the node's level.

Measured consequences (exact solutions, no entrance loss):

| case | exact node level | Inundate today | error |
|---|---|---|---|
| pond → steep pipe (1 m, 5 %), 0.1 / 0.3 / 0.6 m³/s | critical entrance energy 0.235 / 0.417 / 0.606 m | 0.176 / 0.296 / 0.415 m | −25 / −29 / −31 % |
| pond → mild pipe (A1D-001, 0.15 m³/s, 0.2 %) | `y_n + v_n²/2g` = 0.2999 m | `y_n` = 0.2527 m | −16 % |

Exton_2D junction T35-009 (a mild reach feeding a 6 % reach) is the same transition, slow to fast, inside a network.

The A1D-001 benchmark does not score the inflow node: its reference gives that node no depth, because "its depth depends on how an engine treats a chain's ends" (`references/drainage.py`, `uniform_flow`). So the benchmark leaves room for this. Inundate's own test `a1d001_normal_depth_by_time_stepping` asserts normal depth at the inflow node too, and that assertion would change: from `y_n` to the exact `y_n + v_n²/2g`.

## Proposed method

Each volume has an energy level `E_i = η_i + u_i² / 2g`, where `u_i` is its arrival speed at time `n`. That is the flow-weighted speed of the conduits flowing into it, already computed for spec 3.1 (PR 101). It is zero for a pond or a surface-fed manhole.

A conduit's depth at its upstream end is not the node's depth but the **entrance depth** `y_e`. That is the depth in the conduit at which its specific energy for the flow `Q` equals the node's: `y_e + Q² / (2 g A(y_e)²) = E_i − z_inlet`.

- **Supercritical arrival** (`u_i` above the critical speed): take the supercritical root. In a uniform chain this returns the node's own depth, so chains are unchanged.
- **Subcritical or still arrival:** take the subcritical root. For a mild pipe this is the depth whose energy is the pond's level, so a pond stands at `y_n + v_n²/2g`.
- **No root** (`E_i − z` below the critical energy for `Q`): the entrance is a control. The conduit passes no more than `Q_c(E)`, critical flow at that energy, so a pond above a steep pipe stands at the critical entrance energy. This is the entrance capacity already prototyped on branch `claude/entrance` (`section::entrance_capacity`). There it choked steep chains, because it took the energy as the node's depth alone; with the arrival speed it does not.

The pressure term then acts on the conduit's own entrance level (`z_inlet + y_e`), not the node's level. The difference, the velocity head, is the work of accelerating the water. Momentum and mass are otherwise as now.

Losses: no entrance loss by default (the exact cases are lossless). An `[LOSSES]` entry coefficient `K_e` from the `.inp` file would multiply the velocity head, `E_i − (1 + K_e) v²/2g`. That is EPA SWMM's own meaning of the entry loss, applied where it belongs.

## What must hold before it merges

- Pond above a steep pipe: the critical entrance energy, to 1e-4 of the diameter (test already in the suite, ignored).
- Pond above a mild pipe (A1D-001's chain): `y_n + v_n²/2g` at the inflow node, and `y_n` at every interior node to 1e-5 of the diameter.
- Steep chain: unchanged, normal depth to 1e-6 m.
- Pressurization front: unchanged within 0.4 %.
- A1D-005 backwater, the gate and the culvert tests: unchanged or better.
- 2-hour Exton against OpenSWMM, with T35-009 and T35-008, plus E3 Bellinge against EPA SWMM, with the differences explained.

## Risks

- It changes every node fed from the surface, which is most manholes in a storm model. Their levels rise by the velocity head of the pipe below. In Bellinge-sized pipes at 1 m/s that is about 5 cm, which is real physics, but it will move every comparison with EPA SWMM, which ignores it.
- A node with both arriving conduits and surface inflow takes a flow-weighted arrival speed. That is an approximation, and it should be documented as one.
- The root-finding adds a small solve per conduit per pass. It is closed-form for no section, but the 64-point scan in `entrance_capacity` bounds the cost.
