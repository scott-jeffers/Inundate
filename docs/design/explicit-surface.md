# Explicit 2D surface with local time steps (design, 2026-12-14)

**Status: prototype, off by default (`inundate couple --explicit-surface`).** The implicit surface of spec Sections 4 and 7 stays the default and its results do not change. This note is the design the prototype follows; spec Section 4.5 points here.

## Why

On the small MeshKit models (`docs/results/small1d2d.md`) coupled Inundate is 5 to 8 times slower than OpenSWMM 6 on one thread, and 10 to 17 times on four. The implicit surface pays for a Newton solve and a CG solve to 10⁻¹³ on every step, yet its explicit advection holds the step to an advective Courant number of 1. Lifting that cap does not help: the small-model thread measured steps past Courant 1 (and local inertial at 20 to 60 s) at 1.0 to 6.0 s with manhole errors of 0.45 to 1.45 m, against 1.2 s for the default, because manhole filling and spilling and the wetting front need steps of about 5 s or less anyway. So steps stay short, and the cost per cell per step has to fall about twenty-fold. An explicit scheme does that: each cell update is a few dozen flops, with no matrix, and cells update independently, so the work parallelises.

## What changes

Only the surface's time integration in a coupled run. The mesh (cells, faces, pixels), the network, its implicit step (Sections 4.1 to 6) and every exchange law (Section 7) are reused unchanged.

### 1. The surface scheme: explicit momentum with implicit friction

On every 2D face, with `η_l`, `η_r` the levels of its two cells (or a fixed head), `A` its flow area and `W` its wet width at the higher of the two levels (as now, Section 3.2), `R = A / W`, `L` the distance between cell centres:

    Q^{k+1} + c Q^{k+1} |Q^{k+1}| = P,   P = Q^k − δt A a_u − g A δt (η_r − η_l) / L,   c = g δt n² / (A R^{4/3})
    Q^{k+1} = 2 P / (1 + √(1 + 4 c |P|))

Without `a_u` this is the local inertial scheme of Bates et al. (2010), written for discharge `Q` rather than unit discharge, on Inundate's subgrid faces, with its friction implicit in the new flow's magnitude: the quadratic is solved exactly, so a face reaches its friction balance at any step.
- *Why not Bates's semi-implicit friction* (`|Q^k|` lagged, `Q^{k+1} = P / (1 + c |Q^k|)`). A face whose `c |Q^k|` exceeds 1 alternates about its balance, and the mean of the alternation exceeds the balance flow. Shallow sheet flow in high tiers (below) has large `c |Q|`, and the 11,250-cell model drained too fast: it ended the hour holding 43.2 m³ with four tiers and 38.0 m³ with eight, against 52.7 m³ with one and 52.9 m³ for the implicit surface at 0.5 s. The weight `w` the implicit engine gives conduits (spec 4.1) cured that (51.9 m³ with four tiers; PR 132), but any lagged form has no friction at all on the first step of a face that starts from rest. When rain wet a dry plane, each face's first step was frictionless: at a 10 s top-tier step a 0.17 mm film reached 1 m/s, and 21,714 updates on that model ran at 5.5 times their stable step. With the friction implicit in `|Q|`, the same film moves at its Manning speed.
- It is the same momentum equation as the implicit surface under `--local-inertial`, with the gravity term explicit instead of implicit. A face whose flow area is zero carries no flow.

Each cell's volume changes by the face transfers `Q^{k+1} δt` and its sources; its level is the inverse of its pixel volume function (piecewise linear, so exact).

**Advection `a_u`** is spec 4.3's Stelling–Duinmeijer form for faces, normal and cross terms, evaluated explicitly. Where the speed rises towards the face from upstream, it is the energy-head form `u Δu / L`. Elsewhere it is the momentum-conservative form `[Δ(q̄ u*) − u Δq̄] / (L h̄)`, plus the transverse terms. It uses the same edge rules: beyond a fixed head the face's own flow, beyond an inflow edge the inflow, a wall nothing. It is active on faces at least `SD_FILM_DEPTH` deep. Two choices make it explicit and deterministic:
- *Neighbours from the last base step.* A face reads its neighbours' flows and velocities as they stood at the end of the previous base step (`qs`, `us`, written by each face's block after the transfers). It never reads a value written in the same phase, so every block reads the same values, and a face shared by two blocks steps identically in both.
- *Velocity `Q / A`* at the face's current area. The implicit surface keeps the velocity itself as its state (`u = Q^n / A^{n−1}`), which matters at a dry-bed front. The explicit surface does not carry face areas between sync steps, so it uses the discharge's velocity.

`--local-inertial` turns advection off (`ExplicitOptions::advection`), giving Bates et al.'s local inertial scheme with implicit friction. Without advection, Benchmark1D2D's MacDonald cases failed by `Fr²`-sized model errors that did not fall with refinement (`docs/results/explicit-surface.md`). The `θ`-weighted diffusion of de Almeida et al. (2012) was not needed: the frictionless bump (A1F-040), which oscillated, became steady once cells updated at the end of their own steps (Section 2).

### 2. Time step and local time stepping

A face is stable for `δt ≤ α L / (√(g h) + |u|)`, `h = A / W` its hydraulic depth and `u = Q / A`, with `α = 0.7` (Bates et al. 2010; `--surface-cfl`). Each cell takes the least of its faces' limits. The limits are computed from the state at the start of each sync step; after that each face keeps the limit of its own last update, and a face that was dry is computed again at the start of each cycle.

A dry face can wet within its step. Its limit is therefore taken at the deepest water that could reach it before its next update: the depth of either cell, plus the rain on that cell over the rest of the sync step, with no velocity. The engine counts the updates whose new limit falls below the step they took (`over their stable step` in the run summary). The flow changed faster within a cycle than the tiers allowed for there, and the next cycle's tiers use the new limit. On the 11,250-cell model that is 1,381 of 25.1 million updates at 10 s sync steps.

Cells are put in tiers by their limit, in the manner of Sanders (2008): with `δ` the base step, tier `m ∈ {0, …, M − 1}` steps at `2^m δ`, and a cell sits in the highest tier its limit allows. A cell's tier exceeds no neighbour's by more than one. A face steps with the lower tier of its two cells. One cycle is `2^{M−1}` base steps; at base step `k` of a cycle, the faces of tier `m` with `k mod 2^m = 0` update, using the current levels, and move their volume `Q δt_m`.

**A cell's level changes only at the end of its own step** (Sanders 2008). Transfers into and out of a cell, and its source over its step, accumulate. They are applied when the cell's step ends: at base step `k` for tier `m` with `(k + 1) mod 2^m = 0`, and for every tier at the end of the cycle. Within its step a cell's level holds still, as the lower-tier faces beside it see it. In a steady state every level is then constant and every face flow equal, and the steady state is the one-tier scheme's, whatever the tiers. The first version moved each face's volume into its cells at once, and added sources at the start of a step. The levels then moved within a cell's step, and the reported levels (at the end of a step) were biased. On MacDonald's 1D backwater (A1F-001, 40 m cells, Fr ≈ 0.1), the inflow cell sat 3 cm low and the rest of the profile 6 mm low, and the error did not fall with the cell size. The frictionless bump (A1F-040) oscillated at its outlet. Now A1F-001 at 10 s sync steps with four tiers matches the implicit surface to 0.1 mm. Tiers are assigned again at the start of every cycle, and `δ` is chosen then so that whole cycles end exactly at the next sync time. `M = 4` by default (OpenSWMM's default too; `--lts-levels`, 1 for a global step).

**Mass.** Each face transfer takes the same volume from one cell and gives it to the other, so the surface conserves mass exactly in exact arithmetic, whatever the tiers.

**Positivity.** Before the transfers of a base step, each cell's outgoing volume over the faces updating then is compared with what it holds, pending transfers included; if it exceeds it, those outflows are scaled to it (as the explicit-outflow limiter of Section 4.2, without counting inflows). Levels never fall below a cell's lowest pixel.

### 3. Coupling: one network step per sync step, then the surface

A coupled run advances in **sync steps** `Δt_s`, the steps of the present coupled run: at most `--dt-max` and under the conduits' Courant limit (Section 4.4), landing on output and rule times as now. Each sync step is split in two, in sequence (Godunov splitting):

1. **The network step.** The network's implicit step (Sections 4 to 7), unchanged, on the nodes, conduits and structures, with every surface cell that a conduit or structure touches (a manhole's cell, a surface outfall's cell, an outflow point's or a normal-depth edge's cell) included as a volume with its own pixel volume function. Around each cell that exchanges with a network node, an **island** of surface cells is included too, with the faces between them: whole rings of face neighbours, at least two, until the island's plan area reaches 300 m² (`--island-area`). The exchanges are therefore solved exactly as now, implicitly and with their free and submerged regimes, and the water a manhole spills spreads over its island within the step. An island face's advection sees the faces beyond the island through their flows at the start of the step (`beyond`, Section 3.2). The cells' volumes change by exactly what crosses. Water cannot drain from a cell that does not hold it, and the step conserves mass as before.
2. **The surface step.** The explicit surface advances from those levels over `Δt_s` with its local time steps, its sources (rain, edge inflow) spread evenly over the sync step, and its fixed-head faces. The island faces keep the flows the network step gave them and move no water here; every other face, including those from an island to the rest of the surface, is explicit.

*Coupling error.* Within the network step an island cannot pass water to the cells around it, so a surcharging manhole raises its island further than it would, which throttles the exchange. The rise over one sync step is about `Q Δt_s / A_island`. Without islands (`--island-area 0`, one cell), the error grew as the cells shrank: at 5 s sync steps the worst manhole's root-mean-square depth difference from the implicit surface at 0.5 s was 0.019, 0.109 and 0.303 m on cells of 110, 27 and 7 m². With islands it is 0.015, 0.020 and 0.012 m (`docs/results/explicit-surface.md`). An island of one ring (the cell and its four neighbours) did not help: 0.037 m against 0.019 m without islands on the 110 m² cells, 0.095 against 0.109 m on the 27 m² cells. So two rings is the least.

*Why this split.* It keeps every exchange law and its regimes as they are (no explicit re-implementation of Section 7), it conserves mass exactly, and it cannot drain a dry cell. Solving the network once per sync step is OpenSWMM's arrangement too; the islands are Inundate's, to keep the exchange implicit where it is stiff.

### 4. Parallel execution: blocks of cells

With `--threads N`, the surface's cells are split into `N` blocks of contiguous cell numbers (on these grids, strips of rows), at least 1,000 cells each (`MIN_BLOCK_CELLS`; smaller blocks cost more in meeting than they save). Each block is stepped by its own thread through the whole sync step: cycle planning and every base step. The threads stay alive between sync steps; a thread spins for up to 5 ms for the next call and then sleeps.

**Ownership.** A block writes only its own cells (volume, level, tier, limiter factor) and the faces it is primary for: a face's primary is the block of its first cell side. A face whose two cells lie in different blocks is also stepped by the second block, on its own copy of the flow. Both blocks compute it from the same levels and flow in the same order, so the copies agree bit for bit. Each block applies the face's transfer only to its own cell. Shared values are relaxed atomics, and spin barriers order the phases. There is no `unsafe` code.

**Phases.** One barrier follows the face limits, one the cell limits (each block then takes the same global minimum), one each of the `M − 1` tier-smoothing sweeps, and one closes the planning. Each base step has two barriers. The first comes after the face updates and each block's limiter factors, because a shared face's transfer needs the upwind cell's factor. The second comes after the transfers, the next step's sources and the new levels. Sources for a step are added at the end of the step before it, which leaves each cell's sequence of volume updates unchanged.

**Tiers.** Smoothing is the fixed point `m_c = min_d (m*_d + dist(c, d))`. Jacobi sweeps reach it in `M − 1` sweeps, because a tier never exceeds `M − 1`. The sweeps run in place. A value read during a sweep is the neighbour's value from that sweep or the one before, so it is never above the Jacobi iterate and never below the fixed point. After `M − 1` sweeps every tier is therefore the fixed point, whatever the threads' timing. A cell can fall only if a neighbour fell in the previous sweep. So after the first sweep, only the neighbours of fallen cells and the cells on the block's edge are visited.

**Same results at any thread count.** Each cell sees its updates in the same order (tier, then face number) whatever the blocks. So levels, flows and reports are the same bit for bit at any thread count, and the same as the serial version of PR 134. The test `threads_do_not_change_the_result` checks this on a 4,096-cell grid at 1 to 4 threads. The 11,250-cell model's output is byte-identical at 1, 2, 3 and 4 threads. Boundary and unmet-sink totals are summed per face and per cell in index order at the end.

The first attempt (branch `experiment/explicit-threads`) split each pass instead of the mesh. It used three barriers per base step and a gather form that is 20 to 25 % slower on one thread, and it did not pay: 2.81 s on four threads against 2.93 s serial on plane_h5. Blocks pay. Measured times are in `docs/results/explicit-surface.md`.

## How it is judged

On the small MeshKit models only (`scripts/small1d2d/`, plane_h20 first): wall time on an idle machine at equal thread counts against OpenSWMM 6 and the implicit surface, and manhole depth and exchange series against OpenSWMM and against the implicit surface run at 0.5 s steps. No Exton or Bellinge runs. Results go to `docs/results/explicit-surface.md`. The prototype becomes a candidate default only if it passes the Benchmark1D2D 2D and coupled cases in scope.

## References

- Bates, P. D., Horritt, M. S., & Fewtrell, T. J. (2010). A simple inertial formulation of the shallow water equations for efficient two-dimensional flood inundation modelling. *Journal of Hydrology*, 387, 33–45. doi:10.1016/j.jhydrol.2010.03.027
- de Almeida, G. A. M., Bates, P., Freer, J. E., & Souvignet, M. (2012). Improving the stability of a simple formulation of the shallow water equations for 2-D flood modeling. *Water Resources Research*, 48, W05528. doi:10.1029/2011WR011570
- de Almeida, G. A. M., & Bates, P. (2013). Applicability of the local inertial approximation of the shallow water equations to flood modeling. *Water Resources Research*, 49, 4833–4844. doi:10.1002/wrcr.20366
- Sanders, B. F. (2008). Integration of a shallow water model with a local time step. *Journal of Hydraulic Research*, 46(4), 466–475. doi:10.3826/jhr.2008.3243
