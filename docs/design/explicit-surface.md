# Explicit 2D surface with local time steps (design, 2026-12-14)

**Status: prototype, off by default (`inundate couple --explicit-surface`).** The implicit surface of spec Sections 4 and 7 stays the default and its results do not change. This note is the design the prototype follows; spec Section 4.5 points here.

## Why

On the small MeshKit models (`docs/results/small1d2d.md`) coupled Inundate is 5 to 8 times slower than OpenSWMM 6 on one thread, and 10 to 17 times on four. The implicit surface pays for a Newton solve and a CG solve to 10⁻¹³ on every step, yet its explicit advection holds the step to an advective Courant number of 1. Lifting that cap does not help: the small-model thread measured steps past Courant 1 (and local inertial at 20 to 60 s) at 1.0 to 6.0 s with manhole errors of 0.45 to 1.45 m, against 1.2 s for the default, because manhole filling and spilling and the wetting front need steps of about 5 s or less anyway. So steps stay short, and the cost per cell per step has to fall about twenty-fold. An explicit scheme does that: each cell update is a few dozen flops, with no matrix, and cells update independently, so the work parallelises.

## What changes

Only the surface's time integration in a coupled run. The mesh (cells, faces, pixels), the network, its implicit step (Sections 4.1 to 6) and every exchange law (Section 7) are reused unchanged.

### 1. The surface scheme: explicit local inertial

On every 2D face, with `η_l`, `η_r` the levels of its two cells (or a fixed head), `A` its flow area and `W` its wet width at the higher of the two levels (as now, Section 3.2), `R = A / W`, `L` the distance between cell centres:

    Q^{k+1} + c Q^{k+1} |Q^{k+1}| = P,   P = Q^k − g A δt (η_r − η_l) / L,   c = g δt n² / (A R^{4/3})
    Q^{k+1} = 2 P / (1 + √(1 + 4 c |P|))

This is the local inertial scheme of Bates et al. (2010), written for discharge `Q` rather than unit discharge, on Inundate's subgrid faces, with its friction implicit in the new flow's magnitude: the quadratic is solved exactly, so a face reaches its friction balance at any step.
- *Why not Bates's semi-implicit friction* (`|Q^k|` lagged, `Q^{k+1} = P / (1 + c |Q^k|)`). A face whose `c |Q^k|` exceeds 1 alternates about its balance, and the mean of the alternation exceeds the balance flow. Shallow sheet flow in high tiers (below) has large `c |Q|`, and the 11,250-cell model drained too fast: it ended the hour holding 43.2 m³ with four tiers and 38.0 m³ with eight, against 52.7 m³ with one and 52.9 m³ for the implicit surface at 0.5 s. The weight `w` the implicit engine gives conduits (spec 4.1) cured that (51.9 m³ with four tiers; PR 132), but any lagged form has no friction at all on the first step of a face that starts from rest. When rain wet a dry plane, each face's first step was frictionless: at a 10 s top-tier step a 0.17 mm film reached 1 m/s, and 21,714 updates on that model ran at 5.5 times their stable step. With the friction implicit in `|Q|`, the same film moves at its Manning speed.
- It is the same momentum equation as the implicit surface under `--local-inertial`, with the gravity term explicit instead of implicit. A face whose flow area is zero carries no flow.

Each cell's volume changes by the face transfers `Q^{k+1} δt` and its sources; its level is the inverse of its pixel volume function (piecewise linear, so exact).

*Not in the prototype:* advection (OpenSWMM's surface solves the full shallow-water equations with a Riemann solver). Local inertial is the simplest stable explicit scheme on this staggered grid and is valid at the low Froude numbers of sheet flow (de Almeida & Bates 2013 discuss its limits). Adding the explicit upwind advection of Section 4.3 is the next step if accuracy needs it. The `θ`-weighted diffusion of de Almeida et al. (2012) is also left out until a case needs it.

### 2. Time step and local time stepping

A face is stable for `δt ≤ α L / (√(g h) + |u|)`, `h = A / W` its hydraulic depth and `u = Q / A`, with `α = 0.7` (Bates et al. 2010; `--surface-cfl`). Each cell takes the least of its faces' limits. The limits are computed from the state at the start of each sync step; after that each face keeps the limit of its own last update, and a face that was dry is computed again at the start of each cycle.

A dry face can wet within its step. Its limit is therefore taken at the deepest water that could reach it before its next update: the depth of either cell, plus the rain on that cell over the rest of the sync step, with no velocity. The engine counts the updates whose new limit falls below the step they took (`over their stable step` in the run summary). The flow changed faster within a cycle than the tiers allowed for there, and the next cycle's tiers use the new limit. On the 11,250-cell model that is 1,381 of 25.1 million updates at 10 s sync steps.

Cells are put in tiers by their limit, in the manner of Sanders (2008): with `δ` the base step, tier `m ∈ {0, …, M − 1}` steps at `2^m δ`, and a cell sits in the highest tier its limit allows. A cell's tier exceeds no neighbour's by more than one. A face steps with the lower tier of its two cells. One cycle is `2^{M−1}` base steps; at base step `k` of a cycle, the faces of tier `m` with `k mod 2^m = 0` update, using the current levels, and move their volume `Q δt_m` at once. Tiers are assigned again at the start of every cycle, and `δ` is chosen then so that whole cycles end exactly at the next sync time. `M = 4` by default (OpenSWMM's default too; `--lts-levels`, 1 for a global step).

**Mass.** Each face transfer takes the same volume from one cell and gives it to the other, so the surface conserves mass exactly in exact arithmetic, whatever the tiers.

**Positivity.** Before the transfers of a base step, each cell's outgoing volume over the faces updating then is compared with what it holds; if it exceeds it, those outflows are scaled to it (as the explicit-outflow limiter of Section 4.2, without counting inflows). Levels never fall below a cell's lowest pixel.

### 3. Coupling: one network step per sync step, then the surface

A coupled run advances in **sync steps** `Δt_s`, the steps of the present coupled run: at most `--dt-max` and under the conduits' Courant limit (Section 4.4), landing on output and rule times as now. Each sync step is split in two, in sequence (Godunov splitting):

1. **The network step.** The network's implicit step (Sections 4 to 7), unchanged, on the nodes, conduits and structures, with every surface cell that a conduit or structure touches (a manhole's cell, a surface outfall's cell, an outflow point's or a normal-depth edge's cell) included as a volume with its own pixel volume function. Around each cell that exchanges with a network node, an **island** of surface cells is included too, with the faces between them: whole rings of face neighbours, at least two, until the island's plan area reaches 300 m² (`--island-area`). The exchanges are therefore solved exactly as now, implicitly and with their free and submerged regimes, and the water a manhole spills spreads over its island within the step. An island face's advection sees the faces beyond the island through their flows at the start of the step (`beyond`, Section 3.2). The cells' volumes change by exactly what crosses. Water cannot drain from a cell that does not hold it, and the step conserves mass as before.
2. **The surface step.** The explicit surface advances from those levels over `Δt_s` with its local time steps, its sources (rain, edge inflow) spread evenly over the sync step, and its fixed-head faces. The island faces keep the flows the network step gave them and move no water here; every other face, including those from an island to the rest of the surface, is explicit.

*Coupling error.* Within the network step an island cannot pass water to the cells around it, so a surcharging manhole raises its island further than it would, which throttles the exchange. The rise over one sync step is about `Q Δt_s / A_island`. Without islands (`--island-area 0`, one cell), the error grew as the cells shrank: at 5 s sync steps the worst manhole's root-mean-square depth difference from the implicit surface at 0.5 s was 0.019, 0.109 and 0.303 m on cells of 110, 27 and 7 m². With islands it is 0.015, 0.020 and 0.012 m (`docs/results/explicit-surface.md`). An island of one ring (the cell and its four neighbours) did not help: 0.037 m against 0.019 m without islands on the 110 m² cells, 0.095 against 0.109 m on the 27 m² cells. So two rings is the least.

*Why this split.* It keeps every exchange law and its regimes as they are (no explicit re-implementation of Section 7), it conserves mass exactly, and it cannot drain a dry cell. Solving the network once per sync step is OpenSWMM's arrangement too; the islands are Inundate's, to keep the exchange implicit where it is stiff.

### 4. Parallel execution (tried; not adopted yet)

The surface runs on one thread. A deterministic parallel version was built and measured on the small models (branch `experiment/explicit-threads`). Each base step had three data-parallel passes: faces (new `Q`, from the current levels), cells (outflow limiter), and cells again (gather the faces' transfers, then the level). Each pass was split into fixed contiguous blocks, with spin barriers between passes, and cycle planning was parallel too. Results were bit-identical at 1, 2 and 4 threads. It did not pay. On the 11,250-cell model, four threads took 2.81 s against 2.93 s for the serial surface, and the smaller models ran slower with threads. A base step there updates about 3,000 faces, so each thread's share of a pass (tens of microseconds) is close to the cost of a barrier. The gather form also visits each face from both of its cells, which makes it 20 to 25 % slower on one thread. To pay, threads need more work per synchronisation, for example subdomains that each advance a whole cycle and exchange only their boundary faces. That is the next design question. It matters for meshes of 10⁵ cells and more, not for these.

## How it is judged

On the small MeshKit models only (`scripts/small1d2d/`, plane_h20 first): wall time on an idle machine at equal thread counts against OpenSWMM 6 and the implicit surface, and manhole depth and exchange series against OpenSWMM and against the implicit surface run at 0.5 s steps. No Exton or Bellinge runs. Results go to `docs/results/explicit-surface.md`. The prototype becomes a candidate default only if it passes the Benchmark1D2D 2D and coupled cases in scope.

## References

- Bates, P. D., Horritt, M. S., & Fewtrell, T. J. (2010). A simple inertial formulation of the shallow water equations for efficient two-dimensional flood inundation modelling. *Journal of Hydrology*, 387, 33–45. doi:10.1016/j.jhydrol.2010.03.027
- de Almeida, G. A. M., Bates, P., Freer, J. E., & Souvignet, M. (2012). Improving the stability of a simple formulation of the shallow water equations for 2-D flood modeling. *Water Resources Research*, 48, W05528. doi:10.1029/2011WR011570
- de Almeida, G. A. M., & Bates, P. (2013). Applicability of the local inertial approximation of the shallow water equations to flood modeling. *Water Resources Research*, 49, 4833–4844. doi:10.1002/wrcr.20366
- Sanders, B. F. (2008). Integration of a shallow water model with a local time step. *Journal of Hydraulic Research*, 46(4), 466–475. doi:10.3826/jhr.2008.3243
