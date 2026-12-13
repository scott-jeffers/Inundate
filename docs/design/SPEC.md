# Inundate design spec (Stage 0 draft)

Status: **living spec**. Parts of Stages 1a, 1b, 2a and 2b are implemented; each section says what is implemented ("Stage … implementation", "measured") and what is planned. Section 12 records the decisions adopted so far, and Section 11 which stage exit criteria are met.

## 1. Principles

1. **One method for everything that holds water.** Pipes, manholes, storage units, open channels and 2D surface cells are all *volumes*. Conduit segments, 2D cell faces, weirs, orifices, pumps and manhole–surface connections are all *links*. A single mass-conservative system covers all of them at every time step, and its matrix is symmetric.
2. **Large time steps from the method, not from luck.** Gravity waves, friction and node storage are implicit; only advection is explicit. No gravity-wave (celerity) Courant limit applies.
3. **Mass conservation and non-negative depths by construction**, not by clipping or a mass-balance fix-up afterwards.
4. **Known, published methods.** This is the semi-implicit subgrid family of Casulli, Stelling and co-workers (Section 13), the approach used by 3Di and related codes. Inundate's contribution is an open, SWMM-compatible implementation that is verified case by case. It is **not** a new numerical method, and no document may claim one.
5. **Verification gate on every change** (Section 10).

## 2. Governing equations

### 2.1 1D: conduits and open channels

Saint-Venant equations for discharge `Q(x, t)` and water level `η(x, t)` in a channel of flow area `A(η, x)`:

    ∂A/∂t + ∂Q/∂x = q_lat
    ∂Q/∂t + ∂(Q²/A)/∂x + g A ∂η/∂x + g A S_f = 0,    S_f = n² Q |Q| / (A² R^{4/3})

A closed conduit's area saturates at its full area `A_full` above the crown. Pressurized flow is the limit in which `A` stops changing and `η` becomes the piezometric head. No Preissmann slot is needed (Casulli & Stelling 2013); see Section 3.3.

### 2.2 Nodes

Manholes, storage units and outfalls carry a storage volume `V_i(η_i)`, from the SWMM surface-area or storage curve. Continuity is `dV_i/dt = Σ (link flows in) + inflows`.

### 2.3 2D surface

Depth-integrated shallow-water equations for water level `η` and unit discharge `q = (q_x, q_y)` over bed `z_b(x, y)`:

    ∂η/∂t + ∇·q = r − f
    ∂q/∂t + ∇·(q ⊗ q / h) + g h ∇η + g n² q |q| / h^{7/3} = 0

`h = η − z_b`, `r` is rainfall and `f` infiltration. Dropping the advection term gives the local-inertial model; dropping inertia altogether gives the diffusion-wave model. Both are options of the same discretization (Section 4.3), not separate solvers.

## 3. Discretization in space

### 3.1 Volumes and links (staggered)

Unknowns sit on a staggered arrangement:

- **Water levels `η_i` on volumes:** a node, an interior point of a conduit (if a conduit is split), or a 2D cell.
- **Discharges `Q_j` on links:** a conduit segment, a 2D face, a structure, or a 1D–2D connection.

Each link `j` joins two volumes `l(j)` and `r(j)`. This is SWMM's link–node layout for the network, and the Arakawa C-grid for 2D, written as one graph.

**Conduit storage with one segment per conduit.** With no interior volume, a conduit's water is held by its two end junctions. Each end's volume function includes the conduit's own volume function over half its length, measured from the conduit's invert at that end. This matches EPA SWMM, which gives each node half the surface area of every connected conduit. It also keeps every junction's volume function a sum of functions that already have the convex split of Section 5.2.1.

**Link flow area (Stage 1a, measured).** A link is dry when its upwind end is dry. Otherwise its flow area and hydraulic radius at time `n` are taken at the mean of its two end depths, each end's level above that end's invert. Uniform and fully surcharged flow come out exact either way (Benchmark1D2D A1D-001 to 1e-6 m, A1D-002 to 1e-7 m). The choice was settled on A1D-005, the gradually varied backwater case: its worst manhole depth error against the reference was

| Flow area from | Without advection | With advection (Section 4.3) |
| :--- | :--- | :--- |
| upwind end depth | 24.35 mm | 7.87 mm |
| **mean of end depths** | 17.44 mm | **0.30 mm** |

**Supercritical conduits are governed from upstream (measured).** The mean of the end depths is centred: each junction's depth sets the area of the conduits on both sides of it. Supercritical flow carries no information upstream, and the centred area let it: a steep chain of equal pipes never settled, its junction depths alternating high and low without end, and on Exton_2D junction T35-009 (6 % reach downstream) emptied every third step while OpenSWMM held 0.42 m there. So a conduit's depth is moved towards its upstream end's as the flow entering it turns supercritical:

- `h = h_up + ρ (h̄ − h_up)`, `h̄` the mean of the end depths and `h_up` the depth at the upstream end by the direction of the time-`n` flow. The flow area, hydraulic radius, velocity and advection of the step, and the Courant limit (Section 4.4), are taken at `h`.
- `ρ` is EPA SWMM's inertial-damping weight (Section 4.3), 1 at `Fr ≤ 1/2`, `2 (1 − Fr)` up to 1 and 0 above, at the Froude number of the water arriving at the upstream end: `Fr = u / √(g A_up / T_up)`, with the upstream end's area and width and `u = min(u_in, |Q| / A_up)`. `u_in` is the upstream volume's arrival speed at time `n`: the speed of the conduits flowing into it, weighted by their flows, each over its area at the mean of its end depths; zero where none flows in, and at a fixed head. Subcritical flow keeps the mean.
- *Why the arriving water's speed.* Still water (a pond, or a manhole fed only from the surface) arrives at no speed: the conduit it feeds keeps the mean. Weighting by the conduit's own speed (`|Q| / A_up`, the rule first merged) held a pond above a steep pipe near the pipe's normal depth, 61 to 65 % below the exact level, the critical entrance energy; with the mean it stands 25 to 31 % below it, as before the weighting (`docs/results/steep-entrance.md`). That remaining gap was the entrance, below. In a uniform chain the arriving speed is the conduit's own, so the chain stays exact.
- The pressure area is weighted the same way, `Ā_up + ρ (Ā − A_up)`, with `Ā` the conservative area below and `A_up` the upstream end's area, `ρ` and the upstream end fixed from time `n` for every pass of the step. The pass test (Section 4.2) compares like with like: the weighted area at the new levels against the weighted area used.
- No weighting where the upstream end is full (a closed conduit's pressurized end has no free surface), the flow is zero, or the upstream end is dry. EPA SWMM 5 (`dwflow.c`) weights only conduits not full at both ends, only for positive flow falling in head.
- *Why at the upstream end, not at the mean depth (EPA SWMM's).* Across a jump the mean of two unlike ends is no state of the flow. On the pressurization front below, the conduit at the bore's toe (ends 0.988 m and 0.884 m deep in a 1 m pipe) had `Fr = 0.79` at the mean and 0.51 at its upstream end. Weighting at the mean's Froude number broke the conservative pressure term there and moved the flow behind the front from 0.22 % low to 0.37 % high. At the upstream end's it stays 0.22 % low. On a uniform chain the two are the same.
- *Measured* (`docs/results/steep-conduits.md`). On ten 1 m pipes at 5 % carrying 0.15 and 0.5 m³/s, the chain stops moving and every junction three or more above the outfall stands within 1.1 × 10⁻⁶ m of normal depth, the outfall's drawdown falling about a hundredfold at each junction upstream (test `steep_chain_settles_at_normal_depth`); with the mean it never settles. On Exton_2D for 2 hours, the mean node-depth difference from OpenSWMM fell from 0.083, 0.067 and 0.052 m to 0.053, 0.034 and 0.036 m at 1 h, 1.5 h and 1 h 55 min (0.048, 0.029 and 0.033 m with the conduit's own speed). A1D-005 is unchanged to 2 × 10⁻¹⁰ m. `--mean-areas` restores the mean everywhere, for comparison, and the SWMM 5 compatibility mode (Section 8) keeps it: it runs EPA SWMM's fixed routing step, which the weighted, faster conduits could exceed (`extran1.inp` at 10 s, Courant number 1.037).

**Entrance energy (measured; off by default until it is implicit, `--entrance` or `StepOptions::entrance_energy`).** Still water that enters a conduit accelerates, and its level drops by the velocity head across the entrance: the conduit's upstream end is not at its node's level. Without this a pond above a steep pipe stood 25 to 31 % below its exact level, and every surface-fed manhole stood a velocity head too low.

- *Where.* At the upstream end, by the direction of the time-`n` flow, of a conduit whose node holds still water: a volume no conduit flows into (a pond, a storage unit, a manhole fed from the surface or by a structure). Not at a fixed head, not on a culvert (its inlet control takes its place, Section 6.1), and only under upwind advection with full momentum. A node fed by conduits passes their momentum flux on (Section 4.3) and has no entrance.
- *The entrance depth.* `y_e` has the node's specific energy for the flow: `y_e + Q² / (2 g A(y_e)²) = E`, `E` the node's depth above the conduit's invert, on the subcritical branch (bisection on `[y_c, E]`). Above full depth the area is full, so the drop stays the full pipe's velocity head and is continuous through the crown. Below the critical energy there is no root; the entrance stands at critical depth.
- *Capacity.* The entrance passes at most `Q_c(E) = max_y A(y) √(2g(E − y))`, the critical flow for the node's energy (`section::entrance_capacity`: a 64-depth scan to the lesser of `E` and full depth, then golden-section search). Where the flow at time-`n` levels would exceed it, the conduit's flow is the tangent `Q_c(E) + dQ_c/dE · Δη_up` with `dQ_c/dE = g A_c / u_c`, implicit in the upstream level. Such a conduit has no pressure term, so the pass test (Section 4.2) has nothing to refresh for it.
- *In the momentum equation.* The drop `δ = h_up − y_e` is fixed from time `n`. It lowers the upstream end in the conduit's depth and pressure area (the pass test applies it the same way), it adds `g Δt A_p δ / L` against the flow, and the upstream momentum flux is the conduit's own. Past the entrance the water moves at the conduit's own speed, so the Froude weighting above uses `Q / A(y_e)`. The node fluxes and the Courant limit are computed with the drops, and a conduit reports the depth it uses.
- *Measured.* Exact against independent bisection: the pond above a steep pipe at the critical entrance energy within 1e-10 m (0.1, 0.3, 0.6 m³/s), the pond above a mild pipe at `y_n + u_n²/2g` within 1e-6 m, A1D-001's and the steep chain's inflow junctions at the normal-flow and critical energies, A1D-002's inflow manhole at the grade line plus the full pipe's velocity head to 1e-7 m. A 5 × 3 ft box without a culvert code, carrying 150 cfs from a pond, stands at its critical entrance energy, 4.554 ft (0.04 mm from exact), against EPA SWMM's 1.82 ft; the HDS-5 rating with the inlet's losses stands at 5.87 ft. The SWMM 5 compatibility mode (Section 8) has none.
- *Why off by default.* The drop and the capacity are decided once per step from time-`n` levels, outside the implicit solve. That costs 1.4 times the wall time on Exton_2D and 1.7 on Bellinge E3; a capacity decision flips in 28 % of steps, mostly on trickles (`docs/results/entrance-energy.md`). Next: evaluate both at the new levels inside the Newton iteration (Section 5.2), the capacity a smooth part of the flow law rather than a switch.
- *Not yet.* No entrance loss coefficient (EPA SWMM's `[LOSSES]` entry loss would multiply the velocity head). A node with both conduit inflow and surface inflow has no entrance: the water arriving by conduit carries its speed in.

### 3.2 Subgrid geometry

Each volume has a **volume function** `V_i(η)`. Each link has a **wet cross-section** `A_j(η)` and a hydraulic radius.

- **For 2D cells,** both are computed from a fine terrain grid (pixels) inside a coarser computational cell: `V_i(η) = Σ_pixels max(0, η − z_p) · a_p`. Face areas are computed from the pixels along the face. **Planned, not implemented:** the conveyance treatment of Volp et al. (2013), which integrates conveyance across the face so that a face whose pixels have different depths conveys as the sum of its strips. Stage 2a uses one hydraulic radius per face (below), which under-states conveyance on such faces (issue #17). See Casulli (2009), Casulli & Stelling (2011) and Casulli (2019).
- **Speed and fidelity.** Coarse cells keep the solve small, while the pixels keep the terrain detail in storage and conveyance.
- **Shape of the 2D volume function.** For a 2D cell, `V_i` is piecewise linear, non-decreasing and convex.

**Stage 2a implementation (Cartesian).** `inundate-mesh` builds a grid of square cells of side `dx`, each with `sub × sub` pixels sampled from a bed function at their centres.
- **Faces:** each face between neighbours has `sub` pixel segments of width `dx/sub`. A segment's level is the higher of the two pixels that meet across it, so a ridge narrower than a cell still blocks flow.
- **Flow area:** a face's flow area is taken at the higher of its two cells' levels (as in Bates et al.'s local inertial scheme). The face is dry when its upwind cell's level does not reach it.
- **Friction:** one hydraulic radius per face, `R = A / W`, the flow area over the wet width, in the implicit friction factor of Section 4.1. This is exact for a face of uniform depth (flat or planar beds, as in every current benchmark case) and under-states conveyance where the depth varies along the face; the Volp et al. treatment above replaces it.
- **Edges:** a wall by default (no face, no flux). Surface models (`inundate couple` with or without a network) can also set each edge to:
  - `normal_depth`: a clipped Manning outflow per edge cell (Section 7);
  - `unit_inflow` (`q`, m²/s): sources of `q Δx` on the edge cells;
  - `inflow` (a hydrograph of total flow, optionally over a `span` of the edge): shared equally by the edge cells whose centres lie in the span, with the exact mean over each step;
  - `level` or `depth`: a face, half a cell long, from each edge cell to the held level.
- **Beds:** flat, plane, cone, or a profile along x; an initial level, depth or level profile along x, and an initial unit discharge on every face.
- **Strips:** a model one cell wide (walls along its sides) runs 1D free-surface cases with the 2D faces, and writes the 1D contract with discharge per metre of width.

Unstructured meshes, DEM input and boundary conditions on the 2D domain come later.

### 3.3 Conduit geometry and pressurization

Conduit cross-section functions (area, top width, hydraulic radius against depth) are exact formulas where they exist, for example the circular section. Otherwise they are SWMM's shape tables, reproduced to match EPA SWMM 5.

- **Volume function of a closed conduit:** `V(η) = L · A(η)` is non-decreasing. It is constant above the crown and is **not** convex: for a circle it is convex in the lower half and concave in the upper half.
- **How pressurization is handled:** by the nested Newton method (Section 5.2), which handles exactly this case. It needs neither a slot nor regime switching.
- **Evaluating the circle.** With `s = √(h/d)` and `c = √((d − h)/d)`, `A = d² (θ − sin θ)/8` with `θ = 4 asin s` and `sin θ = 4 s c (1 − 2 s²)`, and `T = 2 d s c`: one `asin` and two square roots give both (`c` from `d − h`, which is exact near the crown). The `asin` is our own (`asin_unit`, ported from FreeBSD's `e_asin.c` via the Rust `libm` crate, with Sun's notice): the platform's, through its wrapper, was 12.8 % of the Drexel run's instructions. Ours drops the sign, NaN and error handling that `0 ≤ s < 1` never needs, and is the same on every platform. Against 200-bit references it is within 0.81 ulp, against 0.51 for glibc's, and it returns glibc's value at 95 % of points. Drexel's instructions fall 6.7 %, and depths move by at most 17 µm, while dry pipes first fill (`docs/results/circle-asin.md`). The mean area over a depth interval (Section 4.2) is closed-form on long intervals; on a short one whose distance from the invert and the crown is at least 50 times its length, one 8-point Gauss–Legendre rule is exact to rounding, since `A` is analytic there. Critical depth (`q² T = g A³`) is found by Newton's method on `q² T − g A³`, safeguarded by a bracket and started from the small-flow limit `(9 q²/(8 g d))^{1/4}`, to rounding. Other sections keep Brent's method in `ln h`. Over 120,000 diameters and flows (10⁻¹⁶ to 10² m³/s), the circle's critical depth agrees with Brent's to 3.6 × 10⁻¹³ of itself. These replaced `sin θ`, an adaptive quadrature and Brent's method in `ln h` on circles, and took the Drexel_Campus run from 8.6 s to 5.5 s, moving results far less than the time step does (`docs/results/drexel-circle-geometry.md`).

**EPA SWMM's other shapes** (`inundate-geom`, `shape.rs`; checked against EPA SWMM 5.2.4's own `xsect.c` at 101 depths of 22 sections, `crates/inundate-geom/tests/swmm_shapes.rs`):

- **Exact geometry** for the shapes that have it: `TRIANGULAR` (a trapezoid with no bottom), `RECT_TRIANGULAR`, `RECT_ROUND`, `MODBASKETHANDLE`, `FILLED_CIRCULAR`, `PARABOLIC` and `POWER`. Areas are EPA SWMM's to rounding, except `FILLED_CIRCULAR`, where EPA SWMM interpolates its circle tables (2.2 × 10⁻³ of the full area). Wetted perimeters are exact: the power-law arc by Gauss–Legendre quadrature to 3 × 10⁻⁸ (EPA SWMM sums 50 chords, 1.3 × 10⁻⁴ off). A closed shape's lid counts only when it is full, as for `RECT_CLOSED`; EPA SWMM instead ramps the lid in above 98 % of the full area for `RECT_TRIANGULAR` and `RECT_ROUND`.
- **Tabulated shapes** have no closed form: `EGG`, `HORSESHOE`, `GOTHIC`, `CATENARY`, `SEMIELLIPTICAL`, `BASKETHANDLE`, `SEMICIRCULAR`, `HORIZ_ELLIPSE`, `VERT_ELLIPSE` and `ARCH` *are* EPA SWMM's tables (`xsect.dat`, transcribed by `scripts/port_xsect_tables.py`), with its full areas and radii, standard ellipse and arch sizes by size code, and its interpolation (`lookup`, quadratic over the first two intervals; `invLookup`). Areas, hydraulic radii and widths agree with EPA SWMM's to 4 × 10⁻¹⁶.
- **`CUSTOM`** (a `SHAPE` curve of width against depth, both over the full height): exact geometry of the curve's polyline. Area is the integral of the piecewise-linear width; the wetted perimeter is the bottom width, the two sides of each segment and any ledge, with the lid only when full. EPA SWMM instead samples area and hydraulic radius at 51 depths (`shape.c`, `computeShapeTables`) and interpolates them (`lookup`). As in EPA SWMM, a curve that starts above depth 0 starts from zero width at 0, and one that ends below full keeps its last width. Where a segment crosses full, Inundate cuts the polyline there, while EPA SWMM moves the point above full down to it, changing the shape below. Against a port of EPA SWMM's own computation (`docs/results/inp-custom-shapes.md`), areas agree to 6 × 10⁻⁴ of the full area. Hydraulic radii agree to 9 × 10⁻³ of the full radius below 97 % of full depth. They differ by up to 14 % of it in the last 2 %, where EPA SWMM's table ramps the lid in, as for `RECT_TRIANGULAR` above.
- **`IRREGULAR`** (a natural channel on a `[TRANSECTS]` station-elevation profile, read in EPA SWMM's HEC-2 layout: `NC` Manning's n, `X1` banks, meander, station factor and elevation offset, `GR` points). As in EPA SWMM (`transect.c`), vertical walls rise at both ends to the highest point, the section is open and full at that height, and the channel's n times the square root of the meander factor is the conduit's n (`link.c`, `conduit_validate`). Area, top width and wetted length are exact for the polyline at any depth, where EPA SWMM tabulates them at 51 depths. Between two consecutive station depths the top width is linear in depth, so the area is a quadratic, stored once per station depth (the area there, the width and its slope) and evaluated exactly in constant time. The pressure area's integral `I(h_r) − I(h_l)` (Section 4.2) is then a sum of cubic pieces in closed form, not a quadrature. This agrees with the slice-by-slice polyline to round-off (test `transect_tables_match_its_slices`). On Exton_2D it halved the instructions of a step (`docs/results/transect-tables.md`). The flow is split into subsections, each a run of wet slices that ends at a station at or above the water or at a bank where n changes. Its conveyance is `K = Σ (1/n_i) A_i (A_i/P_i)^(2/3)`, and the section's hydraulic radius is the one that gives `K` with the conduit's n, `R = (K n / A)^(3/2)`, as in EPA SWMM; the reported wetted perimeter is `A/R`. Two differences from EPA SWMM: a bank that falls between two stations becomes a station, so the overbank n starts exactly there (EPA SWMM splits only at a station equal to the bank, and otherwise gives a whole subsection the n of its last slice); and each slice takes the n of the zone it lies in. Checked (`crates/inundate-io/tests/swmm/transects.inp`, `docs/results/inp-transects.md`): a transect trapezoid gives the `TRAPEZOIDAL` conduit's depth to 1e-9 ft, and compound channels with and without a meander factor reach the normal depth of their summed conveyances to 0.01 ft.
- **Barrels.** A conduit of `N` identical barrels (EPA SWMM's `[XSECTIONS]` barrels field) is one link whose section is `N` copies of one barrel's: its area, wetted perimeter, free-surface width, pressure area and volume function are `N` times one barrel's. The hydraulic radius, velocity, hydraulic depth and critical depth are then those of one barrel carrying `Q/N`, so the momentum equation is one barrel's with every flow and area multiplied by `N`, which is EPA SWMM's own treatment (`dwflow.c`, per-barrel flow, then `dqdh`, volume and flow times the barrels; `dynwave.c`, end surface areas times the barrels). The barrels share their end nodes and levels, so they cannot carry different flows. As in EPA SWMM, the count is read for conduits only, and not for `IRREGULAR` sections. On a steady deck of pairs, one barrel against three or two barrels at three or two times the inflow (`crates/inundate-io/tests/swmm/barrels.inp`), each pair's levels agree to 10⁻⁹ ft, free-surface and surcharged (`docs/results/inp-barrels.md`).
- **Two widths.** The volume function's slope is the exact derivative of the area, `L dA/dh`, so storage and surface area agree. For a tabulated shape that is piecewise constant (or linear) between table entries. The free-surface width used for the Froude number and critical depth is EPA SWMM's width table, a pointwise value.
- **Convex split for any width.** A shape's width need not rise and then fall (a table's need not be unimodal). The split is the Jordan decomposition of the width: `p` collects every rise of `W` (slopes and jumps), `q` every fall, so `p − q = W` and both are non-decreasing. On each piece between knots, where `W` is monotone and smooth, `P` and `Q` follow exactly from `A(h)`; above full, `W = 0` and the fall joins `q`. For a width that rises and then falls this is the running-maximum split of Section 5.2.1. Random instances of every shape pass the solver's hypotheses (`crates/inundate-geom/tests/properties.rs`).
- **Two EPA SWMM 5.2.4 defects, documented and not reproduced** (spec 8, part 3):
  - `RECT_ROUND`: within the bottom arc, `rect_round_getRofY` returns `r (1 − sin θ) / (2θ)` instead of the segment's `r (1 − sin θ / θ) / 2`. The radius falls as the depth rises (1.14 ft at 0.03 ft deep, against 0.020 ft), and dynamic-wave friction uses it (`dwflow.c`, `getHydRad`).
  - `FILLED_CIRCULAR`: `xsect_setParams` takes the sediment surface's width from `xsect_getWofY(yBot)`, which adds `yBot` again, so every wetted perimeter is off by a constant (+0.47 ft for a 3 ft pipe filled 0.5 ft, −0.43 ft filled 2 ft). At 4 cfs in the steady test deck, EPA SWMM's upstream depth is twice Inundate's.

### 3.4 Well-posedness condition

Every connected region of pressurized volumes must touch at least one of:
- a volume with positive storage (a manhole surface area or a free surface);
- a fixed-head boundary.

Otherwise the head in that region is not determined. EPA SWMM enforces a minimum nodal surface area for a related reason. The input checker will enforce this condition, and it is a Lean target (Section 10.2).

## 4. Discretization in time

### 4.1 Semi-implicit θ-method

With `θ ∈ [1/2, 1]`, the momentum equation of link `j` is advanced as

    Q_j^{n+1} = G_j^n − θ Δt c_j (η_{r(j)}^{n+1} − η_{l(j)}^{n+1}),
    c_j = g A_j^n / (L_j (1 + Δt γ_j^n)),    γ_j^n = g n² |u_j^n| / (R_j^n)^{4/3}

- `G_j^n` collects the explicit terms (advection, and the `(1 − θ)` part of the gradient), divided by `1 + Δt γ_j^n`.
- Friction is implicit through the factor `1 + Δt γ`, so it never makes the step unstable.
- Wetted areas are taken at time level `n`; a dry face has `c_j = 0`. The exception is a conduit's pressure area, below.
- **A conduit passes water only over its higher end.** In a step whose time-`n` levels are both at or below the invert of the conduit's higher end (node invert plus offset), the conduit is dry: `c_j = 0` and no flow. No water can leave a pipe over a lip that no level reaches, while the level difference of its two nodes would otherwise drive a flow up the pipe and out over the lip. Measured (`docs/results/conduit-lip.md`): on Bellinge E3, 1,127 m³ left conduits over such lips (E6: 345 m³), and EPA SWMM moved none. Basin G72R83B drained through its overflow pipe, whose outlet is 1.76 m up, and filled a chain of five manholes that stay dry in EPA SWMM. The test `a_rising_pipe_passes_nothing_below_its_lip` filled an empty manhole to 1.47 m over a 1.5 m lip from a basin 1 m deep.
- **Conduit pressure area (conservative pressure term).** In `c_j` and in the `(1 − θ)` part of `G_j`, a conduit's area is `Ā_j = (I(h_r) − I(h_l)) / (h_r − h_l)`, not its area at the mean depth. `I(h) = ∫₀ʰ A dy` is the hydrostatic force over `ρ g`, and `h_l`, `h_r` are the end depths at the `θ`-weighted levels of the step, `θ η^{n+1} + (1 − θ) η^n`. Above full depth `A` is the full area, so a surcharged end's force is `I(D) + A_full (h − D)`. With equal depths, `Ā` is the area there.
  - *Why.* `g Ā Δη` is then exactly `g ΔI`, the difference of the hydrostatic forces, so the pressure terms of a chain of conduits telescope. Momentum is conserved across a jump, which is what fixes a bore's or a pressurization front's speed. With areas at time `n`, momentum leaked each time a node filled. The pressure under the front jumped within the step, but it acted on the area the conduit had before. On a frictionless pipe filled from a fixed head, the flow behind the front was 6 % low with EPA SWMM's inertial damping off, and it did not converge, because the problem is self-similar: a finer grid gives the same solution at a later time (`docs/results/stage1b-pressurization-front.md`).
  - *Solution.* The levels are not known until the step is solved. The step is solved with `Ā` at the time-`n` levels, then again with `Ā` at the levels found, until no conduit's `Ā` would change by more than `3 × 10⁻³` of its full area (at most 8 re-solves). Each re-solve starts from time `n`, so mass conservation and the solver's guarantees are those of a single solve. Only its Newton iteration starts from the previous pass's levels, in volumes that pass left holding water. The same holds within a pass: pass B of free structures (Section 6.1) and a one-way re-solve start Newton from the solve before them (an empty volume keeps its time-`n` level, which an isolated empty volume keeps as its solution). This is a starting guess, not a change to the system, so results change only within the solver tolerance. On the Bellinge fast-loop snapshots it cut the linear solves by 17 to 20 % (`docs/results/resolve-start.md`). Steps report their re-solves.
  - *Tolerance and cost.* On the front, this tolerance moves the flow by 4 × 10⁻⁴ from the converged iteration, below the scheme's own error there (2 × 10⁻³ from the exact solution). The run time rises by 2 to 11 % on the Benchmark1D2D cases and by 32 % on EXTRAN, which has the most re-solves. At 10⁻³ the rise was 37 % on EXTRAN; at 10⁻² it was 19 %, with the front flow 2 × 10⁻³ from the converged iteration.
  - *Supercritical conduits.* Where the flow entering a conduit is supercritical, its pressure area is moved towards the upstream end's area by the weight of Section 3.1. The pressure term is then no longer exactly `g ΔI` in that conduit; it is in every conduit with subcritical inflow, and so across a bore (Section 3.1, *Why the upstream end's Froude number*).
  - EPA SWMM 5's compatibility mode (Section 8) keeps EPA SWMM's own terms. 2D faces keep the area at the higher level (Section 4.3).
- A face that is dry at time `n` carries no flow in the step, explicit part included. Its old flow is treated as zero, the same at both ends, so mass is still conserved. A volume isolated by dry faces then receives no explicit flux.
- **Choice of `θ` (Stage 1a finding).** Before the explicit-outflow limiter of Section 4.2 existed, `θ < 1` failed under wetting and drying. The explicit `(1 − θ) Q^n` part could demand water that a drying volume no longer held. The implicit part then pulled that volume's level far below its bed and drove large spurious flows, while mass stayed conserved, so a mass check did not reveal it. The `theta_sweep` test (seed 4242, 200 random networks of 300 steps each, local inertial) measured, without the limiter:

  | `θ` | max step 60 s: failures, levels > 100 m below bed, max \|Q\| | max step 600 s |
  | :--- | :--- | :--- |
  | 0.5 | 2, 109, 17 442 m³/s | 3, 94, 75 101 m³/s |
  | 0.55 | 0, 31, 10 564 m³/s | 0, 3, 5 219 m³/s |
  | 0.6 | 0, 3, 544 m³/s | 0, 0, 0.83 m³/s |
  | 0.75 | 1, 1, 642 m³/s | 0, 0, 0.83 m³/s |
  | 1 | 0, 0, 0.83 m³/s | 0, 0, 0.83 m³/s |

  With the limiter, the same sweep has **no failures and no levels below the bed** for every `θ` from 0.5 to 1, for both momentum models (full momentum under its Courant limit). Run it with `cargo test --release -p inundate-hydraulics --test step -- --ignored --nocapture`. The largest flows are now 0.83 to 1.8 m³/s, except one full-momentum run at `θ = 1` with 7.95 m³/s. That is plausibly a real transient: the networks start with up to 4.5 m of head difference across 1.5 m pipes.

  **`θ` from 0.7 to 1 is supported (option `theta`, CLI `--theta T`); 1 stays the default.** Values from 1/2 to 0.7 stay behind the research flag (`experimental_theta`). The owner's decision of 2026-12-09 was 0.55 to 1, subject to this evidence; the range was narrowed when 0.55 failed the gate. Measured (`docs/results/stage2a-theta.md`) with full momentum and Stelling–Duinmeijer faces:
  - **Stability.** On A1F-040 (subcritical flow over a bump, 300 s), `θ = 0.55` and 0.6 go unstable: depths reach 3.9 and 2.7 m against 2.0 m. From 0.7 up, the steady state matches `θ = 1` to 1e-9 m. At 0.55 the gate also fails EXTRAN by more (46 % against 25 %).
  - **Damping.** Lower `θ` damps waves less. On Thacker's bowl after ten periods at wave Courant number 0.22, the depth error is 9.7e-4 m at `θ = 0.7` against 1.8e-3 m at 1, and 4.7e-4 m at 0.55.
  - **Order.** The time error stays first order for every `θ`, with full momentum and local inertial alike: the coefficients (flow areas, friction) and the advection are taken at time `n`, so lowering `θ` changes the error constant, not the order.
  - **Step size.** Because less is damped, velocities stay larger and the advective Courant limit binds at shorter steps.
  - **Gate at `θ = 0.7`:** 13/13 expected passes, EA4 included. EXTRAN's worst peak depth is 34 % against 25 % at `θ = 1`.

### 4.2 The system for the water levels

Continuity of volume `i`, with `s_ij = ±1` for links into or out of `i`, is

    V_i(η_i^{n+1}) = V_i(η_i^n) + Δt [ Σ_j s_ij (θ Q_j^{n+1} + (1 − θ) Q_j^n) + P_i ]

Substituting the momentum update gives one **mildly nonlinear system**:

    V(η) + T η = b

- **The matrix `T`:**
  - Entries: `T_ii = θ² Δt² Σ_j c_j` and `T_ik = −θ² Δt² c_j` for each link joining `i` and `k`.
  - Properties: symmetric, positive semi-definite, with non-positive off-diagonals (a Stieltjes matrix). Each fixed-head boundary makes it positive definite on its connected component.
- **Mass conservation:** because `V` is evaluated exactly, the solution conserves mass to the tolerance of the nonlinear solve (Section 5). That tolerance is reported every step.

#### Explicit-outflow limiter

Every explicit part of a link's flux, `θ Δt G_j + (1 − θ) Δt Q_j^n`, is checked against the volume it leaves. If a volume's explicit outflows add up to more than it holds at time `n` (plus its own inflow over the step), each of those outflows is scaled by `available / outflow`. The scaled flux is used at both ends of the link and in the new discharge, so mass is conserved exactly. This removes the failure behind the `θ < 1` and advection blow-ups described in Sections 4.1 and 4.3: an explicit term can no longer ask a volume for water it does not have. Each step reports how many links were limited.

A structure on its tangent (Section 6.1) is the exception. Its `G = Q^n − k (η_l^n − η_r^n)` is not a flow: for a law convex in its head it can be several times the flow and of the other sign. A reversed head rating with `b = 1.66` had `G = +31.8 m³/s` against a flow of −2.2 m³/s. Scaling that `G` scaled the wrong volume and the wrong amount, and the step moved 32.6 m³ where the law allowed 16.2. So a tangent structure's explicit outflow is its flow, `Δt Q^n`. The limiter scales that and keeps the restoring part `k Δ(η_l − η_r)` whole.

### 4.3 Advection and the model hierarchy

`G_j^n` is explicit. There are three options, all in the same framework:

1. **Full momentum.**
   - **Target:** the momentum-conservative scheme of Stelling & Duinmeijer (2003), which gives correct jump conditions in rapidly varied flow (hydraulic jumps, bores). Its Courant limit is on flow velocity only, `|u| Δt / Δx ≤ 1`, not on wave celerity.
   - **Conduits (Stage 1b): momentum-conservative upwind form, the default (`conduit_advection = Upwind`).** As for 2D faces under the damped scheme below, a conduit's advection is the difference of the momentum fluxes at its two nodes, `Δt σ (F_to − F_from) / L`.
     - **No damping: advection is kept at every Froude number (`σ = 1`).** EPA SWMM's partial inertial damping (`σ` below, `INERTIAL_DAMPING PARTIAL`) switches advection off at Froude 1 and above. What is left there is the local inertial equation, which de Almeida and Bates (2013) find applicable only at low Froude numbers, and which oscillated in supercritical pipes here. With the upwind node fluxes, advection needs no damping. Measured (`docs/results/conduit-full-advection.md`): on a steep chain of 0.6 m pipes carrying a steady 0.27 m³/s at Froude 1.5 to 2 (`crates/inundate-io/tests/decks/supercritical_chain.inp`), damped flows swung between 0.001 and 0.65 m³/s and full advection is steady to the digit. On Bellinge storms E3, E6 and E7, the manholes whose depth zig-zagged (at least ten reversals of more than 5 cm between 1-minute reports) fell from 81, 25 and 38 to 6, 4 and 6, the rest being pump wet wells. A file's `INERTIAL_DAMPING` applies only in the SWMM 5 compatibility mode (Section 8); `--partial-damping` turns the damping on in the core engine, for comparison.
     - Each conduit's speed is its flow over the larger of its area at the mean of its end depths and its area at critical depth: as at the ends of the Stage 1a form, a conduit passes its flow at no less than critical depth.
     - **Where a conduit feeds its node, `F` is its own `Q |u|`:** the flux leaving a conduit is carried by its own water, at its own speed.
     - **Where a conduit drains a node that conduits feed, `F` is its share of the feeders' flux.** The node's flux is `F_n = Σ Q_k |u_k|` over the feeding conduits. A draining conduit takes `F_n |Q| / Q_out`, at most `F_n`. `Q_out` is the flow that leaves the node through conduits and through structures (weirs, orifices, outlets, pumps and flooding overflows), each at time `n`. A structure carries no momentum flux itself: its share of `F_n` leaves the conduit network with its water.
     - **Conservation.** The fluxes leaving the feeders sum to `F_n`. The drains take `F_n` less the structures' share. On a node with one feeder, one draining conduit and no structure, the two conduits share one flux, `Q_in |u|`: the chain telescopes, and the pressurization front of `a_pressurization_front_conserves_momentum` keeps its jump condition.
     - **Why (measured, `docs/results/node-flux-feeders.md`).** This replaces two earlier forms. In the first, every conduit at a node took the node's whole `F = Q̄ |u|`, with `Q̄` the mean of the flows in and out through conduits. A branch carrying no flow then received the sewer's through-flow momentum: on Bellinge E6 this stacked water 2.3 m deep in dead-end manhole G72F111 (`node-flux-share.md`). In the second (PR 69), each conduit took the share of `F` that its flow was of its side's flow. A feeder then left the node at the flow-weighted speed of all feeders, and `Q̄` left out the water leaving over weirs. On Bellinge E3, a 4.13 m, 0.2 m pipe ran at up to 7.7 m/s into storage G80F66Y, whose other feeder is a slow 0.8 m pipe and whose outflow is mostly over two weirs. At that end it was charged about a third of its own momentum flux (0.56 of 1.86 m⁴/s² at 10.98 h), and it accelerated against a rising head. Manhole G80F310 at its far end emptied from 2.3 m to 0.02 m in 15 s and refilled, again and again. EPA SWMM is smooth there.
     - At a node that no conduit feeds (a source), and at a head boundary, `F` is the conduit's own `Q |u|`.
     - Advection is off when either end is dry, and on a conduit whose mean depth is under 1e-8 m (`SD_FILM_DEPTH`, as for 2D faces), which also carries no speed into its nodes' fluxes. On a filling chain (A1D-001 from dry, 0.15 m³/s), a conduit 1e-12 m deep at the wetting front otherwise received its upstream node's flux, reached 10 m/s, and broke the Courant limit. `σ` is the damping factor below.
     - **Why (measured, `docs/results/stage1b-conduit-upwind.md`).** The Stage 1a form below is a centred difference along a chain of conduits. On a split conduit carrying steady flow at Froude 0.75 to 1.3 without damping (`INERTIAL_DAMPING NONE`), its flow oscillated between about half and 1.6 times the inflow. This was EXTRAN Example 1's outfall channel, which the case's 15-minute report step had hidden. The upwind form is steady, at normal depth, in every case tried. On EXTRAN it brings the default engine's worst peak against EPA SWMM 5.2.4 from +63 % to 12 %. At junction 81309, where the two still differ by 10 %, it agrees with an independent backwater calculation (2.80 ft) and EPA SWMM does not (3.1 ft).
     - **Cost.** Upwinding is first order in space. On A1D-005, whose 50 m pipes carry an M1 profile, the depth error rises from 0.30 mm to 0.59 mm in the unit test (0.66 mm in the benchmark run, whose start and time step differ), against a 20 mm tolerance.
   - **Stage 1a form (`conduit_advection = EndAreas`, CLI `--end-area-advection`), kept for comparison:** `Δt σ (Q²/A_to − Q²/A_from) / L`, with the end areas at time `n`, and no advection on a conduit whose mean depth is under `SD_FILM_DEPTH`, as in the upwind form. The factor `σ` is EPA SWMM's partial inertial damping (Rossman 2017): 1 for `Fr ≤ 1/2`, `2 (1 − Fr)` up to `Fr = 1`, and 0 above. It applies to either form only with `--partial-damping` or in the SWMM 5 compatibility mode; otherwise `σ = 1`. An end shallower than the flow's critical depth (`Q² T ≥ g A³`) takes the area at critical depth: the flow passes such an end at critical depth (a free overfall, or inlet control), so the momentum flux there is at most `Q²/A_c`. Without this floor, `Q²/A` is unbounded as an end's depth goes to zero. Measured (`docs/results/stage1b-conduit-dry-end.md`): it held a pipe's backflow out of a 75 m² storage 1 mm deep, which stayed dry for 45 minutes while EPA SWMM filled it. EPA SWMM 5 sets critical depth at such ends only where the conduit is offset (`dwflow.c`).
   - **Test results:** with the explicit-outflow limiter, this form passes the random-network tests and gives 0.30 mm on A1D-005.
   - **What it does not do:** it does not resolve hydraulic jumps, whose position the upwind form captures only to within a conduit. Replacing it with Stelling & Duinmeijer is Stage 1b work, gated on the Bélanger and SWASHES cases.
   - **Without the limiter,** this advection blew up on one random network, with flows reaching 10⁸ m³/s. Damping alone did not prevent it.
   - **2D faces, damped scheme (Stage 2a; now the option `face_advection = Damped`, CLI `--damped-advection`)** use the momentum-conservative upwind form along the face normal. A face's advection is the difference of the cell-centre fluxes `Q̄ u` of its two cells, where `Q̄` is the mean of the cell's two faces on that axis and `u` is the velocity of the upwind one. For steady flow this reduces to the conduit form.
     - **Damping:** faces at `Fr ≥ 1`, which include the thin films at a moving shoreline, carry no advection, feed no velocity to their neighbours, and do not limit the time step.
     - **Cross terms:** under the damped scheme the cross terms (`∂(qv)/∂y` for x-faces) are not included; Stelling–Duinmeijer includes them (below).
     - **Measured limits (`docs/results/stage2a-1d-cases.md`).** The partial damping between Froude 1/2 and 1 is a model error on faces: the subcritical bump (A1F-040) keeps a 1.7 cm error at its crest on every grid. Removing it fixed that case but let the sheet flow below a surcharging manhole (A12-010) oscillate, in a diagnostic build that was never committed, so that result is unrecorded (issue #18) and may also reflect the free-exchange overshoot of issue #11. With advection off at Froude 1 and above, a dry-bed dam-break front (A1F-010) runs 240 m behind. Both point to the Stelling–Duinmeijer scheme above as the next step for faces.
     - **Stelling–Duinmeijer for faces (the default for 2D faces; `face_advection = StellingDuinmeijer`).** The adopted direction for faces (owner decision, 2026-12-09; `docs/results/stage2a-stelling-duinmeijer.md`, made the default in `docs/results/stage2a-sd-default.md`):
       - *Velocity as the momentum unknown* (Casulli 1990; Stelling & Duinmeijer 2003). The state keeps each face's area from the step that produced its discharge, so `u^n = Q^n / A^{n−1}`. The update is `G = [A^n (u^n − Δt a_u) − (1 − θ) …] / (1 + Δt γ)`, and `Q^{n+1} = A^n u^{n+1}`. The water-level system is unchanged. With `Q` as the unknown instead, a conservative flux difference spreads a face's momentum over its flow area rather than over its control volume. At a wetting front the two differ by a factor of 2, and A1F-010's front lag halves when the state is `u`.
       - *Two depths.* The face's area (subgrid conveyance, Section 3.2) carries continuity and the pressure term. `h̄`, the mean of the two cells' cross-sections (volume over the distance between centres), is the mass of the momentum control volume (Zijlema 2019, eqs. 23–25).
       - *Advection `a_u`.* Where the speed rises towards the face from upstream (a contraction), the energy-head form `u ∂u/∂x`, upwind. Elsewhere the momentum-conservative form `[Δ(q̄ u*) − u Δq̄] / (Δx h̄)`: `q̄` is the mean of a cell's two face discharges on the axis, and `u*` the velocity of the upwind face. It is active at every Froude number on faces with hydraulic depth of at least 1e-8 m (`SD_FILM_DEPTH`, Zijlema 2019). There is no damping. A 1 mm threshold left a grid-independent error at Thacker's moving shoreline: the convergence order was 0.63, against 0.85 at 1e-8 m.
       - *Dry-bed front.* A1F-010's remaining lag was the step size, not the scheme: at `u = 0` nothing limits the first steps, and the semi-implicit pressure lets them be long. With the case's fixed Courant number 0.5 (the wave limit of Section 4.4), the volume front errors are −18.8, −10.9, −5.3 and −2.4 m on the four grids, within 9.8 m on the finest, with a convergence verdict that is still inconclusive (order 0.79, interval 0.72 to 0.86 against 0.8; `docs/results/stage2a-wetting-front.md`). Under the damped scheme the same limit leaves −115 m.
       - *Cross terms.* The transverse advection of `u` (`∂(q_y u)/∂y` on an x-face) in the same momentum-conservative upwind form: `[Δ_y(Q_c u*) − u Δ_y Q_c] / (L h̄)`. `Q_c` is the transverse discharge through each side of the face's momentum control volume: the mean of the from- and to-cells' transverse faces on that side. `u*` is the velocity of the upwind parallel face, or of this face where the flow leaves the control volume. With the face's control volume `L` long and `W` wide, `L h̄` is the depth times `L W`, so the denominator is the one the normal term uses. Where a parallel face is missing (a wall or a dry face), its velocity is zero. Boundary faces to a fixed head carry no cross terms. The mesh names each face's parallel neighbours (`side`) and its transverse faces (`corner`), all positive from the low side to the high side.
       - *Status.* With the cross terms, S–D passes all twelve expected cases including EA4 (`docs/results/stage2a-cross-terms.md`), and A1F-040 passes as well; A1F-010 is accurate, with its convergence order inconclusive. It is the default: the gate passes under it, with A1F-040 among the expected passes. Conduits use the upwind form above.
     - **Edges:** where a face has no neighbour beyond its cell, the flux there is a wall's (zero) unless the edge is open. Beyond a fixed head it continues the face's own flow (zero gradient), so outflow leaves with its momentum. Beyond an inflow edge it is the edge's inflow, at the face's area, so inflow enters with its momentum. Measured on A2A-010: treating the outlet as a wall raised the depth near it by `u²/g` (7.7 mm), and the error did not fall with the grid; with these two rules the mean error is 0.16 mm.
   - **Why 2D needs advection (measured).** The local-inertial model drops `∂(h u²)/∂x`. In Thacker's bowl the velocity is uniform, so `u ∂u/∂x` vanishes but `∂(h u²)/∂x = u² ∂h/∂x` does not. Without it, the depth error stayed at 0.1 mm on every grid and time step: a model error of order `Fr²`, which would fail Benchmark1D2D's convergence-order test. With it, the error converges at first order (below).
2. **Local inertial.** No advection term, so there is no advective limit.
3. **Diffusion wave.** No inertia: `Q` follows from the gradient and friction alone. This is HEC-RAS's default 2D model.

The default is a review decision (Section 12).

### 4.4 Time-step control

The user sets the maximum step. For an EPA SWMM `.inp` model it is also capped at the file's `ROUTING_STEP`, as EPA SWMM caps its own, unless the run asks to go beyond it (CLI `--beyond-routing-step`, an opt-in under study: `docs/results/beyond-routing-step.md`). The engine reduces it only when an explicit constraint binds: the advective Courant number under option 1, or a control-rule or structure event. Every reduction is logged with its cause. Stage 1a implements the Courant part:
- `stable_dt` gives the largest step that keeps every wet link at or under a chosen Courant number.
- **2D faces: the bound is per cell.** Explicit upwind advection is stable, and keeps depths non-negative, only while each cell's summed outflow stays within one cell: `Δt Σ_out |u_f| / L_f ≤ C`, summed over the cell's outflowing faces where advection is active (Zijlema 2019, eq. 38, there in 1D; D-Flow FM likewise scales its face Courant numbers by cell volume). A face's own number `|u| Δt / L` is the case of a cell with one outflow, so 1D strips are unchanged. Measured (`docs/results/stage2a-cell-courant.md`): with the per-face bound, at a nominal 0.9, the cells below the surcharging manhole of A12-010 reached a summed 1.08, because `|u| + |v|` there is 1.2 times the larger component. Undamped advection then oscillated, which the face damping had been hiding (Section 4.3).
- **Wave limit (optional accuracy limit, `wave_courant`, CLI `--wave-courant C`).** `Δt (|u| + √(g h)) / L ≤ C` on every wet face, `h` the face's hydraulic depth (area over top width). The semi-implicit pressure does not need it for stability, and it is off by default. It is the explicit schemes' condition (Bates et al. 2010, with `|u|` added), and gives a refinement study the fixed Courant number some cases specify: A1F-010 sets `fixed_courant: 0.5`, and the score script passes `--wave-courant 0.5` for it. It applies under every momentum model.
- `advance` steps over an interval with it and counts the reduced steps.
- **A conduit's Courant number uses the speed its advection transports:** `Q / max(A(h̄), A_c(Q))`, the flow over the larger of its area at the mean depth and its area at critical depth, the speed in the node fluxes of Section 4.3. With `Q / A(h̄)`, shallow supercritical flow in short steep pipes set the step for a speed the scheme never uses. On the Bellinge network (`docs/results/conduit-courant-speed.md`), a 3.6 m pipe 4 cm deep at 4.8 m/s, and a 30 m pipe 1 mm deep at 36 m/s, held the whole network to 0.6 to 0.7 s steps in the rising limb. With the floor, the rising case takes 35 steps instead of 90 and its depths stay within 4.2 mm of a run at a quarter of the Courant number (99th percentile; 2.1 mm before). `stable_dt` and the refusal check below use the same speed. EPA SWMM 5 compatibility mode keeps its own `Q / A_mid` (Section 8), with `A_mid` the area EPA SWMM's update takes: at the mean of the end depths after each is clamped to full and set to critical or normal depth where its flow class says (`dwflow.c`). The limit took the area at the mean of the unclamped depths instead, which is full on a pipe surcharged at one end only, so a step at the limit could fail the check: Bellinge's 2012 storm stopped at 12,218 s with Courant number 1.010 (test `swmm_courant_limit_uses_swmm_mid_area`). The change moved no `--swmm5` result on the `.inp` test decks except `culverts.inp`, by at most 7 × 10⁻⁴ cfs of 60 cfs.
- **Conduits count only where they advect.** A conduit whose mean depth is under `SD_FILM_DEPTH` carries no advection (Section 4.3), so it sets no limit, in `stable_dt` or in the check below; this matches 2D faces, where a film sets none either. Measured on the Bellinge network (`docs/results/conduit-film-courant.md`): a head-of-line pipe with a free drop held a film 3.2e-13 m deep carrying 2.6e-9 m³/s. `Q/A` at that depth was 7e10 m/s, the step was cut to 2.8e-9 s, and the run stopped at t = 94,068 s.
- A single step that would exceed Courant number 1 under full momentum, for a conduit or for any cell's summed faces, is refused, not taken.

## 5. Solvers

### 5.1 Linear systems

`T` plus the diagonal `V'` terms is symmetric positive definite. There are two solvers:

- **Small systems** (most 1D networks): sparse direct `LDLᵀ`, our own code in `inundate-linalg/src/ldl.rs` (pure Rust, deterministic, no dependency). Every linear solve goes through `inundate_linalg::solve`, which tries it first:
  - **When it applies.** On the coupled rows (rows with an off-diagonal entry), when their mean number of off-diagonal entries is at most 3 (`DIRECT_MAX_MEAN_DEGREE`). Pipe networks are near-trees and pass; 2D meshes (4 per cell) and dense blocks go to conjugate gradients below. Rows that are their own equation are solved as `b/d`, as in conjugate gradients.
  - **Ordering and symbolic analysis.** Minimum degree (George & Liu 1981; Tinney & Walker 1967), by elimination on the graph, then the columns of `L` and a list of the numeric updates. A pattern whose fill passes 8 × (its lower entries + rows) (`DIRECT_MAX_FILL`) is refused. The analysis is kept per pattern (the matrix size, coupled rows and their columns, compared exactly, not just by hash), up to 256 patterns (`LDL_PATTERNS`), in one cache shared by all threads: a solve's groups run on scoped threads that end with the solve, so a per-thread cache was emptied every solve and the direct solver did nothing on Bellinge.
  - **Factor and check.** A right-looking numeric `LDLᵀ`. A pivot that is not positive and finite refuses the direct solve. The result must pass the conjugate-gradient stopping rule (`‖b − Ax‖ ≤ rtol‖b‖ + atol`); if not, `x` is restored and conjugate gradients solves the system. A direct solve reports 0 iterations.
  - **Why.** Measured in `docs/results/direct-network-solver.md`: on the Drexel campus model (21,600 steps, 213,612 linear solves on trees of about 110 rows with no fill) instructions fall 10 % and conjugate-gradient iterations from 881,000 to 0; Bellinge E3 runs in 224 s instead of 245 s. An earlier trial with `faer` (`docs/results/bellinge-step-cost.md`) showed no gain on Bellinge snapshots.
- **Large systems** (2D, and coupled 1D–2D): preconditioned conjugate gradients with aggregation algebraic multigrid.
  - **Rows that are their own equation.** A volume with no conducting link (a dry cell, an isolated node) has a row with nothing off its diagonal. It is solved directly, and the iteration runs over the other rows only. This changes no result: on the first 2400 s of Exton_2D the results file is byte-identical.
  - **Preconditioner.** Below 1,000 coupled rows it is Jacobi. From there it is one V-cycle of smoothed-aggregation multigrid (Vaněk, Mandel and Brezina 1996), built afresh for each linear solve:
    - Aggregates are greedy, taken in row order: a row whose neighbours are all free becomes a root and takes them; a leftover row joins the neighbouring aggregate it is most strongly connected to. Every nonzero off-diagonal entry counts as a connection, since these matrices are M-matrices (a Laplacian plus a non-negative diagonal).
    - Prolongation is the piecewise-constant one smoothed by one damped Jacobi step, with `ω = 4/(3ρ)`, where `ρ` is the Gershgorin bound on `ρ(D⁻¹A)`.
    - Coarse matrices are Galerkin, `PᵀAP`, down to at most 100 unknowns, which are factored by dense Cholesky.
    - Smoothing is one forward Gauss–Seidel sweep before the coarse correction and one backward sweep after it, so the preconditioner is symmetric positive definite, as conjugate gradients requires.
    - **Why smoothed aggregation.** On a coupled system captured from Exton_2D (2,077 coupled rows, CG relative tolerance 1e-10), Jacobi took 93 iterations. Plain (unsmoothed) aggregation with Gauss–Seidel took 25, and smoothed aggregation 15. The Notay-type alternative (Napov and Notay 2011), plain pairwise aggregation made robust by a K-cycle, needs flexible CG; it remains an option if setup cost dominates.
  - CPU first.
  - A GPU backend after the CPU path is verified. The aim is to share this layer with Bill Katzenmeyer's Rust/CUDA solver work if it becomes open source.
  - Lessons from that work apply directly. Two examples: a race in a GPU coarse-grid factorization, and the dry-cell behaviour of polynomial smoothers. Both become tests.

### 5.2 Nonlinear systems: nested Newton

`V(η) + T η = b` is solved by the nested Newton method of Casulli & Zanolli (2012), which extends Brugnano & Casulli (2008). Each volume function is split into the difference of two non-decreasing convex functions.

- **What it guarantees, under the paper's stated hypotheses:**
  - the solution exists and is unique;
  - the outer and inner iterations converge monotonically;
  - every volume stays non-negative, `V_i(η_i) ≥ 0`, and continuity holds exactly. So no volume is drained below empty, and no depth clipping is needed. (A dry volume's `η` may sit below its bed; its depth is `0`.)
- **Where the textbook guarantees can fail:** Inundate's code must meet those hypotheses exactly, so any departure is a spec change. A known trap, found in related work, is a volume function that returns a non-zero slope below the bed. That breaks finite termination while monotone convergence still holds.
- **Tolerance and reporting:** the stopping test is on each volume's residual, in m³. It is at most `atol_level · A_i + rtol · scale_i + 10⁻¹⁵ m³`, where:
  - `A_i` is the volume's full plan area: `p_i` far above everything, except for a storage unit, whose area curve keeps growing above its full depth (Section 6.1). There it is `p_i` at the unit's full depth. Taking `p_i` far above a growing curve gave an infinite tolerance, and with it a mass error of 0.018 m³ over a 360-step test run (`reads_every_storage_shape`);
  - `atol_level` is 10⁻¹² m;
  - `scale_i` is the size of the residual's terms, including the rounding from representing levels (`rtol = 10⁻¹²`).

  A fixed absolute tolerance in m³ was tried first. It let a 12.5 mm cell drift 6 μm per step and spoiled Thacker's convergence on the finest grid. The per-step mass error is reported in the run summary.

#### 5.2.1 The iteration as implemented

This is written from the method as understood here. Checking it line by line against Casulli & Zanolli (2012) is part of the Stage 1 review.

1. **The split.** Each `V_i = P_i − Q_i`, with `P_i` and `Q_i` non-decreasing and convex, and slopes `p_i = P_i'` and `q_i = Q_i'`. Both are zero below the volume's lowest point.
   - Open terrain and prismatic storage: `Q_i = 0`.
   - A storage unit with an area curve (Section 6.1): the Jordan split of the area. `p_i` collects every rise of the area and `q_i` every fall, so `Q_i = 0` unless the curve narrows with depth.
   - A closed conduit: `p_i` is the running maximum of the top width (times length), and `q_i = p_i − V_i'`.
2. **Outer iteration (`m`).** `Q` is replaced by its tangent at `η^m`. Because `Q` is convex, the tangent lies below `Q`, so the linearized volume function lies at or above `V`. Each outer solution is therefore at or below the true solution, and the outer iterates increase monotonically. The tangent lies below `Q` wherever it is taken, so this holds for any `η^m`, not only for one below the solution.
   - **Warm start.** The first tangent is taken at the starting level (normally the previous time level), not at each volume's lowest point. Where that level lies above the solution, the first inner problem need not be monotone (`p < q(η^m)` is possible), so it is given at most 20 inner steps. If it fails, or its linear solve fails, the iteration restarts from each volume's lowest point, where `q = 0`, as in Casulli & Zanolli (2012). Any solution of the first tangent problem is a lower solution of the true system, so from the second outer iterate on the iterates increase monotonically, and the final test (on `V`, not on the tangent) is unchanged. Measured on the Bellinge fast-loop snapshots (`scripts/fastloop`): outer iterations per solve fell from 6.6–7.4 to 3.1–4.0 mid-storm, and levels agree with the cold start to within 3 × 10⁻¹² m (99th percentile). `NewtonOptions::warm_start = false` restores the cold start.
   - **Plain Newton first (step 2a).** From a warm start, the solver first tries at most 8 steps of plain Newton on `V` itself: each step solves `(diag(v(η^k)) + T) δ = −(V(η^k) + T η^k − b)`, with `v = p − q` read just above the iterate (the right derivative, as in step 3). A step that would carry a dry volume above its bed stops at the bed: below the bed `v = 0`, so the step knows nothing of the storage it is filling and overshot by up to 2 m on Bellinge; from the bed the next step uses the plan area. For the same reason a volume that starts below its bed starts at its bed, so that its first step already sees its plan area: on the Bellinge fast-loop snapshots this cut linear solves by 4 % (dry), 5 % (rising) and 15 % (peak), with depths unchanged to within 1.1 × 10⁻¹³ m (`docs/results/plain-newton-bed-start.md`). From a start near the solution this converges quadratically, while the nested iteration spends a full inner Newton on each of several outer tangents. Plain Newton carries none of the nested iteration's guarantees (a kink can make it cycle, and it is not monotone), so it is only a faster route to the same solution: it stops as soon as the largest residual ratio fails to fall, or its linear solve fails, and the nested iteration then runs from the starting levels as if it had not been tried. It is accepted only by the final test below, the same test the nested iteration must pass, so the solution, its tolerance and the mass balance are those of the nested iteration. Measured on the Bellinge fast-loop snapshots (`docs/results/plain-newton.md`): linear solves fell by 1.1x in dry weather, 2.0x on the rising limb and 3.4x at the peak, and depths agree with the nested iteration to within 3 × 10⁻¹³ m (99th percentile). `NewtonOptions::plain_newton_steps = 0` turns it off; the test `plain_newton_phase_agrees_with_the_nested_iteration` compares the two.
     - **Vanishing films.** The two routes may end at different levels within the tolerance, and that difference shows where a film drains: the nested iteration, whose outer iterates rise from the bed, leaves a draining cell at its bed, while plain Newton can leave a positive depth far below the tolerance (10⁻²⁴ m and less, on A1F-010). There `R^{4/3}` underflows to zero, and the friction term `g n² |u| / R^{4/3}` gave `0 / 0` for a still film, which stopped the run. Friction is now infinite when `R^{4/3}` underflows (zero when `n = 0`), the limit as `R → 0`: such a film has no conductance and no flow.
3. **Inner iteration (`k`).** Starting from `max(η^m, starting level)`, where the starting level is normally the previous time level, Newton's method is applied to `P(η) − Q(η^m) − q(η^m)(η − η^m) + T η = b`, which is convex in `η`. Each step solves the symmetric system `(diag(p(η^{m,k}) − q(η^m)) + T) η^{m,k+1} = right-hand side`. After the first step the iterates lie at or above the outer solution and decrease monotonically. For piecewise-linear volume functions, such as subgrid pixels, Newton's method terminates in finitely many steps in exact arithmetic.
   - **Inner tolerance.** The inner iteration stops at half the tolerance of the final test. The two residuals are rounded differently (the inner one as `P` less the tangent of `Q`, the final one as `V`), and with the same tolerance on both, an inner solution at the edge of its test failed the final test by a few parts in 10⁵. The next inner iteration started there and accepted it again without a step, so the outer iteration stalled until its limit and the run stopped. Measured on a pipe surcharging under a free-surface reach (80 segments, 1325th call of 50 s; `docs/results/stage1b-surcharge-transition.md`); the test `surcharged_reach_meets_a_free_surface_profile` covers it.
   - **Slope at a kink.** `p` is read just above the iterate (at `η + 10⁻¹² (1 + |η|)`, relative to the datum), so at a kink Newton uses the right derivative. Any subgradient of a convex function keeps a Newton step from above at or above the solution, so monotonicity is unaffected. The left derivative gave a cell that had just reached its bed a zero diagonal; on a near-dry surface (A12-012, `t` = 3930 s) Newton then cycled between two iterates for 100 steps.
4. **Isolated volumes.** A volume with no conducting link in the step (all `c_j = 0`) is solved on its own as the scalar equation `V_i(η_i) = b_i`. If `b_i = 0`, its level is left unchanged.
   - **The iteration spans the connected volumes only.** Steps 2 and 3, their final test and the reported residuals cover the volumes with a conducting link, taken in their order, and an isolated volume is held to its scalar solve's tolerance. Before, the final test also read every isolated volume's residual, and the convexity check behind the outer iteration's early stop read every isolated volume. On Exton_2D about one row in ten is connected. Levels are unchanged bit for bit: on Exton_2D (80 steps), on the quick gate, and in the test `isolated_volumes_leave_the_connected_solution_bit_for_bit`. Only the reported largest residual can differ, because it no longer includes isolated volumes (`docs/results/connected-rows.md`).
   - **Each group on its own.** The connected volumes fall into groups joined by conducting links, and the system is block diagonal over them. Each group is solved alone, by steps 2 and 3, to the final test on its own volumes, and stops when it has converged. Before, every group iterated until the slowest had converged. On Exton_2D the wet surface and the network form about 140 groups in a typical solve, the largest holding about a quarter of the connected volumes. Over the 2-hour storm (`docs/results/separate-groups.md`):
     - **Levels.** Depths at 7,200 s differ from the joint solve by at most 0.18 mm (99th percentile 1.3 × 10⁻⁷ m), and the step count is the same.
     - **Mass error.** It grows from 2.2 × 10⁻⁶ m³ to 4.6 × 10⁻⁵ m³ against 4.0 × 10⁵ m³ of inflow. Each volume's residual is still within the test above, but small groups no longer iterate past it while a larger group converges.
     - **Threads.** The groups may be shared among threads (`--threads N`, by default the machine's cores, from 256 connected volumes), largest first, each to the least-loaded thread. Each group is solved alone, and the results are merged in group order, so the levels are bit-for-bit the same for any number of threads (Section 5.3). The test `separate_groups_solve_alone_whatever_the_threads` checks this at 1, 2, 3, 4 and 7 threads.
     - **Still volumes left out.** A volume that no conducting link or anchor touches, with `b_i = 0` and a starting level at or below its bed, keeps that level, as above. Such volumes are dropped before the solve, without reading their geometry, and the rest are solved in their order with their links in theirs, so the groups and each group's system are unchanged and the levels, statistics and errors are the same bit for bit (`solve_with_beds`; the test `still_volumes_leave_the_solve_bit_for_bit`). In the same way the step's link loops skip a face whose time-`n` flow, explicit term and conductance are all `+0.0`: it adds only exact zeros and a dead edge. On Exton_2D about 21,000 of 23,300 volumes are still and about one face in twenty is live in a typical solve (`docs/results/still-volumes.md`).
     - **Isolated volumes across threads.** Their scalar solves are shared among the same threads, in fixed contiguous blocks from 512 isolated volumes, and applied in order, so they too are the same bit for bit at any thread count (`isolated_volumes_solve_the_same_whatever_the_threads`, `docs/results/serial-share.md`).
   - **Empty groups.** A connected group with no boundary whose volumes each hold no more than their own tolerance is set to the group's lowest bed and left out of the iteration, whose matrix would be singular there. Each volume is judged by its own tolerance, as the final test judges it: with the group's summed tolerance, a cell holding 2.7 × 10⁻¹² m³ (above its own 10⁻¹² m³) was emptied, and the outer iteration could then never pass (A12-012, `t` = 5070 s). A regression test covers 200 random walled groups holding traces of water.
5. **Singular systems.** These are prevented by the condition of Section 3.4, which the input checker enforces. The solver reports, rather than hides, a singular or non-convergent system.

### 5.3 Determinism

Results are bit-for-bit reproducible for a given build, input and thread count. They are reproducible within a stated tolerance across thread counts, because parallel reductions use a fixed order. This is required for verification. The water-level solve does better than this: its threads work on separate groups, each solved alone, so its levels are the same bit for bit for any thread count (Section 5.2.1, step 4).

## 6. Structures and controls

Weirs, orifices, outlets, pumps and gates are links. Each is linearized at the start of the step into the conductance form `Q = a_j + c_j (η_l − η_r)` with `c_j ≥ 0`. This keeps `T` symmetric with non-positive off-diagonals, so the solver properties of Section 5 hold.

- **Flap gates and other one-way links:** an outer check re-solves if a link reverses within the step. The number of re-solves is bounded and logged.
- **Pumps:** a head–flow pump (SWMM types 3 and 5) is linearized on its curve; a pump on its inlet depth (types 1, 2 and 4) is solved exactly inside the nested Newton (Section 6.1).
- **Control rules:** evaluated between steps, as in SWMM. Their effect starts on the next step (Section 6.2).

### 6.1 Structure links (Stage 1b sub-spec, first part)

A structure link from volume `l` to `r` (a volume or a fixed head) has an algebraic law `Q = f(η_l, η_r)`; it holds no momentum of its own. Each step uses the law's **tangent at time `n`**,

    Q ≈ a + k (η_l − η_r),    k = the law's slope ≥ 0,  exact at the time-n levels

in a **linearly implicit trapezoidal** update:
- the volume moved over the step is `Δt (θ_j Q^{n+1} + (1 − θ_j) Q^n)`;
- `Q^n` is the law at the time-`n` levels (a structure has no memory);
- `Q^{n+1} = Q^n + k Δ(η_l − η_r)`.

The weight is non-oscillatory: `θ_j = max(1/2, 1 − 1/z)`, with stiffness `z = k Δt (1/A_l + 1/A_r)` and `A` the storage slope of each volume end. A dry end makes `z` infinite and `θ_j = 1`. The scheme is trapezoidal, second order, while `z ≤ 2`, and tends to fully implicit as `z` grows. The trapezoidal factor `(1 − z/2)/(1 + z/2)` would turn negative, oscillating, for `z > 2`.

**One-way flow.**
- **To a fixed head:** a structure discharging to a fixed head is **clipped**, with `Q^{n+1} = max(0, Q^n + k Δη_l)`. This is convex and non-decreasing in `η_l`, so it is solved exactly inside the nested Newton. It is added to that volume's function as `θ_j Δt k · max(0, η_l − level)`, which keeps the solver's hypotheses intact. A draining tank therefore empties exactly, and never overshoots into reverse flow.
- **Between two volumes:** a structure whose new flow comes out negative is closed, and the step is solved again (at most 8 times, reported per step).

**Free regime between two volumes.** An outlet whose downstream volume is at or below `z_outlet`, or an exchange whose lower side is below its crest, is free: its law depends on the upstream level only. It is solved in two passes, as Section 7 describes for exchanges: pass A, a clipped outflow of the upstream volume; pass B, the volume found moved as a fixed transfer. The tangent in `η_l − η_r` must not be used here. With a large drop to a nearly empty downstream volume its intercept is a large reverse flow, which the explicit-outflow limiter removes, leaving the outlet's slope times the whole drop: an outlet rated 0.1 m³/s discharged 2 m³/s into a nearly empty junction 10 m below it (issue #10).

**The chord.** The tangent of a law concave in its head (an outlet with `b < 1`, an orifice) reaches zero beyond the level where the law stops: for `b = 1/2`, at twice the head below it. Over a stiff step, the levels move to that root. So a structure is solved again on its **chord through zero**, `k_s = |Q^n| / h^n` with `h^n` the time-`n` head above the control level, when:
- a tangent link between two volumes leaves the receiving side above the source side when it started below (water carried uphill);
- a clipped outflow (pass A, or to a fixed head) drains its source below the level it discharges above, `max(z_outlet, H)` or the crest, and its tangent's root lies below that level (other links may drain it below; that needs no chord);
- a free structure's receiving level ends above the control level after pass B: the structure became submerged within the step, and the free law ignored that. It is solved again as a symmetric link on the chord between the two levels.

Pass A drains its source only to within the solver's tolerance, so what a free structure moves can exceed by that much what its source held at time `n` plus its own inflow. Pass B could not then take it: the source would need a negative volume, and the step failed. An excess of up to twice the tolerance is therefore removed from the transfers. A larger excess is real, water the source received from its other links during the step, and is kept. The tolerance is that of the source's equation in pass A: the level tolerance times its plan area plus the slopes of the outflows pass A added to it (`θ Δt k` for each clipped outflow, `Δt R'` summed over each depth pump's rising segments), which on a stiff chord or a steep pump curve far exceed the area; and the relative tolerance times the volume held, the volume sent and the volume the transfers carry (`Δt (|Q^n| + |Q^{n+1}|)`).

On the chord, `Q^{n+1} = k_s (η_l − η_r)` (or `k_s max(0, η_l − level)` when clipped), with the non-oscillatory weight for `k_s`. A concave law lies above its chord below its time-`n` head, and with that weight the level difference after the step has the sign it had before: `D^{n+1} (1 + θ z) ≥ D^n (1 − (1 − θ) z) ≥ 0`. So the chord never carries water past its source's level. It is first order, so it is used only where the tangent fails. A link changes regime only forwards (tangent, free, free on the chord, chord), so these re-solves end after at most three per structure and need no budget of their own; they are counted with the one-way re-solves in the step report. A 1 m² surface cell over a surcharging manhole, which the free law had filled to 3.76 m above a manhole level of 2.0 m in one second (issue #11), now ends below the manhole level at every step from 0.1 s to 60 s.

**Outlet with a power-law rating** `Q = C h^b`, `0 ≤ b ≤ 3`:
- The head `h` is measured above the control level `z* = max(z_outlet, η_r^n)`, with `z_outlet` the upstream invert plus the outlet's offset. With `η_r^n ≤ z_outlet` between two volumes the outlet is free (above).
- If the downstream level controls (submerged), the law acts on the head difference.
- The rating is regularized below `h_r = 1 mm` by the line through zero and `(h_r, C h_r^b)`. This bounds the slope `C b h^{b−1}`, which is unbounded at `h = 0` for `b < 1`, and changes the flow only for heads under a millimetre.
- The outlet carries no reverse flow.
- Exponents above 1 (a Manning rating has `b = 5/3`, a V-notch weir `5/2`) are second order too: the tank test measures the same ratio, 4.0 per halving, for `b` = 0.5, 0.7, 1, 5/3 and 5/2. The tangent of a convex rating lies below it, so the clipped update cannot overshoot.

**Orifice** (EPA SWMM 5.2.4 `link.c`, `orifice_getInflow` and `orifice_getFlow`): a circular or closed rectangular opening of height `D` and area `A`, in the side or the bottom of its upstream node, with its crest at that node's invert plus the orifice's offset. `C_o = C_d A √(2g)`. With `up` and `down` the higher and lower of the two levels, measured from the crest as `u` and `w`:
- **Side orifice:**
  - Below the crown (`u < D`) it is a weir: `Q = C_o √(D/2) (u/D)^{3/2}`.
  - At and above the crown it is an orifice on the head over the higher of mid-opening and `down`: `Q = C_o √(up − max(crest + D/2, down))`.
  - The two agree at the crown when `down` is below the crest.
- **Bottom orifice:**
  - On the head `h = up − max(crest, down)`, it is a weir below the critical head `h_c = (C_d / 0.414) A/P`, with `P` the opening's perimeter: `Q = C_o √h_c (h/h_c)^{3/2}`.
  - At and above `h_c` it is an orifice: `Q = C_o √h`.
  - The two agree at `h_c`.
- **Submerged weir flow** (`down` above the crest, weir branch): Villemonte's factor `(1 − (w/u)^{3/2})^{0.385}`, as EPA SWMM applies it.
- **Above the switch** (the crown, or `h_c`) the flow is the lesser of the weir, continued, and the orifice. When the lower side is below the crest that is the orifice, as in EPA SWMM. When it is above, EPA SWMM jumps at the switch from the Villemonte-reduced weir to the orifice. Inundate continues the weir until the two meet, so the law is continuous, as the exchange's is (Section 7).

Flow runs both ways: from the higher level to the lower. The orifice is free while the lower side is below its crest; there the law depends on the higher level only, and it is solved as Section 7's exchanges are. When submerged it is a symmetric link. The law then depends on both levels, not on their difference alone, so its slope `k` is the mean of `∂Q/∂up` and `−∂Q/∂down`. This is exact where the law is a function of the difference, and the symmetric matrix needs a single `k`.

Two regularizations bound the slope, and each changes the flow only within 1 mm:
- the orifice branch is linear through zero below 1 mm of head, as for exchanges;
- when the two levels are within 1 mm of each other and `down` is above the crest, the flow is the law at 1 mm of difference scaled linearly to zero. Villemonte's factor has an unbounded slope as `w → u`.

**What Inundate does differently from EPA SWMM:**
- **The switch.** Inundate's continuous switch replaces EPA SWMM's jump. Both laws are monotone, but EPA SWMM's is discontinuous. A unit whose steady outflow falls inside the jump cannot settle. In the test deck (`docs/results/inp-orifices.md`) it chattered between the two branches, by ±7 mm and from 13.3 to 15.7 cfs, before this change.
- EPA SWMM gives each end node half of an "equivalent length" of free surface (`orifice_validate`, at least 200 ft times the opening's width) to steady its node updates. Inundate's implicit levels do not need it, and structures hold no water.
- `g` is Inundate's 9.80665 m/s². EPA SWMM uses 32.2 ft/s² in US units, which changes `C_o` by 0.04 %.

Not yet read:
- flap gates on orifices (EPA SWMM's ARMCO head loss);
- control settings, which need `[CONTROLS]`. Without them an orifice stays fully open, and its opening rate has no effect.

**Weir** (EPA SWMM 5.2.4 `link.c`, `weir_getInflow`, `weir_getFlow` and `weir_validate`): an opening of height `D` from its crest, at its upstream node's invert plus the weir's offset. With `up` and `down` the higher and lower of the two levels, measured from the crest as `u` and `w`, the free flow on a head `h` is the sum of two sections:
- the central section, `Q₁ = c₁ max(L − 0.1 n h, 0)^m h^p`, with `L` the crest length and `n` the number of end contractions. `(m, p) = (1, 3/2)`, except for a side-flow weir in its forward direction, `(0.83, 1.67)`; reversed, it is a transverse weir, as in EPA SWMM;
- the end sections, `Q₂ = c₂ h^{5/2}`: a V-notch's whole flow, or a trapezoid's sloping sides.

EPA SWMM's types map onto it as follows. `s` is the mean side slope (horizontal per vertical) and `C_d`, `C_{d2}` are the file's coefficients:

| Type | Section | `c₁`, `L`, `n` | `c₂` | Villemonte exponent of `Q₁` |
| :--- | :--- | :--- | :--- | :--- |
| `TRANSVERSE` | `RECT_OPEN` | `C_d`, width, `EndCon` | 0 | 3/2 |
| `SIDEFLOW` | `RECT_OPEN` | `C_d`, width, `EndCon` | 0 | 5/3 |
| `V-NOTCH` | `TRIANGULAR` | 0 | `C_d s` | (5/2) |
| `TRAPEZOIDAL` | `TRAPEZOIDAL` | `C_d`, bottom width, 0 | `C_{d2} s` | 3/2 |

EPA SWMM evaluates these formulas in the file's units, so its coefficients carry them: in SI, `c = C_d · (flow unit) / (length unit)^{5/2}`, which is `C_d √0.3048` for US units.

- **Submerged** (`down` above the crest): each section is reduced by Villemonte's factor `(1 − (w/u)^e)^{0.385}`, with `e` from the table for `Q₁` and `5/2` for `Q₂`, as EPA SWMM applies it.
- **Above the crown** (`u ≥ D`):
  - A weir that cannot surcharge has its head held at `D`; Villemonte's ratio still uses `u`.
  - A weir that can (EPA SWMM's default) becomes an equivalent orifice, `Q = C_s √(up − max(crest + D/2, down))`, with `C_s` the free flow at `h = D` over `√(D/2)`. As for side orifices, the flow is the lesser of this and the weir, continued, so the law is continuous. When `down` is below the crest that is EPA SWMM's law exactly; when it is above, EPA SWMM jumps at the crown and Inundate does not.
- **End contractions.** EPA SWMM's `Q₁` falls when `0.1 n h` approaches `L`. Beyond the head where `∂Q₁/∂h = 0`, `h* = p L / (0.1 n (p + m))`, Inundate holds `Q₁` at its peak, because a law that falls as the head rises would push water uphill in the step's solve. EPA SWMM's formula is used below `h*`, which for a transverse weir is `6L/n`: three crest lengths of head with two contractions. Only a narrow, contracted weir reaches it.

Flow runs both ways, and the weir is solved as orifices are: free while the lower side is below its crest, a symmetric link with `k` the mean of `∂Q/∂up` and `−∂Q/∂down` when submerged, and the same regularization within 1 mm of equal levels. EPA SWMM gives weirs no node surface area (`findNonConduitSurfArea`), and neither does Inundate.

**Roadway weir** (EPA SWMM 5.2.4 `roadway.c`, `roadway_getInflow`; `link.c`, `weir_readParams`, `weir_getInflow`). This is flow over a road, typically above a culvert that shares its upstream node. With `u` the upstream head over the road and `w` the downstream one, `Q = C L u^{3/2}`, with `L` the `RECT_OPEN` section's width. The weir has no crown, no end sections and no Villemonte factor.
- **`C` with a road width `W` and a `PAVED` or `GRAVEL` surface:** HDS-5's `C = C_r k_t`, in feet, from EPA SWMM's tables (FHWA/RD-86/108, Figure 10). The file's coefficient is then not used.
  - For `u/W ≤ 0.15`, `C_r` is read against `u` in feet. Above that, it is read against `u/W`.
  - `k_t` is read against `w/u` when `w > 0`, and is 1 otherwise.
  - Each table is linear between its points and held beyond its ends.
- **`C` otherwise** is the file's coefficient, converted as a transverse weir's, and the tailwater does not change the flow.
- **Two regularizations, which keep the law continuous and monotone:**
  - EPA SWMM switches between its two `C_r` tables at `u/W = 0.15` with a jump. On gravel it is a fall, from 3.05 to 2.95, so its flow drops as the head rises. Inundate blends the two linearly over `0.15 ≤ u/W ≤ 0.1575`. The blend is narrow enough that the flow still rises: it needs a width above 2.2 % of the head for a fall of 3.3 % in `C_r`.
  - At equal levels EPA SWMM's `k_t` is 0.40 (paved) or 0.24 (gravel), and with a fixed coefficient the flow is undiminished, so the flow jumps as the levels cross. Inundate applies the weirs' regularization: within 1 mm of equal levels, the law at 1 mm of difference is scaled linearly to zero.
- **Solving.** It is solved as weirs are: free while the lower side is below the road, otherwise a symmetric link. EPA SWMM computes it before applying any setting, so a control setting above zero leaves it fully open.
- **Measured** (`crates/inundate-io/tests/swmm/roadways.inp`, `docs/results/inp-roadways.md`): four ponds, each draining through a code 9 box culvert and over a road 6 ft above it (paved, gravel, fixed coefficient, and paved under 0.8 ft of tailwater). The pond levels agree with EPA SWMM's within 0.003 ft at the peak and at steady flow. Under tailwater, the steady flow over the road is HDS-5's law at the levels found, to 10⁻⁶.

Not yet read: flap gates on weirs, discharge-coefficient curves, and control settings.

**EPA SWMM outlet** (EPA SWMM 5.2.4 `link.c`, `outlet_getInflow` and `outlet_getFlow`; `table.c`, `table_lookup`). An outlet is a rating `Q = R(h)` over a crest at its upstream node's invert plus its offset. `R` is a power law `C h^b` or a table. A table is interpolated linearly and held at its first and last flows beyond its ends. `up` and `down` are the higher and lower of the two levels, and the flow runs from `up`. The head `h` is:
- `up − crest` for a depth rating (`/DEPTH`, the default);
- `up − max(crest, down)` for a head rating (`/HEAD`).

Below 1 mm of head, `R` is the line through zero and `(1 mm, R(1 mm))`. This makes the law continuous at the crest even when a table starts above zero, and keeps its slope bounded.

Without a flap gate the outlet is two-way, as in EPA SWMM, which keeps the same crest in either direction. With one, nothing flows from `to` to `from`, and the outlet is a one-way structure.

**What Inundate does differently from EPA SWMM:** a depth rating ignores the lower level. When both levels are above the crest, EPA SWMM's flow therefore jumps from `+R(up − crest)` to `−R(up − crest)` as the levels cross, and two tanks joined by it cannot settle. Inundate applies the weir's regularization: within 1 mm of equal levels, the flow is the law at 1 mm of difference scaled linearly to zero. The law is then continuous and monotone, the two tanks settle level, and the flow between them is what the tanks' own inflows need. The test deck (`docs/results/inp-outlets.md`) shows the difference. While its two tanks are level, EPA SWMM's flow alternates between −16.9 and +11.3 cfs from one report time to the next. Inundate's stays under 3 cfs. Both engines' levels agree within 0.02 ft.

The outlet is solved as weirs are: free while the lower side is below the crest, otherwise a symmetric link with `k` the mean of `∂Q/∂up` and `−∂Q/∂down`. A falling rating table, a coefficient of zero, and an exponent outside `[0, 3]` are refused.

Not yet read: control settings.

**Flap gates.** A conduit may carry a flap gate (flow only from `from` to `to`). A gated conduit whose new flow comes out negative is closed and the step solved again, as for one-way structures. A gated outfall puts the gate on the conduit that reaches it.

**Culvert inlet control** (EPA SWMM 5.2.4 `culvert.c`, `culvert_getInflow`; `dwflow.c`; FHWA HDS-5, Schall et al. 2012, Appendix A, whose equations and coefficients EPA SWMM takes from the 2001 edition). A conduit with one of EPA SWMM's 57 culvert codes cannot carry more, forwards, than its inlet passes at the headwater depth `d = η_from − z_from`. Its flow is the lesser of its momentum equation's (Section 4) and the inlet's rating `Q_ic(d)`. Codes above 57 are ignored, as in EPA SWMM.
- **The law**, for one barrel of full depth `D`, area `A` and slope `S`, in feet and cfs (FHWA's US form, `K_u = 1`, as EPA SWMM evaluates it), with each code's form, `K`, `M`, `c` and `Y`:
  - unsubmerged, up to `0.95 D`: form 1 gives the critical flow `Q_c = A_c √(g A_c/W_c)` at the critical depth `y_c` that solves `d/D + s = y_c/D + y_h/(2D) + K (Q_c/(A D^{0.5}))^M`, `y_h = A_c/W_c`; form 2 gives `Q = A D^{0.5} (d/(K D))^{1/M}`;
  - submerged, from `d₂ = D (16 c + Y − s)` (FHWA's `Q/(A D^{0.5}) > 4`): `Q = A D^{0.5} √((d/D − Y + s)/c)`;
  - linear between `0.95 D` and `d₂`;
  - `s = 0.5 S`, or `−0.7 S` for an inlet mitered to the slope (codes 5, 37 and 46);
  - `N` barrels (Section 3.3) pass `N` times one barrel's flow.
- **Form 1 is solved to round-off** (Brent's method between `0.01 d` and `d`). EPA SWMM stops Ridder's method at 0.001 ft and takes the flow of its last trial. Where the bracket holds no root and the residual is positive at both ends (low heads, `s > 0`), the flow is the critical flow at `d`, as in EPA SWMM. Where it is negative at both ends (a mitered inlet, whose `s` is negative), the root lies below `0.01 d` and is found there; below `d = −s D` there is none and the flow is zero. EPA SWMM takes the critical flow at `d` there too, so its law falls, by orders of magnitude, as the headwater rises past that range.
- **Tabulated once**, when the model is read, as a rising piecewise-linear rating of `d`: depths in ratios of 1.01 from `10⁻⁵ D`, form 1's kink (where `y_c` reaches `d`), and a mitered inlet's threshold `−s D` with depths refined above it as above zero; the transition's two ends; and the submerged range to `1000 D`, its last segment continued above. Over every code on a circle and a box at slopes 0 to 0.4, the table is within 6 × 10⁻⁵ of the law (`culvert.rs`, `tables_follow_the_law_and_rise`). A law that falls anywhere on its table is refused.
- **The regime is chosen within the step.** A culvert starts the step under inlet control if it ended the last one there (its flow is then the rating at its time-`n` headwater), unless both its ends are full at time `n` (EPA SWMM's `isFull`, where it applies no inlet control). Once the step's water has arrived (after pass B):
  - under its momentum equation, a forward flow above the rating at the new headwater switches it to inlet control, unless both ends are full at the new levels, so no step ends above the rating except a culvert full at both ends;
  - under inlet control, a momentum flow `G − θ Δt c (η_to − η_from)` at the new levels below the rating switches it back, once in a step.
  - **Full ends block entry, not exit.** A culvert under inlet control whose ends fill in the step stays under inlet control to the step's end. Until 2026-12-12, filling forced it out. A culvert can run full at both ends under inlet control and not under its momentum equation. Forced out, it re-entered at once, so it always ended the step under inlet control, at the cost of two more solves of the step in each pass. On Exton_2D from its flood snapshot (4,200 to 4,800 s, `docs/results/culvert-full-exit.md`), water-level solves fell from 6,422 to 5,006 and CG iterations from 492,304 to 402,192. Levels moved by at most 3.3 × 10⁻⁵ m (99th percentile 10⁻¹³ m). The `isFull` exemption still applies where a step starts: a culvert full at both ends at time `n` starts under its momentum equation and cannot enter inlet control while full. Test: `full_culverts_stay_under_inlet_control_in_a_step`.
  - The step is solved again after each switch, so it is solved at most three more times for a culvert. The re-solves are counted with the one-way re-solves.
  - **Once in a step means over all its pressure passes (Section 4.2).** Each pass starts each culvert in the regime the previous pass ended it in, and a culvert that has left inlet control in any pass of the step does not leave it again. Before this, a culvert that left and re-entered inlet control in a pass did so again in every pass. On Exton_2D from its flood snapshot (80 steps from t = 4,200 s, `docs/results/culvert-regime-passes.md`), water-level solves fell from 1,982 to 988 and CG iterations from 134,741 to 73,311. Levels moved by at most 1.2 × 10⁻⁶ m (99th percentile 3 × 10⁻¹⁴ m), at the nodes next to one such culvert.
- **Under inlet control** the culvert is solved **exactly and fully implicitly**, as a depth pump is: pass A adds `Δt Q_ic(η − z_from)` to its inlet's volume function, and pass B moves the volume found to its outlet as a transfer (to a fixed head, an outflow solved in every pass). The culvert's new flow is the rating at the new headwater. Its storage stays with its end volumes (Section 3.1).
- Inlet control acts on the first segment of a split conduit, the one at its inlet. It replaces EPA SWMM's normal flow limit on a culvert, as in `dwflow.c`, in the SWMM 5 compatibility mode too; it applies in both modes, as a law of the link.
- **EPA SWMM 5.2.4 defect, documented and not reproduced** (Section 8, part 3): `culvert.c` sets `s = −7 S` for mitered inlets, ten times FHWA's correction: HDS-5 subtracts `0.5 S` on the right of both forms and, for mitered inlets, adds `0.7 S` instead (the same `s = −0.7 S` on the left). On a 3 ft pipe at 2 % carrying 50 cfs (`culverts.inp` with code 5), EPA SWMM's headwater is 4.987 ft and Inundate's 4.609 ft, each its own law's inverse.
- **Measured** (`crates/inundate-io/tests/swmm/culverts.inp`, `docs/results/inp-culverts.md`): a 3 × 5 ft box (code 9) and a 3 ft corrugated pipe (code 4) behind ponds, at a peaked then steady inflow. At steady flow each headwater is the rating's inverse to 10⁻⁶ ft, and EPA SWMM's to 3 × 10⁻⁵ ft. At every reported time the flow is at most the rating.

**Pumps** (EPA SWMM 5.2.4 `link.c`, `pump_readParams`, `pump_validate`, `pump_getInflow` and `link_setTargetSetting`; `table.c`, `table_lookup` and `table_intervalLookup`). A pump runs from its inlet node `l` to `r`, one way, and draws nothing from an empty inlet. The inlet must be a junction or a storage unit. Its curve is one of EPA SWMM's five types:

| Type | Flow from | EPA SWMM's lookup | Inundate |
| :--- | :--- | :--- | :--- |
| 1 | the inlet's stored volume | steps: `Q_i` for `V_{i−1} ≤ V < V_i`, the last held above | a depth pump: each volume becomes the storage unit's depth at that volume, and each step a 1 mm ramp |
| 2 | the inlet's depth | steps, as type 1 | a depth pump, each step a 1 mm ramp |
| 3 | the head rise `η_r − η_l` | linear, held at both ends | a head pump |
| 4 | the inlet's depth | linear, held at both ends | a depth pump |
| 5 | the head rise, scaled by a speed setting | as type 3 | a head pump at its setting's speed (Section 6.2) |

- **Step curves** (types 1 and 2) become continuous tables: the flow rises linearly from `Q_i` to `Q_{i+1}` over the millimetre below each step. A step curve with steps 1 mm apart or closer is refused. A type 1 curve is read only from a storage unit, whose own volume (Section 6.1, storage units) gives the depth of each step. EPA SWMM's steps make the flow discontinuous in the level. A wet well whose inflow lies between two steps then cannot settle: EPA SWMM's pump alternates between the steps on either side (`docs/results/inp-pumps.md`).
- **Empty inlet.** Within `PUMP_DRY_DEPTH` = 1 mm of the inlet's invert, the flow is scaled linearly to zero: for a depth pump, the line through zero and `(1 mm, R(1 mm))`, as for outlets; for a head pump, the factor `d/1 mm` on its curve's flow, with its tangent in `η_l` at that depth.
- **Startup and shutoff depths** and the initial status are applied between steps, as EPA SWMM's `link_setTargetSetting` does at the start of each routing step: an idle pump starts when its inlet depth exceeds the startup depth, a running one stops below the shutoff depth, and a zero disables either. A startup depth at or below a non-zero shutoff depth is refused, as EPA SWMM refuses it.
- An ideal pump (no curve) is refused by name.

**Depth pump** (types 1, 2 and 4): `Q = R(η_l − z_inlet)`, with `R` the rating table, held at both ends, and regularized near an empty inlet. It is solved **exactly and fully implicitly**, as a clipped outflow is: pass A adds `Δt R(η_l − z_inlet)` to the inlet's volume function, so the nested Newton finds the inlet level where the step's outflow is the curve's flow at the new level. `R` is piecewise linear and non-decreasing, so this term is a sum of hinges `Σ a_k max(0, η − z_k)`. Its convex split puts the hinges where the slope rises in `P` and those where it falls in `Q`, so Section 5.2.1's hypotheses hold. To a fixed head the term stays in every pass. Between two volumes, pass B moves the volume found as a fixed transfer, as for a free structure. The receiving level does not enter the law, so no symmetric conductance is needed. With an inflow between two steps, the inlet settles inside the step's ramp, where the pump passes exactly the inflow.

The tangent was tried first, with `Q^{n+1} = R + R' Δη_l`. On a flat part of a step curve its slope is zero, so each step's flow was the step on the side the level started on. The level crossed the ramp at every step, and the pump alternated between the steps on either side (12 and 20 cfs at type 2's step of 3 ft in the test deck), as EPA SWMM's does.

**Head pump** (types 3 and 5): the curve is given as points `(H_i, Q_i)`, with `Q` not increasing in `H`, interpolated linearly and held at the ends.
- Its tangent on the segment containing the time-`n` head rise is the segment itself, so the update is exact while the operating point stays on that segment.
- Its control level is its inlet's invert, whatever the level it lifts to. If its tangent drains the inlet below the invert, it is solved again on the chord from the invert to its time-`n` flow: as a clipped outflow of the inlet in pass A, and a transfer in pass B, as for a free structure.

**Storage units:** a storage unit's volume is `V = ∫ A(d)`, integrated exactly, with plan area `A(d)` given as one of three forms (EPA SWMM 5.2.4 `node.c`, `storage_getSurfArea` and `storage_getVolume`):
- **Tabular:** `(depth, area)` points, linear between them. From zero depth up to the first point the area is linear from zero, or constant if that point is at zero depth. Above the last point it continues along the last segment, or stays level if that segment falls, as in `table_lookupEx`.
- **Functional:** `A = a0 + a1 d^a2`, with `a0 ≥ 0`, `a1 ≥ 0` and `a2 ≥ 0`. An area that would fall below zero is refused.
- **Shapes (cylindrical, conical, paraboloid, pyramidal):** `A = a0 + a1 d + a2 d²`, with coefficients from the shape's dimensions as EPA SWMM computes them.

A network.json storage keeps its constant area. The volume's convex split is the Jordan decomposition of the area, as for conduit shapes (Section 5.2.1).

Above its full depth a unit keeps its curve. EPA SWMM instead caps the volume there, which leaves the unit no storage slope. The flooding overflow (Section 8) holds the level within millimetres of the rim, and the positive slope keeps Section 3.4's condition.

EPA SWMM's own volume beyond a table's last point follows the falling last segment down to zero area, and adds nothing beyond a one-point table. That disagrees with the area its depth update uses. Inundate integrates the area it uses, so the two agree, and the difference matters only for a table that ends below the unit's full depth.

EPA SWMM's dynamic wave floors every node's surface area, storage units included, at `MIN_SURFAREA`. Inundate gives a storage unit only its own curve plus half of each attached conduit (Section 3.1). That differs only while a curve's area near empty is smaller than `MIN_SURFAREA`.

**Outfalls joined by a structure:** a fixed outfall holds its stage. Free and normal outfalls sit at their invert, because there is no conduit section to set a normal or critical depth from.

**Evidence and rejected alternatives**, all measured on a tank draining through `Q = 0.5 h^b` (A = 100 m², h0 = 2 m, 300 s, exact solution known) and on 100 random networks of storages, outlets and pumps:

| Approach | Result |
| :--- | :--- |
| Secant conductance `C h^{b−1}` at time `n`, fully implicit | first order, 3.6 cm at 10 s steps (gate 5 mm); unbounded `k` as `h → 0` let a 0.4 m³ residual pass the tolerance |
| Secant, iterated to the new level (Picard), relaxed | many random networks never settled: cycling between curve segments and open/closed |
| Exact law, trapezoidal, iterated | exact for `b = 1/2`, but a stiff tank (1 m², large outlet, 60 s steps) stayed full forever |
| Tangent, trapezoidal, closing reversed outlets | the stiff tank again stayed full: the tangent overshot, the outlet was closed every step |
| **Tangent, linearly implicit trapezoidal, stiffness weight, clipped outflow solved exactly** | **second order (error ratio 4.0 per halving for b = 0.5, 0.7, 1); A1D-003 within 0.16 mm at 10 s steps; the stiff tank empties in one step; every random network conservative** |

**Invariants tested** (`tests/structures.rs`, 20,000 random pairs of volumes with an outlet or an exchange, sizes 0.3 to 1000 m², steps 0.1 to 300 s; 5,000 random tanks draining through an outlet to a fixed head): over a step a structure never moves more than its law at the time-`n` levels allows, never leaves the receiving side above the source side, and never drains a tank below the level it discharges above. On `main` before the free regime and the chord, all three failed.

Moving every structure law into the nonlinear solve, not only those that discharge to a fixed head, is the remaining improvement. It would remove the close-and-re-solve rule and the chord.

Settings of orifices, weirs and conduits (gates) follow in Stage 1b, each checked against EPA SWMM's formulas.

### 6.2 Controls

EPA SWMM's control rules and pump switches are ported from EPA SWMM 5.2.4 (`controls.c`; `routing.c`, `evaluateControlRules`; `link.c`, `link_setTargetSetting`, `link_setSetting`, `orifice_setSetting` and `weir_setSetting`). They act between steps, on the state at the start of the step, as EPA SWMM's act at the start of each routing step. Each controllable link has a **setting**, which EPA SWMM keeps as `setting` and `targetSetting`:

- **Pumps:** 0 is off and 1 is on at full speed. The flow is the curve's flow times the setting. A variable-speed pump (type 5) at speed `σ` delivers `σ Q(H/σ²)` by the affinity laws, as in `pump_getInflow`. A depth pump's term in the Newton solve (Section 6.1) is scaled by its setting.
- **Outlets:** a setting in `[0, 1]` scales the rating, as in `outlet_getInflow`, and its slope with it.
- **Orifices:** at a setting `s` in `[0, 1]` the opening is `s D` high, from the crest up (`orifice_setSetting`, `orifice_getWeirCoeff`). Section 6.1's law then has `C_d A(s D) √(2g)` as its coefficient, where `A(y)` is the opening's area below `y`; a side orifice's crown is at `crest + s D`, and a bottom orifice's critical head is `(C_d/0.414) (A/P)(s D)`, with EPA SWMM's `A/P = y/4` for a circle at any opening and `w y / (2 (w + y))` for a rectangle of width `w`. A circle's `A(y)` is the exact segment area. EPA SWMM interpolates a 51-point table (`xsect.c`, `A_Circ`), which differs from it by at most 0.07 % of the full area: 0.3 % of the area at openings of 10 % or more, and 1.3 % at 2 %.
- **Weirs:** at a setting `s` the crest rises by `(1 − s) D` and the crown stays, so the height is `s D` (`weir_getInflow`). The crest length is the cross-section's width at the new crest (`weir_getFlow`): a transverse or side-flow weir's is unchanged, and a trapezoidal weir's is `b + 2 z (1 − s) D`, with `z` the mean side slope. A V-notch weir that is partly open is computed as a trapezoidal weir, as in EPA SWMM: the central section `C_d · 2 z (1 − s) D · h^(3/2)` and the ends `C_d2 z h^(5/2)`, both with Villemonte's exponent 5/2. A surcharged weir's equivalent orifice is taken at its new height (`weir_setSetting`).
- **Conduits:** `STATUS` `OPEN` is 1 and `CLOSED` is 0. A closed conduit carries no flow, and every segment of a split conduit is closed with it (`dwflow.c`, `dwflow_findConduitFlow`). It still holds water: its storage stays with its end volumes, as when it is open (Section 3.1).

An orifice or weir at setting 0 is a closed structure that carries no flow (EPA SWMM's law gives zero there too).

The initial setting is the pump's status in the file, and 1 for every other link. Before each step:
1. **Pump switches.** Each pump's target is its setting. A running pump whose inlet is shallower than its shutoff depth gets target 0, and an idle pump deeper than its startup depth gets target 1 (`link_setTargetSetting`). Other links keep their targets between rule evaluations.
2. **Rules,** at every step, or at multiples of `RULE_STEP` if it is set. Steps then end at those times, as EPA SWMM's routing steps do. Each rule's premises are evaluated left to right, exactly as `controls_evaluate` does: an `OR` premise is evaluated only while the result so far is false, and an `AND` premise met with a false result ends the evaluation. So `A AND B OR C` is false whenever `A` is, and `A OR B AND C` is `(A or B) and C`. The `THEN` or the `ELSE` actions follow. A link takes the action of the first rule that acts on it, unless a later rule has a strictly higher priority. Within a rule, the action written last wins, because EPA SWMM keeps a rule's actions in reverse order.
3. **Settings.** Each link whose target differs from its setting moves to it. An orifice with an open/close time `T` (hours in the file) moves `Δt/T` of a full stroke towards it in a step of `Δt`, and reaches it once it is within that plus 0.001 (`orifice_setSetting`); its target stays between rule evaluations, so it keeps moving. Every other link takes the target at once. The time the link last changed between open and closed is recorded for `TIMEOPEN` and `TIMECLOSED` whenever the target or the setting is 0, as in `evaluateControlRules`. It starts at midnight of the start date, as in EPA SWMM.

**Premises** compare a variable, in the file's units, with a value or with another variable:
- **Node:** `DEPTH`, `HEAD`, and `INFLOW`, which is the external inflow at the start of the previous step (EPA SWMM's `newLatFlow` when its rules run; zero before the first step). For an outfall these are its stage and zero inflow. `MAXDEPTH` is the full depth as EPA SWMM leaves it after `link_validate`: a junction's maximum depth raised to the highest crown of its links, a storage unit's maximum depth, and an outfall's highest crown. `VOLUME` is a storage unit's stored volume at its depth (at most its full depth), and 0 at a junction or outfall: EPA SWMM gives those a full volume of 0, so `node_getVolume` returns 0 for them under dynamic wave routing.
- **Link:** `FLOW`; `STATUS` (a pump's or a conduit's setting); `SETTING` (a pump's, orifice's or weir's setting); `TIMEOPEN` and `TIMECLOSED`. As in EPA SWMM, an outlet's `SETTING` and an orifice's or weir's `STATUS` are missing, so a premise on them is false.
- **Link `DEPTH`** is EPA SWMM's `Link.newDepth`. A conduit's is the mean of its two end depths, at most its full depth (`dwflow.c`, `dwflow_findConduitFlow`): each end's depth is the head at that node above the conduit's invert there, at least `FUDGE` (0.0001 ft) and at most full unless the surcharge method is `SLOT`; an outfall's depth is taken off an offset at it. Where `getFlowClass` puts an end at critical depth (a free fall at an offset end that is shallower than the lesser of critical and normal depth, or wet against a dry end), `findSurfArea` puts it at that lesser depth, for the conduit's present flow. An orifice's, weir's or outlet's depth is the opening, head or crest depth that `orifice_getInflow`, `weir_getInflow` or `outlet_getInflow` record, and a pump's is 0.
- **Conduit only** (missing for other links): `FULLFLOW` (Manning's full flow, `1.486 A R^{2/3} √S / n` in cfs, then the file's units), `FULLDEPTH`, `LENGTH`, `SLOPE` and `VELOCITY`. The slope is `conduit_getSlope`'s: the drop between the offset inverts, at least 0.001 ft, over the horizontal length `√(L² − Δ²)` (over `L` if `Δ ≥ L`), at least `MIN_SLOPE`; an adverse conduit is reversed, as EPA SWMM reverses it, so its slope is positive. `VELOCITY` is `link_getVelocity`'s: the flow, in EPA SWMM's orientation of the conduit, over the area at the conduit's `DEPTH`, and 0 at depths up to 0.01 ft.
- **Inundate's geometry, not EPA SWMM's tables.** Critical depth, normal depth and a circle's area are Inundate's exact ones (Section 3.3), so a conduit's `DEPTH` at a free-falling end and its `VELOCITY` differ slightly from EPA SWMM's. EPA SWMM estimates critical depth by linear interpolation over 25 increments of the full depth (`xsect.c`, `getYcritEnum`): for a 1 ft circle it jumps from 0.959 to 1 ft between 6.15 and 6.2 cfs. Above the largest Manning flow, its normal depth is the full depth; Inundate's is the depth that carries that largest flow (0.938 of a circle's diameter). It also interpolates a circle's area in a 51-entry table. Measured from EPA SWMM's own state (`docs/results/inp-expressions.md`), EPA SWMM's functions reproduce its values to 1e-5 ft and 1e-5 ft/s, and the exact ones differ by up to 0.031 ft and 0.074 ft/s at a 1 ft conduit's free outfall, and by 0.0016 ft/s on a 2 ft conduit flowing part full.

**Named variables and expressions** are EPA SWMM's (`controls.c`, `addNamedVariable`, `addExpression`; `mathexpr.c`, ported in `mathexpr.rs`):
- `VARIABLE name = object id attribute`, or `= SIMULATION attribute`, names a premise variable. The name may not be an attribute's word.
- `EXPRESSION name = formula` names a formula of named variables defined above it, numbers and EPA SWMM's operators and functions (`+ − * / ^`, `COS`, `SIN`, `TAN`, `COT`, `ABS`, `SGN`, `SQRT`, `LOG`, `EXP`, `ASIN`, `ACOS`, `ATAN`, `ACOT`, `SINH`, `COSH`, `TANH`, `COTH`, `LOG10`, `STEP`). EPA SWMM's grammar is kept, quirks included. A `-` directly before a digit belongs to the number after an operator, a bracket or at the start, so `-2^2` is `(-2)^2`, `y - -2*y` is `y + 2y`, and `(y)-2` is two operands in a row and refused; `y - -y` is refused too. A leading `-` negates the whole product after it (`-a*b` is `-(a*b)`), and `^` binds tightest and to the right. A name in a formula is a function, else the first named variable it starts with. The square root or logarithm of a number at most 0, a power of a number at most 0 (so `-2^2` is 0), the cotangent or base-10 logarithm of 0, and a result that is not a number are 0, as in `mathexpr_eval`.
- A premise's left side is an expression, then a named variable, then an object's attribute; its right side a named variable, then an attribute, then a number. As in EPA SWMM (`match`), a word names the first expression or variable whose name it **starts with**, case ignored: with an expression `E` defined, `IF EXTRA > 1` tests `E`.
- A variable that is missing (an attribute EPA SWMM does not give that object) enters an expression as EPA SWMM's `MISSING`, −10¹⁰, and a premise whose expression is exactly `MISSING` is false.
- **Simulation:** `TIME` (elapsed), `DATE`, `CLOCKTIME`, `DAY` (Sunday is 1), `MONTH` and `DAYOFYEAR`. `TIME`, `CLOCKTIME`, `TIMEOPEN` and `TIMECLOSED` are equal within half the step (`compareTimes`). The rules' clock runs 1 ms ahead of the routing time, as EPA SWMM's does (`swmm5.c`, `getDateTime`), so `TIME > 1` is true in the step that starts at 1 h; time series settings and the times recorded for `TIMEOPEN` and `TIMECLOSED` use the same clock.

**Actions** set a conduit's `STATUS` (`OPEN`, `CLOSED`), a pump's `STATUS` (`ON`, `OFF`) or `SETTING`, or an orifice's, weir's or outlet's `SETTING`. The object must be named as `CONDUIT`, `PUMP`, `ORIFICE`, `WEIR` or `OUTLET`; EPA SWMM refuses `LINK` in an action, and so does Inundate. A fixed orifice, weir or outlet setting must lie in `[0, 1]`, and so must every value of a curve or time series that sets one (at least 0 for a pump). EPA SWMM takes any value; Inundate refuses the file when it is read rather than stop a run that reaches such a value. The value can be fixed, or modulated:
- `CURVE` looks the setting up in a curve of the left-hand value of the last comparison made, in any rule (EPA SWMM's `ControlValue`);
- `TIMESERIES` interpolates a time series at the current time, held at its ends;
- Interpolation is EPA SWMM's `table_lookup`, with the result kept between the two points' values. Exact arithmetic keeps it there; rounding can leave it an ulp outside, which EPA SWMM passes on (a setting of 1 + 2 × 10⁻¹⁶ from a curve that ends at 1);
- `PID kp ki kd` is EPA SWMM's recursive PID controller (`getPIDSetting`), on the relative error between the last comparison's two sides. It keeps its errors between evaluations, and its setting is clipped to `[0, 1]`, or to `[0, ∞)` for a pump.

A modulated action's value is updated whenever its rule selects it, even if another rule's action is taken instead, as in EPA SWMM.

Not read yet, and refused by name: rain gage premises, because Inundate has no rainfall yet.

Checked against EPA SWMM 5.2.4 on pumps and outlets (`crates/inundate-io/tests/swmm/controls.inp`, `docs/results/inp-controls.md`), on orifices, weirs and a conduit (`crates/inundate-io/tests/swmm/gates.inp`, `docs/results/inp-gates.md`), and on named variables, expressions and the node, conduit and structure premises above (`crates/inundate-io/tests/swmm/expressions.inp`, `docs/results/inp-expressions.md`).

## 7. 1D–2D coupling

- **One system.** The network's nodes and the surface's cells are volumes of the same `V(η) + T η = b`; the links between them are structures. One Newton solve per step covers both, so there is no exchange iteration, no lagged coupling, and no water made or lost at the interface. Inflow and outflow accounts are the volumes the solver moved across the system's boundary, so a balance check tests the step, not a restatement of it.
- **Manholes to surface cells:** each manhole joins the cell that holds its plan position through a two-way exchange. With `up` and `down` the higher and lower of the manhole and cell levels and `z_c` the crest:

      Q = min( c_w P √(2g) (up − z_c)^{3/2},  c_o A √(2g) (up − max(down, z_c))^{1/2} )

  The lesser of the weir and the orifice: continuous and non-decreasing in `up`, with no jump where the law changes. The orifice is regularized below 1 mm of head, as the outlet is (Section 6.1). The crest used is never below the cell's bed: water enters the manhole only if there is water on the surface.
- **Free and submerged regimes.** The tangent of the law is used as in Section 6.1, with one difference:
  - **Submerged** (both levels above the crest): the flow depends on the difference of the levels, and the exchange is an ordinary symmetric link.
  - **Free** (the lower level below the crest): the flow depends on the upstream level only. A symmetric link would let the downstream level drive it: when a draining manhole fell during a step, the orifice tangent extrapolated across the change of regime and emptied a yard 1 cm below the crest (A12-011: 234 m³ discharged instead of 225). A free exchange is solved in two passes. Pass A treats it as a clipped outflow of its upstream volume, solved exactly inside the Newton iteration (Section 6.1). Pass B moves the volumes pass A found, as fixed transfers from the upstream to the downstream volume, so the water arrives and the step conserves mass exactly. If the two volumes are joined by no other path, pass B leaves the upstream side exactly as pass A found it.
  - A submerged exchange whose lower level falls below the crest during the step is solved again as free (counted with the one-way re-solves).
  - A free exchange whose receiving level ends above the crest after pass B became submerged within the step, and one whose tangent carries water past the source's level, is solved again on its chord (Section 6.1). Outlets between volumes follow the same rules.
- **Open boundaries:** a `normal_depth` edge drains each edge cell by the Manning rating of uniform sheet flow, `Q = Δx h^{5/3} √S / n`, with `S` the bed slope across the edge. This is an outlet with `b = 5/3` to a level below the bed, so it is clipped and solved exactly. Walls need nothing: a cell edge with no face is closed.
- **Output landing.** The rest of each output interval is split into equal steps within the limits, not ended with one short step. A short step sampled the near field of the surcharging manhole at a different phase: the reported exchange flow sat at 0.5025 m³/s instead of 0.5000 (A12-010), and settled to 10⁻¹⁰ once steps were equal.
- **Surfaces from terrain** (`coupling.json`):
  - **Bed.** The bed can be an ESRI ASCII grid (`bed: {"type": "ascii_grid", "path": ...}`), in metres. Its pixels are the subgrid's pixels (Section 3.2): `sub` pixels per cell side, so the cell size is `sub` times the grid's pixel size, and the cells align with the grid's pixels. Each pixel's bed is the grid's value, unchanged. A pixel without data is refused. Ground outside the modelled area is given as a wall: pixels high enough that no water reaches them hold no water and pass none, so they act as a closed edge.
  - **Manning's n.** It can be a grid of one value per cell (`manning_n: {"ascii_grid": ...}`, aligned with the cells). A face takes the mean of its two cells' values. A single number keeps one `n` everywhere, as before.
  - **Network.** It can be read from an EPA SWMM file (`network_inp`, a path relative to the coupling file), split as `inundate run` splits it (Section 3.1). Its free and normal outfalls follow their conduits' depths between steps, as in `inundate run`. A file with control rules or pump switches is refused here for now. A node joined to the surface by a manhole does not flood out of the model as it does in `inundate run` (Section 8, flooding): its flooding link is closed, so water that rises above its rim leaves through the manhole onto the surface.
  - **Outflow points** (`outflows`). Each is a point, a width `w` and a slope `S`. It drains the cell that holds the point by the Manning rating of sheet flow, `Q = w h^{5/3} √S / n`, with `h` the depth over the cell's lowest pixel and `n` the cell's own. Like a `normal_depth` edge, it is an outlet with `b = 5/3`, clipped and solved exactly. It is how an edge that is not a straight side of the grid lets water out.
- **Inlets:** street inlets (HEC-22 capture) are exchange links with a capture law. Later.
- **1D channels and floodplains:** a 1D river or channel joins its 2D floodplain through lateral weir links along the banks. Later.
- **Rain on grid:** rainfall and infiltration enter as `P_i` sources on 2D volumes. Later.

**Evidence** (Benchmark1D2D f6151cf, its own scorer; details in `docs/results/stage2b-coupled.md`):

| Case | Criterion | Result | Gate |
| :--- | :--- | :--- | :--- |
| A12-010 manhole surcharge onto a street | exchange flow | 8.4e-9 % | 1 % |
| | street depth at normal depth | 8.0e-8 m | 3 mm |
| | continuity | 1.0e-12 % | 0.5 % |
| A12-011 flooded yard draining into a pipe | final level | +3.1 mm | 10 mm |
| | discharged volume | −1.30 % | 2 % |
| | continuity | 1.4e-10 % | 0.5 % |
| A12-012 surcharge and return | discharged volume | −7.5e-4 % | 2 % |
| | surface empty | 7.1e-5 m³ | 1.8 m³ |
| | continuity | 1.7e-9 % | 0.5 % |

A12-011's 3.1 mm is the weir's tail, not an error. With `dh/dt = −a h^{3/2}`, `a = c_w P √(2g) / A_yard`, the level over the crest is `h = (1/√h₀ + a t/2)⁻²`: even with the weir alone from the start (h₀ = 0.25 m), it is still 2.9 mm after 2 hours, and the pipe, not the weir, limited the first 20 minutes. A12-001 (Rubinato's measured manhole) is not yet run.

## 8. SWMM compatibility

**Implemented (Stage 1b, first part).** `inundate run model.inp` reads `[OPTIONS]`, `[JUNCTIONS]`, `[OUTFALLS]` (FREE, NORMAL, FIXED, gated), `[STORAGE]` and `[CURVES]` (see below), `[CONDUITS]`, `[ORIFICES]`, `[WEIRS]`, `[OUTLETS]`, `[PUMPS]` and `[CONTROLS]` (see below), `[XSECTIONS]` (every EPA SWMM shape but `STREET` and `FORCE_MAIN`; `CUSTOM` from a `SHAPE` curve and `IRREGULAR` from `[TRANSECTS]`; Section 3.3), `[INFLOWS]` (flow, time series, scale factor, baseline; as in EPA SWMM's `inflow.c`, `Q = sfactor · ts(t) + baseline`, with the series zero outside its time range and the baseline constant throughout), `[TIMESERIES]` (relative and dated entries; see below) and `[EVAPORATION]` (zero only), in CFS or CMS. Map, tag, label and report sections are skipped. SWMM's own solver controls (`HEAD_TOLERANCE`, `MAX_TRIALS`, `VARIABLE_STEP` and the like) are listed as notes. Any other section, option or element type is refused by name.

As in EPA SWMM, a line with fewer fields than SWMM requires (junctions 2, outfalls 3, cross-sections 6, conduits 7, inflows 3, time series 3) is an error. A FREE or NORMAL outfall reached by a conduit that enters above its invert sits at its invert (`node.c`, `outfall_setOutletDepth`); otherwise it takes the conduit's critical-or-normal (or normal) depth.
- **Time series** are read as EPA SWMM 5.2.4 reads them (`table.c`, `table_readTimeseries`; `datetime.c`). A line holds the series name and any number of `[date] time value` entries. A date (month, day, year separated by `/` or `-`; the month a number or its first three letters) sets the series' current day. A time (decimal hours or `H:MM[:SS]`) counts from that day's midnight, or from the simulation start while the series has seen no date. So a dateless entry after a dated one is timed from that date's midnight, not from the start. Entries may lie before the start. Times must increase strictly (`table_validate`). A series in an external file is refused. Checked against EPA SWMM 5.2.4: every node's external inflow, at 540 instants over 45 hours of a deck with all of these forms, agrees to 1.4 × 10⁻⁶ cfs (`crates/inundate-io/tests/inp_swmm.rs`; EPA SWMM looks series up 1 ms after each step's start).
- **Cross-sections** follow EPA SWMM's `link_readXsectParams`: four numeric geometry fields in the file's length unit (a `POWER` exponent and trapezoid side slopes are pure numbers), then barrels and a culvert code. Barrels are read (Section 3.3), and culvert codes (inlet control, Section 6.1). `RECT_OPEN` with sides left out of the perimeter is refused by name. For `HORIZ_ELLIPSE`, `VERT_ELLIPSE` and `ARCH`, a zero width makes the first field EPA SWMM's standard size code, and otherwise a positive third field is one. On a steady-flow deck with one conduit of each shape (`crates/inundate-io/tests/swmm/shapes_steady.inp`), every conduit carries the inflow in both engines, and the new shapes' upstream depths fall in the band of the circle, rectangle and trapezoid read before (`docs/results/inp-shapes.md`).
- **Storage units** are read as EPA SWMM 5.2.4 reads them (`node.c`, `storage_readParams`; `table.c`, `table_readCurve` and `table_validate`). Every shape is read, with the conversion of Section 6.1: `TABULAR` with a curve, `FUNCTIONAL` (`a1 a2 a0`), `CYLINDRICAL`, `CONICAL`, `PARABOLIC` (EPA SWMM's keyword for the paraboloid) and `PYRAMIDAL`. A curve's x values must increase strictly. A unit floods above its maximum depth, which, as in EPA SWMM (`link.c`, `link_setParams`), is not raised to the crowns of its conduits. The following are refused by name:
  - a maximum depth of zero;
  - a surcharge depth (a closed, pressurised unit);
  - exfiltration (`Ksat > 0`).

  An evaporation factor is listed as a note, because only zero evaporation is read. Checked against EPA SWMM 5.2.4 on six units, one per shape, filled by a hydrograph and draining through a pipe to a held outfall (`crates/inundate-io/tests/swmm/storage_units.inp`):
  - EPA SWMM's own depth–volume pairs agree with Inundate's volume functions to 1.3 × 10⁻¹⁰, which is EPA SWMM's π;
  - peak depths agree within 0.02 ft and peak flows within 0.3 % (`docs/results/inp-storage.md`).
- **Units:** converted to SI on input and back on output. Manning's `n` is the same number in both systems.
- **Open channels** are closed at their full depth, as EPA SWMM treats a full conduit: area and volume stop growing, and the convex split is that of Section 5.2.1 with `p` the running maximum of the top width.
- **Orifices** follow EPA SWMM 5.2.4's `orifice_readParams` and `orifice_validate`: `SIDE` or `BOTTOM`, with a `CIRCULAR` or `RECT_CLOSED` opening (EPA SWMM's own limit). A negative offset counts as zero. A crest below the downstream node's invert is raised to it (`link_validate`). An open/close time sets how fast a control rule moves the orifice (Section 6.2). A flap gate and a zero discharge coefficient are refused by name. The law is Section 6.1's. Checked against EPA SWMM 5.2.4 on five orifices covering free, submerged, reversing and outfall cases (`crates/inundate-io/tests/swmm/orifices.inp`). Depths agree within 0.03 ft and flows within 3 % of their peaks, except where EPA SWMM's discontinuous law cannot settle (`docs/results/inp-orifices.md`).
- **Weirs** follow EPA SWMM 5.2.4's `weir_readParams` and `weir_validate`: `TRANSVERSE`, `SIDEFLOW`, `V-NOTCH`, `TRAPEZOIDAL` and `ROADWAY` (with its road width and surface), each with the cross-section EPA SWMM requires (`RECT_OPEN`, `TRIANGULAR`, `TRAPEZOIDAL`, `RECT_OPEN`), with end contractions, the end coefficient and the surcharge flag; `*` keeps a field's default. A negative offset counts as zero, and a crest below the downstream node's invert is raised to it. Flap gates, a coefficient curve and a zero discharge coefficient are refused by name. The law is Section 6.1's. Checked against EPA SWMM 5.2.4 on five weirs, one of each type plus a surcharged one, covering free, submerged, reversing, capped and surcharged flow (`crates/inundate-io/tests/swmm/weirs.inp`). Depths agree within 0.03 ft and flows within 3 % of their peaks, except where EPA SWMM's surcharged law jumps (`docs/results/inp-weirs.md`).
- **Control rules** (`[CONTROLS]`, `RULE_STEP`) follow EPA SWMM 5.2.4's `controls.c` (Section 6.2), with the premises and actions it lists. Checked against EPA SWMM 5.2.4 on rules acting on three pumps and three outlets (`crates/inundate-io/tests/swmm/controls.inp`). These cover fixed settings with priorities, a control curve, a time series and a PID controller. Depths agree within 0.03 ft and flows within 3 % of their peaks. Where a rule switches a pump on and off at a depth, a time or a flow, both engines start it as often at report times (`docs/results/inp-controls.md`). Checked also on rules acting on two orifices, three weirs and a conduit (`crates/inundate-io/tests/swmm/gates.inp`): partial openings, an orifice's open/close time, a weir and a conduit shut, and premises on settings, status and time closed. Orifice and weir flows agree within 0.5 % of their peaks and depths within 0.02 ft, and the conduit is closed at the same report times; where it is, EPA SWMM also counts the closed conduit's water surface at its upstream node, so that node rises 5 % more slowly (`docs/results/inp-gates.md`). Checked also on named variables, expressions and the node, conduit and structure premises (`crates/inundate-io/tests/swmm/expressions.inp`), with Inundate's controls given EPA SWMM's own state so that the engines' hydraulics do not enter. The premises agree to EPA SWMM's single precision, except conduit depth at a free-falling end and conduit velocity. Those use Inundate's exact critical depth, normal depth and circle area, and differ by up to 0.031 ft and 0.074 ft/s (`docs/results/inp-expressions.md`). `MIN_SLOPE` is read for the conduit slopes, full flows and normal depths that rules read, and used nowhere else: Inundate's default hydraulics use no bed slope, and `--swmm5` mode's normal-flow limit takes its slope from the inverts alone.
- **Pumps** follow EPA SWMM 5.2.4's `pump_readParams` and `pump_validate`: a curve of type `PUMP1` to `PUMP5` from `[CURVES]` (x in volume or length units, y in flow units), an initial status `ON` (the default) or `OFF`, and startup and shutoff depths. The law is Section 6.1's. An ideal pump (`*`), a type 1 curve from a junction, and an inlet that is an outfall are refused by name. A type 5 curve runs at the speed its setting gives (Section 6.2). Checked against EPA SWMM 5.2.4 on five pumps, one of each type, from wet wells filled by the same hydrograph (`crates/inundate-io/tests/swmm/pumps.inp`). For types 3 and 4, depths agree within 0.03 ft and flows within 3 % of their peaks. On a step curve, EPA SWMM's pump alternates between steps while Inundate's settles on the step and passes the inflow. Startup and shutoff cycles agree in their depths and in the volume pumped (`docs/results/inp-pumps.md`).
- **Outlets** follow EPA SWMM 5.2.4's `outlet_readParams`: `FUNCTIONAL` (`C`, `b`) or `TABULAR` (a curve from `[CURVES]`), each `/DEPTH` (the default) or `/HEAD`, with an optional flap gate. A power law's coefficient converts as `C · (flow unit)/(length unit)^b`, and a table's points by their units. A negative offset counts as zero, and a crest below the downstream node's invert is raised to it. The law is Section 6.1's. Checked against EPA SWMM 5.2.4 on five outlets, one of each rating plus a gated one, covering free, submerged, gated and reversing flow (`crates/inundate-io/tests/swmm/outlets.inp`). Depths agree within 0.03 ft, and flows within 3 % of their peaks except where EPA SWMM's depth rating chatters between two level tanks (`docs/results/inp-outlets.md`).
- **Flooding** (`ALLOW_PONDING NO`): water above a junction's rim leaves the system. The rim is the junction's full depth plus its surcharge depth. As in EPA SWMM (`link_validate`), the full depth is at least the highest crown of the junction's conduits and of the side orifices and weirs leaving it, and at least the crest of its outlets. The water leaves through a clipped outflow of conductance 10³ m²/s, solved exactly. A flooding junction sits within millimetres of its rim.
- **`INERTIAL_DAMPING`:** `PARTIAL` (EPA SWMM's default) and `NONE` are read and applied only in the SWMM 5 compatibility mode. The core engine keeps full conduit advection at every Froude number (Section 4.3), and notes that the file's damping is not applied.
- **Conduit splitting** (`--max-segment M`, default 150 m): conduits longer than `M` become equal segments with interior volumes that have no shaft (Section 3.1). The run lists the split as a note. `--max-segment none` keeps one link per conduit.

**SWMM 5 compatibility mode (`--swmm5`, Stage 1b; first part).** For parity runs against EPA SWMM 5. It uses EPA SWMM's layout and, one by one, its hydraulic rules, ported from its public-domain source with the file named. Each rule is measured on B-EXTRAN-001 before it is added. The default engine is unchanged. Rules in this mode:
- **One link per conduit** (as `--max-segment none`).
- **`INERTIAL_DAMPING`** from the file: EPA SWMM's partial damping of conduit advection, `PARTIAL` when absent (Section 4.3).
- **`NORMAL_FLOW_LIMITED`** (`SLOPE`, `FROUDE`, `BOTH`; EPA SWMM's default when absent is `BOTH`). As in `dwflow.c` (`checkNormalFlow`): a conduit flowing forwards and not full at its upstream end is checked. The check is the slope test (upstream depth below downstream depth) under `SLOPE` or `BOTH`, and under any rule when either end is an outfall, or the Froude test (Froude number of `Q/A₁` at the upstream depth at least 1; never when an end is an outfall) under `FROUDE` or `BOTH`. A checked conduit whose dynamic flow exceeds the normal flow at its upstream end, `Q_N = (1/n) √|S₀| A₁ R₁^{2/3}`, carries the normal flow instead.
  - Inundate decides this inside the step, as a structure would: the class and the comparison use the levels at time `n`, with the dynamic flow `G − θ Δt c (η_to − η_from)`. A limited conduit becomes the tangent of `Q_N` at the upstream level, `Q = Q_N + k (Δη_from − Δη_to)` with `k = dQ_N/dh₁`, fully implicit, in the symmetric form of structures (Section 6.1), so `T` stays symmetric.
  - EPA SWMM evaluates it at each Picard iterate instead. In both engines a limited conduit's flow follows the upstream depth only.
- **Conduit momentum** as in `dwflow.c` (`dwflow_findConduitFlow`), in place of Section 4.3's conservative advection and critical-depth floor:
  - end depths `y₁`, `y₂` at least EPA SWMM's `FUDGE` (0.0001 ft) and at most full; `A₁`, `A₂`, and `A_mid`, `R_mid` at the mean depth;
  - `v = Q/A_mid`, and the Froude number at the mean depth (`link_getFroude`: zero when empty, or when a closed conduit is full);
  - the damping factor `σ` from the Froude number (Section 4.3), and the upstream-weighted `A_wtd = A₁ + (A_mid − A₁) ρ`, `R_wtd` likewise, with `ρ = σ` for a forward, not-full flow whose upstream head is at least the downstream one and `ρ = 1` otherwise. The weighting uses the Froude-based `σ` whatever `INERTIAL_DAMPING` says; only then does `NONE` set `σ = 1`. A full closed conduit has `σ = 0`;
  - `Q^{n+1} = (Q^n + dq₃ + dq₄ − g Δt A_wtd (H₂ − H₁)/L) / (1 + dq₁)`, with `dq₁ = Δt g n² |v| / R_wtd^{4/3}`, `dq₃ = 2 v (A_mid − A_old) σ` and `dq₄ = Δt v² (A₂ − A₁)/L · σ`. `A_old` is the conduit's `A_mid` of the previous step (the end-mean area if it was dry), kept in the state.
  - Inundate evaluates the coefficients at time `n` and keeps the head term θ-weighted and implicit (`c = g A_wtd / (L (1 + dq₁))`). EPA SWMM evaluates them at each Picard iterate, so its `dq₃` uses the new step's `A_mid`; Inundate's uses the last step's, one step behind.
- **End conditions** as in `dwflow.c` (`getFlowClass`, `findSurfArea`), decided at time `n` with `Q^n`:
  - heads are raised to the end inverts, and an end is wet when its depth exceeds `FUDGE`;
  - an end offset above its node (for an outfall, above the outfall's level) is held at the lesser of critical and normal depth for `|Q|` when it is shallower than that (wet at both ends), or when it is dry and the other end's head reaches its invert (`UP_CRITICAL`, `DN_CRITICAL`). Normal depth uses `|z_from − z_to| / L`;
  - a conduit with both ends dry, or with one end dry and the other end's head below the dry end's invert, carries no flow (`DRY`, `UP_DRY`, `DN_DRY`);
  - a conduit with a critical end follows its other end only. Inundate takes it, as it takes the normal flow limit, as the tangent at the time-`n` levels in the symmetric form of structures: `Q = Q* + k (Δη_from − Δη_to)`, with `Q*` the update above at the critical head and `k = θ g Δt A_wtd / (L (1 + dq₁))`. The normal flow limit is checked only for the subcritical class, as in EPA SWMM.
  - EPA SWMM's class also sets how each conduit's surface area is shared between its end nodes. Inundate's node volumes are fixed functions of level (Section 3.1), so that part is not ported (see below).
- **The mode is frozen** (owner decision, 2026-12-09: the aim is the strongest engine, not the closest copy of EPA SWMM). It stays as it is, for users who must reproduce EPA SWMM. It lives in its own module (`inundate-hydraulics/src/swmm5.rs`), and the core engine does not depend on it. No further EPA SWMM devices are ported. Accuracy work goes into the core engine, judged against analytic, laboratory and field references, not against EPA SWMM.
- **Intended differences from EPA SWMM in this mode**, measured on B-EXTRAN-001 (`docs/results/stage1b-swmm-node-storage.md`):
  - *Node storage.* EPA SWMM moves a node's depth by `dV / A_s`. Its surface area `A_s` is reassigned each step from its conduits' widths by flow class. Closed conduits keep their width at 96 % of full depth, and the EXTRAN surcharge rule applies above the crown. Inundate stores half of each conduit at each end node as a function of level, so volume is conserved exactly. As a result, EXTRAN's surge at junction 82309 arrives about 240 s early, and the heads of the 8100 branch peak 1.6 to 2.5 % low.
  - *Iteration.* EPA SWMM evaluates its terms at Picard iterates of the new step. Inundate evaluates them at time `n`.
  - *`MAXVELOCITY` and the dry-node rule* are not ported.

**Measured (B-EXTRAN-001, `docs/results/stage1b-extran.md`): not yet within the 1 % parity gate.** One link per long steep conduit, with link areas at the mean end depth, oscillates at steady inflow and admits a second, surcharged state; segments of 150 m or less remove both. With segments, the remaining differences are SWMM's numerical diffusion (single-link fronts arrive early, recessions tail late), which refinement cannot match. The open decisions are listed in the results file.

- **Input:** reads EPA SWMM 5.2 `.inp` files. Unsupported sections are reported, never ignored silently. A modern input format (with the 2D mesh and terrain) comes later.
- **Hydrology (Stage 3; first part implemented).** Runoff is EPA SWMM 5.2.4's, ported routine by routine into `inundate-hydrology` from its public-domain source (`runoff.c`, `subcatch.c`, `gage.c`, `infil.c`, `lid.c`, `lidproc.c`, `odesolve.c`, `datetime.c`; each Rust file names its source). The aim is EPA SWMM's numbers to the last bit, so the port keeps EPA SWMM's internal US units and conversion factors, its order of operations, its single-precision report values and its quirks (for example `Fe = MAX(Fe, Fmax)` in modified Horton, and LID units listed in reverse of input order). Read:
  - `[RAINGAGES]` from `[TIMESERIES]`, as `INTENSITY`, `VOLUME` or `CUMULATIVE`, including gages that share a series (EPA SWMM's co-gages); `[SUBCATCHMENTS]`, with an outlet that is a node or another subcatchment; `[SUBAREAS]`, with internal routing (`OUTLET`, `IMPERVIOUS`, `PERVIOUS` and a percentage); `[INFILTRATION]` by `HORTON`, `MODIFIED_HORTON`, `GREEN_AMPT`, `MODIFIED_GREEN_AMPT` and `CURVE_NUMBER`; `[LID_CONTROLS]` and `[LID_USAGE]` for all eight LID types, with underdrains to a node or a subcatchment; the options `INFILTRATION`, `WET_STEP`, `DRY_STEP` and `DRY_DAYS`.
  - Refused by name: rain files, snow packs, groundwater, RDII, LID underdrain control curves, LID pollutant removals, LID report files, and runoff sent to an outfall. Evaporation stays zero only, as for storage units.
  - **Coupling.** Runoff in EPA SWMM 5 does not read the hydraulics (with no ponding, groundwater or outfall run-on), so the whole runoff record is computed before routing, on EPA SWMM's wet and dry steps. Each node's inflow is then the piecewise-linear series through the runoff times, which is EPA SWMM's own interpolation between runoff steps (`subcatch_getWtdOutflow`). Inundate's hydraulics take its exact mean over each of their steps, as for any `[INFLOWS]` series; EPA SWMM's routing takes its value at the step's end. So the inflow volume is conserved exactly, and the two engines' routed results differ by that choice as well as by their hydraulics.
  - **Checked against EPA SWMM 5.2.4** (`crates/inundate-io/tests/hydrology_swmm.rs`). On the Drexel_Campus demo model (97 subcatchments, Horton, green roofs, permeable pavement and bio-retention cells, 30 h) and on a synthetic SI deck with every infiltration method, every gage form, internal routing, subcatchment outlets and all eight LID types, every subcatchment's runoff and rainfall at every report time is EPA SWMM's to the bit (with Drexel's 5 min report step, 34,920 runoff values). EPA SWMM reports the evaporation and infiltration rates of the runoff step its routing is in at the report time, which is the step ending there or the next one depending on where the routing steps fall; the test accepts either. The references were written on Linux; other platforms' maths libraries round `exp`, `ln` and `powf` differently in the last bit, so there the test allows 10⁻⁶ of the peak.
  - Still to port: snowmelt, groundwater, RDII and evaporation.
- **Hydraulics:** Inundate's hydraulic method differs from SWMM's dynamic wave **by design**, so bit-for-bit agreement is neither expected nor wanted. Parity has three parts:
  1. agreement within stated tolerances with EPA SWMM on reference networks where EPA SWMM's own continuity error is small;
  2. exact agreement on the analytic Benchmark1D2D cases;
  3. documented, intended differences where EPA SWMM is known to be wrong (for example the surcharge continuity defects found in 2026). Each is backed by a test.
- **Output:** EPA SWMM binary output and report files, so existing post-processors work. Modern formats come later.

## 9. Architecture

A Rust workspace of focused crates:

| Crate | Role |
| :--- | :--- |
| `inundate-geom` | Cross-section and subgrid geometry: exact formulas, SWMM shape tables, pixel volume functions |
| `inundate-mesh` | The volume–link graph, the 2D mesh and the terrain pyramid |
| `inundate-linalg` | Sparse SPD storage, Cholesky, PCG, AMG; CPU first, GPU behind a feature flag |
| `inundate-hydraulics` | Sections 4 to 7: the time step, nested Newton and structures |
| `inundate-hydrology` | Section 8 ports from EPA SWMM 5 |
| `inundate-io` | `.inp` reader, SWMM output writer, later formats |
| `inundate-cli` | Command-line runner |
| `inundate-py` | Python bindings (PyO3), later |

Engineering rules:
- **Data layout:** structure-of-arrays for the solver state.
- **Precision:** `f64` throughout unless a measured case justifies otherwise.
- **Safety:** no `unsafe` outside the GPU backend.
- **Overflow:** overflow checks stay on in release builds.

## 10. Verification gate

**Enforced now** (`.github/workflows/ci.yml`, on every pull request and on `main`):

1. **Formatting and lints:** `cargo fmt --check` and `cargo clippy -D warnings`, on Linux, macOS and Windows.
2. **Unit and randomized property tests,** in debug and release builds on the same three platforms. The randomized tests use `inundate-testkit`'s seeded generator (deterministic, not `proptest`) and cover:
   - mass conservation of single steps on random networks, with and without structures;
   - monotone convergence of the nested Newton iteration on random mixed networks;
   - the shape of every volume function (zero below the bed, non-decreasing slopes, right derivatives, the convex split);
   - the symmetric matrix and graph Laplacian assembly.
3. **Benchmark1D2D Track A** cases in scope, scored by Benchmark1D2D's own scorer at a pinned commit and checked by `scripts/check_scorecards.py`, which lists the expected passes and the known failures. The slow EA Test 4 is skipped in CI.
4. **Lean 4 proofs** in `proofs/` (Section 10.2), built with `lake build` against a pinned Lean toolchain and Mathlib release, and replayed by Lean's kernel checker (`leanchecker`). Warnings are errors, so a `sorry` fails the build, and `InundateProofs/Axioms.lean` fails it if any theorem depends on an axiom beyond Lean's standard three.

**Planned, not yet enforced:**

5. **Property tests stated as invariants** beyond mass: non-negative volumes, and structure flows within their laws (issue #14).
6. **Parity tests** against a pinned EPA SWMM 5.2.4 build, with tolerances stated in the test. B-EXTRAN-001 is scored but is a known failure (Section 8).
7. **Sharing proofs with the FloodLean gate** where a theorem is general enough.
8. **Parser fuzzing** for the `.inp` reader, run on a schedule.

A change that moves any benchmark number must say so in the pull request, with before and after values. Moving the pinned Benchmark1D2D commit is such a change.

### 10.1 Recorded results

Speed and accuracy figures in any document come only from recorded runs: commit, machine, input hash and command.

### 10.2 Lean targets (Stage 1 and 2)

1. The `T` of Section 4.2 is symmetric, with non-positive off-diagonals and zero row sums on interior volumes. It is positive definite under the condition of Section 3.4.
2. A single step conserves mass exactly when the nonlinear system is solved exactly. **Proved** (`proofs/InundateProofs/MassConservation.lean`, theorem `step_conserves_mass`).
   - *Statement.* Volumes and links form a finite graph; each link runs from a volume or a fixed-head boundary to another, positive flow from its `from` end to its `to` end. Each link carries one flux `F_j` for the step, and each volume a source `P_i`. If every volume meets the continuity equation of Section 4.2, `V_i^{n+1} = V_i^n + Δt (Σ_j s_ij F_j + P_i)`, then `Σ_i V_i^{n+1} − Σ_i V_i^n = Δt (Σ_i P_i + B)`, where `B` is the flux through links that start at a boundary minus the flux through links that end at one. This is the quantity the engine reports as `mass_error` when it is not zero.
   - *Hypotheses.* Only that the same `F_j` leaves one end of link `j` and enters the other. `F_j` may be `θ Q_j^{n+1} + (1 − θ) Q_j^n`, a limited flux (the limiter scales it at both ends), a structure's or a pump's flow; the volume functions and levels are arbitrary. So the result covers every momentum model, every `θ`, wet or dry faces, and 1D, 2D and 1D–2D links alike.
   - *Solved to a tolerance* (`mass_error_eq_sum_residuals`). If each continuity equation is met only to a residual `ρ_i`, the step's mass error is exactly `Σ_i ρ_i`: nothing in the scheme except the solve adds to it.
   - *Not covered.* The proof is over exact arithmetic (any commutative ring, so ℚ and ℝ); `f64` rounding is not modelled. That the Rust code builds each volume's equation this way is checked by the randomized mass-conservation tests (gate item 2), not by the proof.
3. Pixel volume functions are non-decreasing, convex and piecewise linear. The circular-conduit volume function has the stated convex/concave split. This builds on the A1D-001 proofs in FloodLean and cites Bob Dickinson's SwmmXsect.
4. The nested Newton hypotheses hold for every volume function the code can build.

## 11. Stage plan

No stage has met its whole exit criterion yet. Met so far: the property tests of Stage 1a; A1D-001 to A1D-005 (Stage 1b); Thacker and MacDonald (A2A-001, A2A-010, A1F-001) and EA Test 4 (Stage 2a); the analytic coupled cases A12-010 to A12-012 (Stage 2b); Lean target 2 (Stage 1a). Not met: Lean target 1 (Stage 1a); EXTRAN parity (Stage 1b, B-EXTRAN-001); SWASHES A1F-040 and the other EA cases (Stage 2a); A12-001 (Stage 2b). Results are in `docs/results/` and `docs/STATUS.md`.

| Stage | Contents | Exit criterion |
| :--- | :--- | :--- |
| 0 | This spec, reviewed | Owner sign-off on Section 12 |
| 1a | `geom`, `mesh`, `linalg` (CPU), nested Newton on synthetic networks | Property tests and Lean targets 1–2 |
| 1b | Conduits, nodes, outfalls, structures; `.inp` hydraulics sections | A1D-001 to A1D-005 pass; EXTRAN parity on reference networks |
| 2a | 2D subgrid surface, rain on grid | SWASHES, Thacker, MacDonald and EA cases in Benchmark1D2D |
| 2b | 1D–2D exchange links in the same system | A12-* coupled cases |
| 3 | Hydrology ports | Routine-level parity with EPA SWMM 5 |
| 4 | Quality, controls in full, Python bindings, GPU backend | Benchmark1D2D A1P-030 and parity |

## 12. Decisions (adopted 2026-12-09)

The owner delegated these decisions. The recommended option was adopted in each case, and any of them can be reopened by a spec change.

1. **Default momentum model:** full momentum with the conservative advection of Section 4.3, option 1: Stelling–Duinmeijer on 2D faces, the damped form on conduits. Local inertial and diffusion wave are options.
2. **Conduit segmentation:** conduits longer than 150 m are split into equal segments by default (`--max-segment`, owner decision 2026-12-09, issue #13). One link per conduit, SWMM's layout, is `--max-segment none`. It was the default until the EXTRAN runs showed that one link per long, steep conduit, with mean-depth areas, oscillates at steady inflow and admits a second, surcharged state. Segments of 150 m or less removed both (`docs/results/stage1b-extran.md`). A SWMM compatibility mode for parity runs (one link per conduit, with SWMM's rules) is `--swmm5` (Section 8).
3. **Units:** SI internally. SWMM's US units are converted when input is read and output written.
4. **GPU backend:** deferred to Stage 2. Stage 1 is CPU only.
5. **Rust and platforms:** the latest stable Rust (1.97 at adoption), edition 2024. CI on Linux, Windows and macOS.

## 13. References

All DOIs were checked against Crossref on 2026-12-09, and de Almeida and Bates (2013) on 2026-12-11.

- Napov, A., and Notay, Y. (2011). Algebraic analysis of aggregation-based multigrid. *Numer. Linear Algebra Appl.* 18, 539–564. doi:10.1002/nla.741
- Vaněk, P., Mandel, J., and Brezina, M. (1996). Algebraic multigrid by smoothed aggregation for second and fourth order elliptic problems. *Computing* 56, 179–196. doi:10.1007/BF02238511
- de Almeida, G. A. M., and Bates, P. (2013). Applicability of the local inertial approximation of the shallow water equations to flood modeling. *Water Resour. Res.* 49, 4833–4844. doi:10.1002/wrcr.20366
- Bates, P. D., Horritt, M. S., and Fewtrell, T. J. (2010). A simple inertial formulation of the shallow water equations for efficient two-dimensional flood inundation modelling. *J. Hydrol.* 387, 33–45. doi:10.1016/j.jhydrol.2010.03.027
- Brugnano, L., and Casulli, V. (2008). Iterative solution of piecewise linear systems. *SIAM J. Sci. Comput.* 30, 463–472. doi:10.1137/070681867
- Casulli, V. (1990). Semi-implicit finite difference methods for the two-dimensional shallow water equations. *J. Comput. Phys.* 86, 56–74. doi:10.1016/0021-9991(90)90091-E
- Casulli, V. (2009). A high-resolution wetting and drying algorithm for free-surface hydrodynamics. *Int. J. Numer. Meth. Fluids* 60, 391–408 (online 2008). doi:10.1002/fld.1896
- Casulli, V., and Stelling, G. S. (2011). Semi-implicit subgrid modelling of three-dimensional free-surface flows. *Int. J. Numer. Meth. Fluids* 67, 441–449. doi:10.1002/fld.2361
- Casulli, V., and Zanolli, P. (2012). Iterative solutions of mildly nonlinear systems. *J. Comput. Appl. Math.* 236, 3937–3947. doi:10.1016/j.cam.2012.02.042
- Casulli, V., and Stelling, G. S. (2013). A semi-implicit numerical model for urban drainage systems. *Int. J. Numer. Meth. Fluids* 73, 600–614. doi:10.1002/fld.3817
- Casulli, V. (2019). Computational grid, subgrid, and pixels. *Int. J. Numer. Meth. Fluids* 90, 140–155. doi:10.1002/fld.4715
- Stelling, G. S., and Duinmeijer, S. P. A. (2003). A staggered conservative scheme for every Froude number in rapidly varied shallow water flows. *Int. J. Numer. Meth. Fluids* 43, 1329–1354. doi:10.1002/fld.537
- Volp, N. D., van Prooijen, B. C., and Stelling, G. S. (2013). A finite volume approach for shallow water flow accounting for high-resolution bathymetry and roughness data. *Water Resour. Res.* 49, 4126–4135. doi:10.1002/wrcr.20324
- Zijlema, M. (2019). The role of the Rankine–Hugoniot relations in staggered finite difference schemes for the shallow water equations. *Computers & Fluids* 192, 104274. doi:10.1016/j.compfluid.2019.104274
- Schall, J. D., Thompson, P. L., Zerges, S. M., Kilgore, R. T., and Morris, J. L. (2012). *Hydraulic Design of Highway Culverts*, 3rd ed. Hydraulic Design Series No. 5, FHWA-HIF-12-026. Federal Highway Administration.
- Rossman, L. A. (2017). *Storm Water Management Model Reference Manual Volume II – Hydraulics.* EPA/600/R-17/111.
- Rossman, L. A., and Simon, M. A. (2022). *Storm Water Management Model User's Manual Version 5.2.* EPA/600/R-22/030.
