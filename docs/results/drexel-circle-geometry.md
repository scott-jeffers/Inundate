# Cheaper circle geometry: Drexel_Campus from 8.6 s to 5.5 s

Drexel_Campus (`crates/inundate-io/tests/swmm/drexel_campus.inp` at its own 5 min report step; 117 junctions, 114 circular conduits, runoff from 97 subcatchments, 30 h, 5 s steps) is a small, fast 1D model. On it, Inundate took 8.6 s where EPA SWMM 5.2.4 takes 1.3 s.

## Where the time went

Callgrind on main (`72aa363` plus the runoff port, #103), first 16 h, 37.1 × 10⁹ instructions:

| inclusive | function |
|---|---|
| 20.4 % | `critical_depth` (Brent's method in `ln h` to 5 × 10⁻¹⁴: an `exp`, two `ln`, an `asin` and a `sin` per evaluation, about 11 evaluations) |
| 16.5 % | `Section::area` (`asin` and `sin`) |
| 16.0 % | `pcg` |
| 8.6 % | `Section::mean_area` (adaptive Gauss–Legendre on short intervals, about 24 area evaluations a call) |
| 5.2 % | `stable_dt` (recomputes the critical depth the next step caches again) |

`sin`, `asin` and `log` from libm alone were 26 % of all instructions.

## The change (spec 3.3)

1. **Area and width from one `asin`.** `sin θ = 4 s c (1 − 2 s²)` with `s = √(h/d)`, `c = √((d − h)/d)`, and `T = 2 d s c`. Over 10⁵ depths the area agrees with `θ − sin θ` to 3.2 × 10⁻¹³ of itself (worst at `h/d = 1.6 × 10⁻⁴`, where `θ − sin θ` cancels in both forms).
2. **Critical depth by safeguarded Newton** on `q² T − g A³`, from the small-flow limit `(9 q²/(8 g d))^{1/4}`. Over 30 diameters (0.2 to 3.1 m) × 4,000 flows (10⁻¹⁶ to 10² m³/s), it agrees with Brent's method to 3.6 × 10⁻¹³ of itself. Against a 40-digit root (mpmath) at `d = 0.704 m`, `q = 3.32 m³/s`, near the crown, it lands on the correctly rounded value once `c` comes from `d − h` (from `1 − h/d` it was 6.9 × 10⁻¹⁴ off).
3. **Short mean-area intervals clear of the rims** take one 8-point Gauss rule instead of the adaptive one (`A` is analytic there, and the rim is at least 50 interval lengths away).
4. `x^{1.5}` as `x √x` in the closed-form mean area.

## Results

**Speed** (wall clock, three alternating runs each, 4-core Xeon 2.1 GHz, timing result): main 9.08, 8.74, 8.93 s; this change 5.65, 5.57, 5.72 s. That is 1.58× faster. EPA SWMM 5.2.4 takes 1.31 s on the same machine.

**Results move, but far less than the step's own error.** Node depths (the model is in US units, so in feet; an earlier version of this note gave them in metres by mistake) at every 5 min report time, against main and against main run at a quarter of the Courant number with steps of at most 0.5 s ("tight"):

| | p99 | max | mean |
|---|---|---|---|
| main vs tight | 3.70 × 10⁻² ft | 0.715 ft | 1.82 × 10⁻³ ft |
| this change vs tight | 3.70 × 10⁻² ft | 0.715 ft | 1.82 × 10⁻³ ft |
| this change vs main | 4.3 × 10⁻⁴ ft | 2.32 × 10⁻² ft | 1.6 × 10⁻⁵ ft |

Inflow and outflow volumes are unchanged to the printed 10⁻³ m³ (10,332.161 m³ in, 10,301.011 m³ out). Solver work fell slightly (168,262 against 168,771 linear solves).

**Why a 10⁻¹³ change moves depths by up to 0.023 ft.** The largest difference is at MH079 at 2,700 s, while dry pipes first wet. With 5 s steps, main's depth there rises to 0.057 ft and falls back to 0.040 ft. This change rises smoothly to 0.034 ft, and the tight run to 0.031 ft. Changing only the area formula (change 1) moves C094's flow at 1,800 s from 0.0053 to 0.0077 cfs. So the engine at 5 s steps amplifies rounding while dry pipes wet, a property of main and not of this change. Over the first 90 minutes both builds sit 2.1 × 10⁻² ft (p99) from the tight run.

**Gates.** `cargo test --workspace --release` passes, including `critical_depth_agrees_with_bisection` (3,000 circles and trapezoids within 10⁻¹³ of the depth). The quick gate runs in CI.

## Open

- Main's 0.715 ft largest difference from the tight run (5 s steps, at the storm peak) is worth its own study: the time step, not the geometry, sets accuracy on this model. Studied in `drexel-empty-manholes.md`.
- Still in the profile: the conjugate gradient, allocations in `newton::solve`, and `stable_dt`'s repeat of the step's critical depths.
