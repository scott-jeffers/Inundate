# A moving pressurization front: the conservative conduit pressure term (spec 4.1)

**A conduit's pressure term now uses the mean flow area over its two end depths at the new levels: `g Ā Δη` is the difference of the hydrostatic forces, and momentum is conserved across a jump. On a pipe filling from a fixed head, the flow behind the pressurization front moves from 6.2 % low to 0.19 % low, and the front speed from 4.9 % slow to 0.24 % slow.** The cost is 2 to 11 % more run time on the Benchmark1D2D cases and 32 % on EXTRAN. Other results move by less than their scores' precision.

- **Inundate:** branch `pressure-area`, at the commit that last changed this file, on `main` at `7bc8ac3`. Release build, default settings unless stated.
- **Benchmark1D2D:** `0f10e14`, its own scorer, through `scripts/score_benchmark1d2d.sh` with `SKIP_SLOW=1`. The gate passes 13/13, with the known failures B-EXTRAN-001 and A1F-010.

## The case and its exact solution

A horizontal, frictionless circular pipe, D = 1 m and 600 m long, holds still water y₀ = 0.5 m deep against a dead end. At t = 0 a fixed level H = 1.5 m is applied at its entrance. A full column advances behind a jump to the still water, and the solution is self-similar: the front moves at a constant speed `c`, and behind it the flow `Q` is uniform. The water ahead is undisturbed, because its gravity wave speed, √(g A₀/T₀) = 1.96 m/s, is below `c`.

- **Mass across the jump:** `Q = c (A_f − A₀)`.
- **Momentum over the pipe.** The pipe's momentum, `Q x_f`, grows at `Q c`. With advection: `Q c = Q²/A_f + g (I(H) − I(y₀))`, where `I(h) = ∫₀ʰ A dy` is the hydrostatic force over `ρ g`, and `I(H) = A_f (H − D/2)` once the pipe is full. Without advection (local inertial), the `Q²/A_f` term drops.
- **Solution, g = 9.80665 m/s².** With advection, `Q = 2.32538 m³/s` and `c = 5.92153 m/s`. Without, `Q = 1.64429 m³/s` and `c = 4.18715 m/s`.

Because the solution is self-similar, a grid of conduits L long at time t gives the same solution as L/4 at t/4. Refinement therefore does not reduce an error in the jump conditions. On `main` the errors were the same on 40, 20, 10 and 5 m conduits.

## The defect

On `main`, a conduit's pressure area was its area at the mean of its end depths at time `n`, while the level difference it multiplied was the one at `n + 1`. Away from the front this lag is a first-order time error, like the scheme's others. At the front it was not. Each time a node filled, its level jumped within one step. The impulse that stopped the water entering it acted on the area the next conduit had before the jump, not after, and the column lost momentum. With local inertia only, the pressure term is the only term at stake. In an intermediate experiment, the mean area was taken over the time-`n` depths, without re-solving. The full column was then not steady: its levels fell 0.44 m along 300 m. The pipe's momentum was 9 % below `g ΔI t`, the momentum the boundary forces had put in.

A second cause is EPA SWMM's partial inertial damping, which is on by default. It removes advection from conduits above Froude number 1, and the nearly full conduits at the front are such conduits.

## The fix

`Ā = (I(h_r) − I(h_l)) / (h_r − h_l)`, at the end depths of the θ-weighted levels of the step (spec 4.1). The step is solved with `Ā` at the time-`n` levels, then re-solved with `Ā` at the levels found, until no conduit's `Ā` would change by more than 3 × 10⁻³ of its full area. `Section::mean_area` evaluates `I` in closed form for circles, and otherwise by adaptive Gauss–Legendre on each smooth piece of the shape.

## Evidence

**Test** (`crates/inundate-hydraulics/tests/step.rs`, `a_pressurization_front_conserves_momentum`): 5 m conduits, dt = 0.25 s, no damping. The flow is taken at 80 s, and the front speed from the volume-based front positions between 60 and 80 s. On `main` the test fails: the local-inertial flow is 4.4 % low.

| Model | | `main` | This change |
| :--- | :--- | ---: | ---: |
| Local inertial | flow | −4.43 % | −0.16 % |
| | front speed | −4.45 % | +0.02 % |
| Full momentum, no damping | flow | −6.2 % | −0.19 % |
| | front speed | −4.9 % | −0.24 % |
| Full momentum, damping on (default) | flow | −8.1 % | −4.1 % |

The `main` figures with full momentum are from the probe used to find the defect, on the same grid and at the same times.

**Damping.** With EPA SWMM's partial inertial damping, the default, the flow is still 4.1 % low. That error is the damping's, not the pressure term's. Turning the damping off by default is a separate question with its own evidence, which is not addressed here.

**Iteration tolerance** (no damping, same grid). Flow behind the front, against the exact 2.32538 m³/s:

| Tolerance (fraction of full area) | Flow | EXTRAN run time | A12-012 run time |
| :--- | ---: | ---: | ---: |
| No re-solves | 2.18072 | 1.44 s | 1.61 s |
| 10⁻² | 2.32534 | 1.67 s | 1.65 s |
| **3 × 10⁻³ (chosen)** | 2.32103 | 1.80 s | 1.70 s |
| 10⁻³ | 2.32043 | 1.94 s | 1.78 s |
| 10⁻⁶ of the flow, plus 10⁻⁹ m³/s | 2.32020 | 4.12 s | 2.84 s |

The run times in this table are best of 5 runs on one machine, so they can be compared within the table. The converged iteration gives 2.32020, and 3 × 10⁻³ is within 4 × 10⁻⁴ of it, below the scheme's own error of 2 × 10⁻³. At 10⁻² the flow happens to be closer to the exact value, but it is 2 × 10⁻³ from the converged iteration: as large as the scheme's error, so the agreement is not earned.

**Cost**, best of 5 runs (2 for A12-010), the same machine, CLI release builds of `main` and this change:

| Case | `main` | This change | |
| :--- | ---: | ---: | ---: |
| B-EXTRAN-001 | 1.370 s | 1.807 s | +32 % |
| A12-010 | 20.16 s | 20.67 s | +2.5 % |
| A12-011 | 3.977 s | 4.309 s | +8 % |
| A12-012 | 1.573 s | 1.656 s | +5 % |
| A1D-001 | 0.485 s | 0.535 s | +10 % |
| A1D-002 | 0.029 s | 0.031 s | +6 % |
| A1D-005 | 0.322 s | 0.357 s | +11 % |

**Gate** (13/13 before and after). The changes are all small:
- A1D-005's worst depth error goes from 0.663 to 0.665 mm.
- A1D-001's, -002's and -005's flow errors stay at the 1e-9 level.
- A12-011's final level goes from 3.2376 to 3.2380 mm.
- A12-012's surface volume goes from 4.6e-4 to 3.9e-4 m³.
- EXTRAN's volume difference from EPA SWMM 5.2.4 goes from 5.24 % to 5.23 %, and its worst peak stays at −10.36 %.

The 2D cases are untouched.

**Property test** (`crates/inundate-geom/tests/properties.rs`, `mean_area_is_the_mean_of_the_area`). It runs on 400 random circles, trapezoids and shapes of every kind, over ranges to 1.6 times full depth and very short ranges. `Ā` must:
- match a 200,000-panel integral to 10⁻⁶ of the full area;
- add up over adjacent ranges to 10⁻⁹;
- lie between the end areas;
- be symmetric in its ends;
- be the area itself on an empty range.
