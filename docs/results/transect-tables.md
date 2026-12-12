# Transect geometry in closed form

**Change (spec 3.3, 4.2).**

- **Area.** An `IRREGULAR` section's area was summed slice by slice on every call. Between two consecutive station depths the transect's top width is linear in depth, so the area is a quadratic. It is now stored once per station depth (the area there, the width, and the width's slope) and evaluated in constant time.
- **Pressure area.** The integral `∫ A dh` behind the pressure area (spec 4.2) was an adaptive Gauss–Legendre quadrature of the area. It is now a sum of cubic pieces in closed form.

Both are exact for the polyline. Nothing in the method changes.

## How it was found

A callgrind profile of 6 steps from the Exton_2D snapshot at t = 4,200 s (main at the PR 85 merge):

- `TransectCurve::area` took 41.7 % of all instructions (inclusive), and `Section::mean_area` 28.6 %, almost all of it in the area quadrature. Each slice also computed its wetted length with `hypot` (9.8 %), whether or not the caller needed it.
- The CG solver took 9.8 %.

## Results

**Instructions** (callgrind, 6 steps from the snapshot):

| | total | in `step` |
|---|---|---|
| before | 26.66 × 10⁹ | 22.55 × 10⁹ |
| after | 14.16 × 10⁹ | 10.40 × 10⁹ |

The step's instructions fell 2.17x. The rest of the total is reading the model.

**Wall time** for 80 steps from the snapshot. These are single runs on a shared machine, alternated:

| run | before | after |
|---|---|---|
| 1 | 42.1 s | 29.2 s |
| 2 | 40.3 s | 22.2 s |

**Identity.**

- **Exton levels:** after 80 steps they agree with main's to 9.1 × 10⁻¹¹ m (99th percentile 4 × 10⁻¹⁴ m). The solver counts are the same, except CG iterations, 55,429 against 55,414.
- **Transects test model:** `transects.inp` reports agree to the last printed digit (10⁻⁹ cfs).
- **`culverts.inp`:** identical.
- **Quick gate:** 13/13, every result file byte-identical.

**Test.** `transect_tables_match_its_slices` checks 200 random transects at 41 depths each:

- the area against the slice sum, to 10⁻¹² of the full area;
- the top width against the slices;
- the integral against Gauss–Legendre between the knots.

Without the cuts at the knots, the quadrature itself was off by 10⁻⁷ relative on one case. A 2 × 10⁶-point midpoint sum agreed with the closed form to 10⁻¹⁴, so the closed form is the more accurate of the two.

**Next in the profile.** After this change, a step's instructions go to:

- the Newton solve, 48 % of the total, of which CG is 18 %;
- `Vec` allocation and copying in `solve_links`, about 11 %;
- the culvert hinge tables, which are rebuilt in every pass, 6 %.
