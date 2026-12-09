# Experiment: S–D in velocity form, with a per-cell Courant limit (not adopted)

Follow-up to `experiment-stelling-duinmeijer.md`, made to inform the owner's decision on the 2D advection scheme. Everything here is opt-in through environment variables on top of `--stelling-duinmeijer`; the defaults are unchanged and the existing tests pass.

| Variable | Effect |
| :--- | :--- |
| `INUNDATE_CFL2D=1` | `stable_dt` also limits each cell's summed outflow rate, `Δt Σ_out |u_f| / L_f ≤ C`, over all of its outflowing faces (the positivity condition of Zijlema 2019, eq. 38, in 2D). A 1D strip has one outflowing face per cell, so 1D results are unchanged. |
| `INUNDATE_SDU=1` | The face velocity is the momentum state, `u^n = Q^n / A^{n-1}` (Casulli 1990; S–D 2003; D-Flow FM), and the update is `G = A^n (u^n − Δt adv_u)`. The momentum-conservative branch divides by `h̄`, the mean cross-section of the two cells (volume over length), not by the face area. The `u Δq̄` correction of the Q-consistent variant is not used. |
| `SD_MIN` | Film depth below which a face carries no advection (default 1e-3 m). |
| `SD_BRANCH=momentum` or `energy` | Forces one S–D branch everywhere. |
| `SD_WETU=1` | A face that wets this step starts from its upwind neighbour's velocity. |
| `SD_FRCUT=1` | No advection on faces at Froude ≥ 1. |

Benchmark1D2D at `d5ac4a7` (its own scorer, without PR #20, so A12-010's `exchange_flow` cannot be read). Default Courant 0.9 unless stated.

## A12-010: the oscillation is a time-step stability limit

The Q-consistent S–D variant (`--stelling-duinmeijer`, no other change), street depth at P1 over the last 12 minutes:

| Courant | P1 depth, mm |
| :--- | :--- |
| 0.9 (default) | 72.6 to 84.6, irregular |
| 0.8 | 77.3, steady |
| 0.7, 0.6, 0.5, 0.4, 0.3 | 77.7, steady (normal depth 77.7) |
| 0.9 with `INUNDATE_CFL2D=1` | 77.7, steady (4,714 steps instead of 2,072) |

Below the manhole, `(|u| + |v|) / max(|u|, |v|)` reaches 1.18 to 1.20 at cell centres. So at Courant 0.9 per face, the per-cell sum exceeds 1 (0.9 × 1.2 ≈ 1.08), and at 0.8 it is just under. The per-face limit of spec 4.4 does not bound the explicit 2D advection.

## All cases

| Case | Damped (default) | S–D Q-consistent + CFL2D | S–D velocity form + CFL2D |
| :--- | :--- | :--- | :--- |
| A1F-040 bump | L1 1.4 mm, order 0.26 ❌ | 0.48 mm, **0.98** ✅ | 0.52 mm, **0.98** ✅ |
| A12-010 street depth (3 mm) | 8.4e-8 m ✅ | 4.6e-8 m ✅ | 2.5e-8 m ✅ |
| A12-011, A12-012 | ✅ | ✅ | ✅ |
| A1F-001 | order 1.03 ✅ | 1.03 ✅ | 1.03 ✅ |
| A1F-043 | ✅ | ✅ | ✅ |
| A2A-010 | order 0.745 | 0.745 | 0.754 |
| A1F-010 volume front (9.8 m) | −129 m ❌ | −137 m ❌ | **−52 m** ❌ |
| A2A-001 Thacker | L1 5.9e-6, order **0.86** ✅ | 9.2e-6, 0.60 ❌ | 8.8e-6, 0.63 ❌ |

## A1F-010 in the velocity form

At 60 s on the 1.25 m grid (Courant 0.5, `SD_MIN=1e-6`), the rarefaction body is close to Ritter's: at x = 1100.6 m, h 0.220 m (exact 0.238) and u 3.33 m/s (exact 3.21). The tip still stops near 1,280 m instead of 1,376 m. Volume-front error (scorer's definition, computed by script) on the 10, 5, 2.5 and 1.25 m grids:

| Variant | Error, m |
| :--- | :--- |
| Courant 0.9 | −54, −61, −72, −52 |
| Courant 0.5, `SD_MIN=1e-6` | −34 (5 m), −36 (1.25 m) |
| Courant 0.25, `SD_MIN=1e-8` | −29 (5 m), −25 (1.25 m) |
| Courant 0.5, `SD_BRANCH=momentum` | −42, −41 (5 and 1.25 m) |
| Courant 0.5, `SD_BRANCH=energy` | −114, −122 (5 and 1.25 m) |
| Courant 0.5, `SD_WETU=1` | −26, −28, −32, −35 |

So the velocity form is the right state (the lag more than halves), but the wetting front needs its own treatment: the error does not fall with the grid.

## Thacker

`SD_FRCUT=1` and `SD_BRANCH=momentum` move the order only between 0.63 and 0.66. The loss against the damped scheme (0.86) is therefore not the Froude cut or the branch switch. The next suspects are the face depth on the drying shoreline (the higher of the two levels here; S–D, Zijlema and D-Flow FM use the upwind depth, and 3Di offers an upwind cross-section limiter for thin layers on slopes) and `h̄` on film faces.

## Aside

`--local-inertial` on A12-010 at the default 10 s step gives a street depth of 0.57 m at P1, and only 24 m³ leaves the street in 1,800 s. That is unrelated to this experiment, but it should be checked.
