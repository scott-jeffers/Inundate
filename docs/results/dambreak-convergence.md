# Stoker dam break: why the convergence order is low (17 Dec 2026)

Benchmark1D2D A1F-011 (Stoker's wet-bed dam break, 1 m on 0.1 m, frictionless, 30 s) is accurate on both surfaces but misses the case's convergence criterion: observed L1 order of depth at least 0.8 over 10, 5, 2.5 and 1.25 m cells. On the gate (main cbc80c0) the explicit surface's order is 0.63 and the implicit surface's 0.38. This note finds where the error is. No engine change.

## Where the L1 error sits (explicit, 1.25 m cells, default settings)

Split by region at 30 s (exact plateau 0.3962 m, rarefaction from x = −94.0 m to 10.5 m, shock at 93.2 m), as the share of the case's L1 error (m):

| Region | 10 m | 5 m | 2.5 m | 1.25 m |
|---|---|---|---|---|
| Rarefaction | 0.00206 | 0.00129 | 0.00082 | 0.00052 |
| Plateau | 0.00034 | 0.00034 | 0.00024 | 0.00020 |
| Shock (±10 m) | 0.00071 | 0.00031 | 0.00026 | 0.00011 |

The plateau's mean depth is 0.398, 0.393, 0.391, 0.390 m: it settles 6 mm below the exact value and does not converge.

## 1. The plateau error depends on the Courant number, not the cell size

The same 2.5 m case at different time steps:

| Run | Plateau (m) |
|---|---|
| Explicit, 4 tiers, CFL 0.7 (default) | 0.3909 |
| Explicit, 1 tier, CFL 0.7 | 0.3897 |
| Explicit, 1 tier, CFL 0.2 | 0.3944 |
| Explicit, 1 tier, CFL 0.1 | 0.3953 |
| Implicit, default steps | 0.4419 |
| Implicit, `--dt-max 0.5` | 0.4191 |
| Implicit, `--dt-max 0.1` | 0.4003 |

Exact: 0.3962 m. At CFL 0.1 the explicit plateau converges with the cells: 0.4008, 0.3963, 0.3953, 0.3951 m. Because the time step shrinks with the cell size at a fixed Courant number, an error set by the Courant number stays as the cells shrink, and the order falls.

Likely cause: the momentum-conservative Stelling-Duinmeijer form (spec 4.3) conserves momentum across a jump only if its control-volume mass `h̄` and its flux differences `Δq̄` are at the time level that continuity uses. The face update takes them from the start of the step (the volumes, and the flows of the last base step, `sh.qs`), while continuity moves the volumes with the new flows. That mismatch is of order the Courant number at a jump. The plateau is set by the shock's jump condition, so it moves with the time step.

A first test of that idea did not work. Dividing the advection by the control volume's mass after the step's own fluxes (`h̄* = h̄ − δt (Δq̄ + cross flux) / L`) moved the default explicit plateau from 0.390 m to 0.412 m on 1.25 m cells, an overshoot of the same size on the other side. Scaling gravity by `h̄/h̄*` as well made it 0.429 m. The patch is kept at `/mnt/project-files/benchmark1d2d/sd-end-of-step-mass-attempt.patch` in the project files. So the time-level mismatch is real, but the fix needs a derivation of the discrete momentum balance with local time steps and the deferred cell updates. Patching the formula alone did not get there.

## 2. What remains at a small Courant number is the rarefaction's tail corner

At CFL 0.1 (one tier) the L1 errors are 0.00296, 0.00191, 0.00107, 0.00069 m: fitted order 0.71. The rarefaction keeps 63 % of the error at 1.25 m and converges at order about 0.65 in every grid pair. Its error is a smooth bias that grows towards the corner where the rarefaction meets the plateau (+0.028 m at x = 10.6 m on 1.25 m cells), and it is the slowest to fall there. That is the first-order scheme's numerical diffusion rounding the corner. A sonic-point glitch at the dam (x = 0) was ruled out, because the error is smooth through x = 0.

## How other engines score (Benchmark1D2D site fixtures, same case)

Observed orders: Basilisk 0.97, GeoClaw 0.91, ANUGA 0.92, OpenSWMM FV 0.91, TELEMAC 0.76, LISFLOOD FV1 0.78, DG2 0.78, ACC 0.02. Inundate's explicit L1 error on 1.25 m cells (0.00083 m) is below OpenSWMM FV's (0.00099), TELEMAC's and LISFLOOD's, and above GeoClaw's (0.00051) and Basilisk's (0.00026). Its order is low partly because it is already accurate on the coarse grids (0.0033 m on 10 m against OpenSWMM FV's 0.0059).

## Next

1. Derive the discrete momentum balance of the face update, including local time steps and deferred cell updates. Make the momentum-conservative form exact under it, then repeat the table in section 1. This is a method change, so the spec changes first.
2. If the order is still below 0.8, the rarefaction corner needs less numerical diffusion (for example a limited second-order reconstruction of the upwind velocity in accelerating flow).

Scripts: the region split and the exact solution are in the PR description; runs used `inundate couple A1F-011_dx*.json [--lts-levels 1 --surface-cfl C | --implicit-surface --dt-max S]` on decks from `scripts/a1f_inputs.py`.
