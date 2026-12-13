# A still pond above a steep pipe: weight by the arriving water's speed

Follows `docs/results/steep-conduits.md` (PR 97). Spec 3.1, *Supercritical conduits are governed from upstream*.

## The regression

PR 97 moved a conduit's depth towards its upstream end's when the Froude number there, taken with the conduit's own speed `|Q| / A_up`, passed 1/2. A pond fed at a steady rate and draining by a steep pipe (1 m circular, n = 0.013, 100 m at 5 %, free outfall) has an exact level with no entrance loss: the critical entrance energy, where critical flow equals the inflow. The pipe's own speed at the pond's depth is supercritical, so the pipe took the pond's depth for its area and friction, and the pond drained to about the pipe's normal depth:

| inflow | exact level | mean areas (before PR 97) | PR 97 | this change |
|---|---|---|---|---|
| 0.1 m³/s | 0.2348 m | 0.1756 m (−25 %) | 0.0904 m (−61 %) | 0.1756 m (−25 %) |
| 0.3 m³/s | 0.4166 m | 0.2964 m (−29 %) | 0.1527 m (−63 %) | 0.2964 m (−29 %) |
| 0.6 m³/s | 0.6057 m | 0.4152 m (−31 %) | 0.2140 m (−65 %) | 0.4152 m (−31 %) |

The exact test was on the unmerged entrance branch, not in the suite, so PR 97 did not see it. It is now in the suite twice: `a_still_pond_above_a_steep_pipe_keeps_the_mean` (passes) and the exact check `reservoir_into_a_steep_pipe_reaches_critical_entrance_energy` (ignored until the entrance control exists).

## The change

The Froude number is taken with the speed of the water arriving at the upstream end: the flow-weighted speed of the conduits flowing into the upstream volume at time `n`, each over its area at the mean of its end depths, and at most the conduit's own speed there. Still water arrives at no speed, so the pipe it feeds keeps the mean; in a uniform chain the arriving speed is the conduit's own, so nothing changes there.

## Checks

- Steep chain (`steep_chain_settles_at_normal_depth`): unchanged, junctions at normal depth.
- Pressurization front: unchanged, −0.22 % from exact.
- Workspace tests, clippy and fmt pass. Gate 13/13 (`SKIP_SLOW=1`), known failures B-EXTRAN-001 and A1F-010.

## Exton_2D, 2 hours, against OpenSWMM 6

| | before PR 97 | PR 97 | this change |
|---|---|---|---|
| node depth, mean \|diff\| over 1,782 nodes (m), 1 h / 1.5 h / 1 h 55 min | 0.083 / 0.067 / 0.052 | 0.048 / 0.029 / 0.033 | 0.053 / 0.034 / 0.036 |
| coupled nodes (236), mean \|diff\| (m) | 0.070 / 0.064 / 0.110 | 0.051 / 0.044 / 0.116 | 0.055 / 0.049 / 0.119 |
| surface level where both wet, mean \|diff\| (m) | 0.182 / 0.139 / 0.171 | 0.180 / 0.138 / 0.181 | 0.180 / 0.135 / 0.184 |
| T35-009 depth at 4,500 / 5,400 s (OpenSWMM ≈ 0.42 / 0.385 m) | 0.000 / 0.000 | 0.500 / 0.424 | 0.167 / 0.139 |
| T35-008 depth at 4,500 / 5,400 s (OpenSWMM 0.326 / 0.285 m) | 0.556 / 0.468 | 0.304 / 0.266 | 0.496 / 0.440 |
| total \|mass error\| (m³) | 4.6 × 10⁻⁵ | 5.4 × 10⁻⁵ | 5.4 × 10⁻⁵ |
| wall time, run alone (s) | 373.8 | 283.4 | 279.5 |

Most of PR 97's gain against OpenSWMM stays. At T35-009 the junction no longer empties, but it holds about 40 % of OpenSWMM's depth, against PR 97's match. T35-009 is fed by a mild reach (0.84 %), so the water arriving there is slow, and the 6 % reach below it is no longer weighted. Both T35-009 and the pond are entrance problems: water passing from slow to fast at a pipe's entrance. The entrance control is the next step for both.
