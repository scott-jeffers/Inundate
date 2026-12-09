# Experiment: Stelling–Duinmeijer face advection (opt-in, not adopted)

`--stelling-duinmeijer` (CLI) or `FaceAdvection::StellingDuinmeijer` selects, for 2D faces, the face-velocity form of Stelling & Duinmeijer (2003): the momentum-conservative `[Δ(q̄ u*) − u Δq̄] / (Δx h̄)` where the flow decelerates and the energy-head form `u Δu / Δx` (upwind) where it accelerates, at every Froude number, off only on films thinner than 1 mm. `h̄` is taken as the mean cross-section of the two cells (volume over length). The default remains the damped scheme of Stage 2a.

Measured with Benchmark1D2D's scorer (e52d59c), same inputs as the main results:

| Case | Damped (default) | Stelling–Duinmeijer |
| :--- | :--- | :--- |
| A1F-040 subcritical bump | L1 1.4 mm, order 0.26 ❌ | L1 0.52 mm, order 0.98 ✅ |
| A12-010 surcharge onto a street | ✅ (8.4e-8 m) | ✅ (2.4e-8 m) |
| A12-011, A12-012 | ✅ | ✅ (unchanged within 0.02 %) |
| A1F-001 MacDonald M1 | ✅ order 1.03 | ✅ order 1.04 |
| A2A-010 MacDonald 2D | L1 0.16 mm, order 0.745 | L1 0.16 mm, order 0.750 |
| A1F-010 Ritter dry-bed dam break | ❌ front 244 m behind | ❌ front 244 m behind (221 m at wave Courant 0.25) |
| **A2A-001 Thacker bowl** | ✅ L1 5.9e-6 m, order 0.86 | **❌ L1 1.05e-4 m, order −0.03** |

So it fixes the bump without the A12-010 oscillation that plain undamped advection caused, but it breaks Thacker's moving shoreline, and it does not explain the dam-break front. The dam break forms a bore about 0.45 m deep at the front instead of a rarefaction thinning to zero, with either scheme and with small steps: the front cell's centred discharge `q̄ = (q_in + 0)/2` halves the momentum leaving towards the dry bed. The wetting-front treatment, and the shoreline behaviour of this form in Thacker, are the open questions before it can be the default.

## Follow-up on Thacker

The first version updated `Q` by `A` times the velocity form, which drops `u ∂A/∂t = −u ∂q/∂x`; Thacker's bowl, where `∂(h u²)/∂x = u² ∂h/∂x` matters, exposed it. Adding `u Δq̄ / Δx` (committed here) makes the update consistent in `Q`: the momentum branch is then the conservative flux difference `Δ(q̄ u*)/Δx` again. Thacker, L1 on the finest grid and the order over four grids:

| Variant | L1 | Order |
| :--- | :--- | :--- |
| damped (default) | 5.9e-6 m | 0.86 |
| full advection below Froude 1, none above (no energy branch) | 5.5e-6 m | 0.90 |
| Stelling–Duinmeijer, first version (Q update inconsistent) | 1.05e-4 m | −0.03 |
| Stelling–Duinmeijer, Q-consistent (this commit) | 9.2e-6 m | 0.60 |
| the same without the energy branch | 8.2e-6 m | 0.65 |
| the same with advection off at Froude ≥ 1 | 9.2e-6 m | 0.60 |

What is left between 0.60 and 0.90 is advection on the shoreline films (above 1 mm, at Froude ≥ 1) together with the energy branch; neither alone explains it. Next: S–D's own flooding and drying treatment of the films, then re-run all eight 2D cases.

The Q-consistent version on the other cases: A1F-040 passes (L1 0.48 mm, order 0.98); A12-011 and A12-012 pass unchanged; A1F-010 still fails (front 249 m behind); **A12-010 fails again** (street depth +7.1 mm, gate 3 mm), as plain undamped advection did. The first version passed A12-010 only because dropping `u Δq̄` acted as damping. So every consistent undamped form tried so far lets the sheet flow below the surcharging manhole oscillate near Froude 1: that interaction (a point source feeding a near-critical sheet, explicit advection) is the thing to understand next.
