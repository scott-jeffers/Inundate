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
