# Benchmark1D2D results: coupled 1D–2D (Stage 2b, first part)

Scored by Benchmark1D2D's own scorer. Reproduce with `scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`; the coupled cases run `inundate couple <coupling.json>`.

- **Inundate:** the commit that last changed this file (the free regime for outlets and the chord for structures, spec 6.1, 7). Default settings: full momentum, `θ = 1` for conduits and faces, the linearly implicit trapezoidal scheme for structures and exchanges (spec 6.1, 7), steps of at most 10 s at advective Courant number 0.9 or less, split evenly within each output interval.
- **Benchmark1D2D:** commit `f6151cf`, which includes the scorer fix (below).
- **Machine:** Linux x86-64 cloud container (2 vCPU, Intel Xeon 2.30 GHz), release build, Rust 1.97.
- **Inputs** (SHA-256 of `inputs/coupling.json`):
  - A12-010: `cd6872b93d6f5544888199b8f1c006592556058b5f7e5303829857effe0b08ac`
  - A12-011: `a94ee75f36fa520bc1a140e9d2ef23cde3391f2626f7e205dc37bb22dccc29d6`
  - A12-012: `bd25d0da008dcfdce9ff64e823a7eedf626c67100c802c1dde7eedcf2444e69f`

| Case | Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- | :--- |
| A12-010 manhole surcharge onto a street | exchange flow at steady state (1 %) | 8.4e-9 % | yes |
|  | street depth at P1, P2 vs normal depth (3 mm) | 8.0e-8 m | yes |
|  | continuity (0.5 %) | 1.0e-12 % | yes |
| A12-011 flooded yard draining into a pipe | yard level at 7,200 s vs crest (10 mm) | +3.1 mm | yes |
|  | discharged volume (2 %) | −1.30 % | yes |
|  | continuity (0.5 %) | 1.4e-10 % | yes |
| A12-012 surcharge and return | discharged volume (2 %) | −7.5e-4 % | yes |
|  | surface empty at 10,800 s (1.8 m³) | 7.1e-5 m³ | yes |
|  | continuity (0.5 %) | 1.7e-9 % | yes |

Run statistics (from the command's summary line):

| Case | Simulated | Steps (Courant-limited) | Sum of per-step mass errors | Wall time |
| :--- | :--- | :--- | :--- | :--- |
| A12-010 | 1,800 s | 1,851 (1,845) | 6.2e-10 m³ | about 9 s |
| A12-011 | 7,200 s | 882 (325) | 5.9e-10 m³ | about 2 s |
| A12-012 | 10,800 s | 1,288 (335) | 3.3e-9 m³ | under 1 s |

Wall times are single runs on a shared container, for orientation only, not benchmarks.

Notes:
- **A12-011's +3.1 mm is physics.** The free weir's tail decays as `h = (1/√h₀ + a t/2)⁻²`; with the weir alone from the start it would still be 2.9 mm over the crest at 2 hours, and the pipe limited the first 20 minutes (spec 7). The discharged-volume shortfall is the same water: 900 m² × 2.9 mm ≈ 2.6 m³, about 1.2 % of 225 m³.
- **Change with the chord (issue #11), same Benchmark1D2D commit, before → after.** A12-010: exchange flow 6.0e-9 → 8.4e-9 %, street depth 8.4e-8 → 8.0e-8 m, continuity 1.3e-12 → 1.0e-12 %. A12-011: final level 3.1156 → 3.1158 mm, discharged volume −1.29706 → −1.29715 %. A12-012: discharged volume −7.45e-4 → −7.50e-4 %, surface 6.8e-5 → 7.1e-5 m³, continuity 1.5e-9 → 1.7e-9 %. Exchanges that now change regime within a step move the results by amounts far inside every gate. B-EXTRAN-001 and the other cases are unchanged byte for byte.
- **A12-010 is the near-exact case:** at steady state the exchange must pass the inflow, and the street must carry it at normal depth.
- **Scorer fix.** At `e52d59c` the scorer picks the first row per time for an element id. A manhole is both a network node (with `h`, no `Q`) and an exchange (with `Q`), so the node's empty `Q` hid the exchange flow and the criterion scored "None" (fail). The fix keeps only rows that carry the variable being scored; it is merged in Benchmark1D2D (#20, `f6151cf`). With the unfixed scorer, A12-010's two other criteria pass unchanged and `exchange_flow` cannot be read; A12-011 and A12-012 are unaffected.
- **Not yet run:** A12-001 (Rubinato et al. 2017, measured manhole exchange).
