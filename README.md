# Inundate

**An open, fast, verified engine for urban drainage and flood modelling: pipe networks (1D) and overland flow (2D) solved together.**

> **Status: Stage 1a under review.** The hydraulic core exists:
> - volume functions and the nested Newton water-level solver;
> - a semi-implicit time step for pipe networks, with circular conduits, prismatic storage units, power-law outlets and head–flow pumps;
> - a reader for Benchmark1D2D drainage networks.
>
> - **2D:** a first 2D model on Cartesian grids with subgrid terrain.
>
> On Benchmark1D2D's own scorer ([results](docs/results/stage1a-benchmark1d2d.md)) it passes all five drainage cases (A1D-001 to A1D-005) and the 2D Thacker bowl (A2A-001), including the convergence-order test.
>
> Not built yet: other cross-sections, weirs and orifices, 1D–2D coupling, 2D input files and boundaries, hydrology and SWMM `.inp` input. **Nothing here is ready for engineering use.**

## Aims

- **SWMM-compatible.** Reads EPA SWMM 5 input files, and is held to EPA SWMM's results by parity tests wherever the physics is the same.
- **1D and 2D in one solve.** Pipes, manholes, storage, structures and the 2D surface share one mass-conservative system at every time step. There is no separate exchange step.
- **Large, stable time steps.** Semi-implicit and implicit methods, chosen so that the gravity-wave time-step limit of explicit schemes does not apply.
- **Verified, not just tested.** Every change must pass the analytic and parity cases of [Benchmark1D2D](https://github.com/scott-jeffers/benchmark1d2d). Core numerical properties (mass conservation, positive depths, well-posed iterations) are proved in Lean 4, where a proof is practical.
- **Open.** Dual-licensed MIT / Apache-2.0, with no contributor licence agreement.

## Roadmap

| Stage | Delivers |
| :--- | :--- |
| 0 | Design spec: equations, discretization, solver, data model, verification gate. Reviewed before code. |
| 1 | 1D hydraulics: the network solver and the hydraulic sections of SWMM input files. Gate: Benchmark1D2D drainage cases and EXTRAN parity. |
| 2 | 2D subgrid surface flow, solved together with the network. Gate: Benchmark1D2D 2D and coupled cases. |
| 3 | Hydrology ported from EPA SWMM 5 (runoff, infiltration, groundwater, LID). Gate: parity tests. |
| 4 | Water quality, controls, Python bindings, tooling. |

## Try it

```bash
cargo test --workspace                       # unit, property and benchmark tests
cargo run --release -p inundate-cli -- run path/to/network.json --out results.csv
scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d   # score with Benchmark1D2D's scorer
```

## Licence

Dual-licensed under either of [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option. Unless you state otherwise, any contribution you submit is dual-licensed the same way.

## Credits

See [CREDITS.md](CREDITS.md).
