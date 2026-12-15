# Inundate

**An open, verified engine for urban drainage and flood modelling: pipe networks (1D) and overland flow (2D) solved together.**

> **Status: Stages 1a, 2a (first part) and 2b (first part) under review; Stage 1b in progress.** What exists:
> - volume functions and the nested Newton water-level solver;
> - a semi-implicit time step for pipe networks: conduits of every closed and tabulated EPA SWMM shape, storage units with area curves, EPA SWMM orifices, weirs, outlets and pumps of all five curve types, control rules on pumps, outlets, orifices, weirs and conduits, power-law outlets, flap gates, flooding;
> - a first 2D model on Cartesian grids with subgrid terrain;
> - 1D–2D coupling in one solve: manhole–surface exchange, normal-depth edges;
> - readers for Benchmark1D2D networks and coupled models, and for EPA SWMM 5 `.inp` files (hydraulics subset);
> - EPA SWMM 5.2.4's runoff (rain gages, subcatchments, all infiltration methods and all LID types), ported so that every subcatchment's runoff matches EPA SWMM's to the bit on the decks tested (design spec, Section 8).
>
> On Benchmark1D2D's own scorer it passes the five drainage cases (A1D-001 to 005, [results](docs/results/stage1a-benchmark1d2d.md)), the 2D Thacker bowl (A2A-001) with its convergence-order test, the three analytic coupled cases (A12-010 to 012, [results](docs/results/stage2b-coupled.md)), and the accuracy and mass criteria of the MacDonald 2D channel (A2A-010, [results](docs/results/stage2a-boundaries.md); its convergence-order criterion is held back by a rounded outlet depth in the case). It does **not** yet match EPA SWMM 5.2.4 on EXTRAN Example 1 within the 1 % parity gate ([results and diagnosis](docs/results/stage1b-extran.md)).
>
> Not built yet: rain gage premises in control rules, custom, irregular and street cross-sections, 2D input files, water quality (with LID pollutant removals), and evaporation losses in routing. **Nothing here is ready for engineering use.**

## What it runs today (v0.1.0)

Three real models, each run on Inundate and on the engine it was built for. Every figure comes from a recorded run in `docs/results/`. Timings are from a shared 4-CPU cloud container, so take them as rough.

| model | what it is | Inundate | reference | agreement |
| :--- | :--- | ---: | ---: | :--- |
| **Drexel campus** (1D, 30 h) | 117 junctions, 114 pipes, runoff from 97 subcatchments; EPA SWMM `.inp` read as is | 1.06–1.11 s | EPA SWMM 5.2.4: 1.32 s | runoff identical to the bit; storm peak depths 0.018 ft from a 0.25 s run on average, where EPA SWMM's are 0.0085 ft from its own ([step-error-control](docs/results/step-error-control.md)) |
| **Exton_2D** (1D–2D, first 2 h of a 100-year storm) | 1,782 nodes, 236 joined to 21,306 surface cells on lidar | 280–283 s, 1 thread | OpenSWMM 6: 11–14 s, 4 threads, run alone ([correction](docs/results/openswmm-timing.md)) | node depths 0.036 m apart on average, surface levels 0.18 m where both are wet ([steep-entrance](docs/results/steep-entrance.md)) |
| **Bellinge 1D/2D** (6 h, rain ×30 on the whole mesh) | OpenSWMM 6's own example: 1,020 nodes, all joined to a 34.9 km² surface | pipes alone: 65 s; coupled: 3,094 s for the first 3 h, then stopped | EPA SWMM 5.2.4 pipes alone: 8.6 s; OpenSWMM 6 coupled: 357 s (1 thread), 266 s (3 threads) | pipe peaks 0.043 m from EPA SWMM's on average; surface water within 1 %, levels 0.1–0.24 m apart where both are wet ([bellinge-1d2d](docs/results/bellinge-1d2d.md)) |

What works:
- EPA SWMM 5 `.inp` files: hydraulics (every closed shape, transects, custom shapes, storage, orifices, weirs, outlets, pumps, control rules), and runoff, infiltration, LID, groundwater, snowmelt, RDII, dry-weather flow and climate ported from EPA SWMM 5.2.4.
- Coupled 1D–2D runs on a subgrid Cartesian surface, from lidar or from an OpenSWMM 6 mesh (`scripts/openswmm2d.py`), with rain on the surface, outfalls onto it and control rules.
- The QA/QC dashboard (`tools/qaqc`) runs EPA SWMM, OpenSWMM and Inundate on one model and compares them on a map.

What doesn't yet:
- Coupled runs are slow: 20 to 25 times OpenSWMM 6 on Exton_2D, and more on Bellinge, where each network re-solve inside a step re-solves the whole surface.
- Water quality, evaporation in routing, flap gates on orifices and weirs, outlet ratings that fall, and OpenSWMM's mesh used directly (it is resampled to a grid).
- EXTRAN Example 1 is still outside the 1 % parity gate with EPA SWMM ([stage1b-extran](docs/results/stage1b-extran.md)).

It is a usable research engine, not yet one for engineering use.

## Aims

- **SWMM-compatible.** Reads EPA SWMM 5 input files, and is held to EPA SWMM's results by parity tests wherever the physics is the same.
- **1D and 2D in one solve.** Pipes, manholes, storage, structures and the 2D surface share one mass-conservative system at every time step. There is no separate exchange step.
- **Large, stable time steps.** Semi-implicit and implicit methods, chosen so that the gravity-wave time-step limit of explicit schemes does not apply.
- **Verified, not just tested.** Every change must pass the analytic and parity cases of [Benchmark1D2D](https://github.com/scott-jeffers/benchmark1d2d). Core numerical properties (mass conservation, positive depths, well-posed iterations) are to be proved in Lean 4 where a proof is practical. So far one is: a single time step conserves mass exactly, in exact arithmetic, when its system is solved exactly (`proofs/`, design spec Section 10.2).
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
cargo run --release -p inundate-cli -- run path/to/model.inp --out results.csv      # EPA SWMM 5 input
cargo run --release -p inundate-cli -- couple path/to/coupling.json --out results.csv   # explicit surface; --implicit-surface for the implicit one
scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d   # score with Benchmark1D2D's scorer
```

To run EPA SWMM 5, OpenSWMM 6 and Inundate on the same model and compare them on a map, use the QA/QC dashboard in [`tools/qaqc`](tools/qaqc/README.md).

## Licence

Dual-licensed under either of [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option. Unless you state otherwise, any contribution you submit is dual-licensed the same way.

## Credits

See [CREDITS.md](CREDITS.md).
