# QA/QC dashboard

A local web app for checking Inundate against EPA SWMM 5.2.4 and OpenSWMM 6 on any EPA SWMM 5 `.inp` model: run the engines from the browser, see the network on a map coloured by any result, and compare runs element by element.

What it does:

- **Runs** EPA SWMM 5.2.4 (swmm-toolkit 0.17.0), OpenSWMM 6 (`openswmm` 6.0.0a4.dev3) and Inundate (`inundate run`, plain, with `--swmm5`, or with any extra flags) on the same `.inp`, each in its own process, from the model's own folder. Each run keeps its log, its SWMM report, its wall time and its continuity error.
- **Map.** Nodes and links coloured by a result at a chosen time or by its peak, for run A, run B, or the difference B − A. Model coordinates are drawn as they are; with an EPSG code (for example 2272, Pennsylvania South, US ft) the network sits on OpenStreetMap. Press ▶ to animate.
- **Time series.** Click a node or link: every ticked run's series, with B − A underneath.
- **Profile.** Shift-click two nodes: ground, crown and invert along the shortest path, with each run's hydraulic grade line at the chosen time and its peak.
- **A vs B table.** For every element: peaks, peak difference, peak timing, largest |B − A|, RMSE and Nash–Sutcliffe efficiency of B against A. Sort by any column; click a row to find the element on the map.
- **Light and dark themes.** A light "Topo sheet" theme (paper and ink, with blue kept for water values only) and a dark "Control room" theme for long sessions. The dashboard follows the system setting until you press the sun or moon button in the header, then remembers your choice. All colours, including the map ramps and engine colours, are tokens at the top of `qaqc/static/style.css`.

Run B is interpolated in time onto run A's report times, so engines that report at different times can be compared. Inundate reports node depth (and head, from the `.inp` inverts) and link flow; EPA SWMM and OpenSWMM also report flooding, inflow, volume, velocity and capacity, which the map and plots show for their runs.

**2D surfaces.** OpenSWMM 6 models with `[2D_*]` sections (an inline mesh or a `[2D_MESH_FILE]`) write a `.2d.h5` file. The dashboard moves it into the run's folder and draws its depth, water level or speed on the map, at a time or at the peak, with B − A where two runs share a mesh. Click a cell to see its time series. Inundate coupled models (a Benchmark1D2D `coupling.json`, run with `inundate couple`) can be added like a `.inp`, and their cells are drawn the same way. A coupling file's surface is in its own frame in metres. For a model converted by `scripts/openswmm2d.py`, set the model's origin to the lidar's south-west corner and its metres per unit to 0.3048, so the surface lines up with the `.inp` network.

When an OpenSWMM `.inp` names its CRS (`CRS EPSG:nnnn` in `[OPTIONS]`, or a `;; SOURCE_CRS:` header), the map uses it for the OpenStreetMap background without being asked.

## Set up (Windows, PowerShell)

Needs Python 3.11 to 3.13 and a Rust toolchain for Inundate.

```powershell
cd path\to\Inundate
cargo build --release -p inundate-cli          # builds target\release\inundate.exe
py -3.13 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -e "tools/qaqc[engines]"
inundate-qaqc serve
```

The dashboard opens at http://127.0.0.1:8765/. Add a model by pasting its path (for example `C:\Models\Exton\Exton_2D.inp`, or an Inundate `coupling.json`), tick the engines, and press **Run selected engines**. Adding by path is better than uploading: the engines then run in the model's own folder and find the rainfall and time-series files it names.

On Linux or macOS the steps are the same, with `source .venv/bin/activate`.

Options:

- `--workspace DIR` keeps models and runs somewhere other than `~/inundate-qaqc`.
- `--inundate PATH` (or `INUNDATE_BIN`) uses another Inundate binary; by default the dashboard uses this checkout's `target/release` build. Rebuild Inundate and run again to compare two versions.
- `--port`, `--host`, `--no-browser`, `--model PATH` (register a model at start).

Without the browser:

```powershell
inundate-qaqc run C:\Models\model.inp --engines swmm5,openswmm,inundate,inundate-swmm5
inundate-qaqc compare C:\Models\model.inp RUN_A RUN_B --kind link --var flow
```

To add results made elsewhere (a long run on another machine, or an Inundate coupled run of a model converted from an OpenSWMM `.inp` by `scripts/openswmm2d.py`) as a run of a model, so they can be compared with its other runs node by node and link by link:

```powershell
inundate-qaqc import C:\Models\Bellinge\BellingeSWMM_v021_nopervious.inp --engine openswmm --results b.out --surface BellingeSWMM_v021_nopervious.2d.h5 --log b.rpt
inundate-qaqc import C:\Models\Bellinge\BellingeSWMM_v021_nopervious.inp --engine inundate --results res.csv --coupling coupling.json --log couple.log
```

The surfaces of two imported runs are drawn on their own meshes; B − A of a surface needs both runs on the same mesh.

## Bellinge example

`examples/bellinge.py OUT_DIR` downloads OpenSWMM's bundled Bellinge 1D/2D example (the storm of 29 June 2012) and writes two models to add to the dashboard:

- `OUT_DIR/swmm5/runs/B2012_compat.inp`: 1,020 nodes and 1,044 links, which all four engine options run. It is made the way `scripts/bellinge/README.md` describes: EPA SWMM's runoff becomes direct inflows, and Inundate-compatible changes are listed in `B2012_compat_changes.txt`.
- `OUT_DIR/openswmm2d/BellingeSWMM_v021_nopervious.inp`: the coupled 1D/2D model as published. Only OpenSWMM 6 runs it (about 5 minutes on 4 cores), and its surface shows on the map.

```powershell
python tools/qaqc/examples/bellinge.py C:\Models\Bellinge
```

## Notes

- The workspace holds each run as `runs/<model>/<run>/` with `meta.json`, `results.npz` (every report time of every node and link), `log.txt` and the engine's `model.rpt`. Delete a run from the dashboard or the folder.
- Continuity column: for EPA SWMM and OpenSWMM it is the report's flow-routing continuity error; for Inundate it is the summed absolute mass error over the inflow, from its summary line. They are different measures.
- Units are the model's own (`FLOW_UNITS`): feet and the flow unit for US models, metres for SI.
- The `.out` reader (`qaqc/swmmout.py`) is numpy only and follows EPA SWMM 5.2.4 `output.c`; OpenSWMM 6 writes the same layout. Its test checks it against swmm-toolkit's reader.
- The map and plots load Leaflet, Plotly and proj4js from public CDNs, so the browser needs internet access; the EPSG definition comes from epsg.io once and is cached.

## Tests

```bash
pip install -e "tools/qaqc[engines,test]"
pytest tools/qaqc/tests
```

Tests that need an engine are skipped when it is not installed; the end-to-end test also needs `target/release/inundate`.
