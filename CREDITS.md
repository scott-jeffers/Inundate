# Credits

Inundate is new code, but it stands on other people's work.

- **EPA SWMM 5**: U.S. Environmental Protection Agency, Office of Research and Development (Lewis A. Rossman and colleagues). Public domain. It is Inundate's reference for SWMM input semantics, hydrology and parity testing. Ported routines will say so in their source.
- **OpenSWMM engine**: Caleb Buahin and the HydroCouple / OpenSWMM contributors (MIT). It is consulted as prior art for a modern SWMM engine; any code adapted from it will carry its MIT notice.
- **SwmmXsect**: Robert (Bob) Dickinson's Lean 4 checks of SWMM 5 cross-section geometry. It has no licence stated, so it is credited and cited, never copied.
- **Drexel_Campus demo model**: Scott Jeffers's saturday-swmm model of the Drexel University campus, built from City of Philadelphia and USGS open data; a test deck for the runoff port (`crates/inundate-io/tests/swmm/drexel_campus.inp`).
- **Benchmark1D2D**: Scott Jeffers's open verification and validation suite, used as the test gate.
- **FloodLean**: the open Lean 4 proof gate for flood-model properties. Bill Katzenmeyer's work on fast semi-implicit solvers and formal verification shaped this project's approach.
- **Numerical methods**: the semi-implicit, subgrid and nested-Newton methods of Vincenzo Casulli, Guus Stelling and co-workers. Citations are in the design spec.

Code written with AI assistance is disclosed in its commit messages.
