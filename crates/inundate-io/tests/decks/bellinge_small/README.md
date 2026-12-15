# Small Bellinge decks

Real sub-networks of the 2012 Bellinge model over a storm-peak window, for timing and profiling the pipe solver against EPA SWMM 5.2.4 without long runs. Made by `scripts/bellinge_small/make_decks.py`; timings and how they were made are in `docs/results/bellinge-small.md`.

| Deck | Links | Window | EPA SWMM 5.2.4 |
| :--- | ---: | :--- | ---: |
| `g71f060_2h.inp` | 70 | 05:30 to 07:30, 29 June 2012 | 0.05 s |
| `f74f360_1h.inp` | 415 | 05:45 to 06:45 | 0.32 s |

Data: DTU Bellinge (Pedersen et al. 2021, CC BY 4.0, doi:10.11583/DTU.c.5029124), through OpenSWMM's Bellinge example and `scripts/bellinge/compat.py`.
