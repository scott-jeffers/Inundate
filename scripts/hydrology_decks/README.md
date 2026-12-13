# Hydrology test decks

These scripts write the synthetic decks and data files in `crates/inundate-io/tests/swmm/`
that check Inundate's hydrology against EPA SWMM 5.2.4:

    python3 scripts/hydrology_decks/climate_decks.py crates/inundate-io/tests/swmm
    python3 scripts/hydrology_decks/rain_decks.py crates/inundate-io/tests/swmm
    python3 scripts/hydrology_decks/gw_decks.py crates/inundate-io/tests/swmm
    python3 scripts/hydrology_decks/snow_decks.py crates/inundate-io/tests/swmm
    python3 scripts/hydrology_decks/rdii_decks.py crates/inundate-io/tests/swmm
    python3 scripts/hydrology_decks/lid_decks.py crates/inundate-io/tests/swmm

Then write each deck's reference with `scripts/swmm_reference.py runoff DECK.inp DECK.runoff.csv`
(add `--gw` for the groundwater decks and `--snow` for the snowmelt decks). The RDII decks also need their lateral inflows:
`scripts/swmm_reference.py latflow DECK.inp DECK.latflow.csv --stride 7 --nodes J2,J3,J4,O1`.

`lid_decks.py` edits the `runoff_features` and `drexel_campus` decks. Write the LID report file
references by running `swmm_reference.py runoff` from `crates/inundate-io/tests/swmm`, since EPA
SWMM opens the files relative to its working folder; they land in `lid_reports/`.
