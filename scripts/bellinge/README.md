# Bellinge real-network shakedown harness

These scripts run Inundate and EPA SWMM 5.2.4 on the Bellinge urban drainage model (Odense, Denmark) and score both against the measured water levels and pump flows. The results are in `docs/results/bellinge-shakedown.md`.

The data are not in this repository. They come from the DTU dataset (CC BY 4.0, Pedersen et al. 2021, doi:10.11583/DTU.c.5029124). Download these items from data.dtu.dk:

| Item | File | Bytes |
| :--- | :--- | ---: |
| 7 - Models | `7_SWMM.zip` (BellingeSWMM_v021_nopervious.inp, rg_bellinge_Jun2010_Aug2021.dat) | 2,517,391 |
| 2 - Sensor data | `2_cleaned_data.zip` (5.1 GB unpacked) | 390,399,499 |
| 3a - Rain gauge data | `#3a_Raingauges.zip` (event lists, used to pick events) | 2,671,544 |

data.dtu.dk serves every file from `s3q.ait.dtu.dk` on port 9000, so a network that allows only port 443 cannot download them.

Needs Python 3 with numpy and `swmm-toolkit==0.17.0` (EPA SWMM 5.2.4), plus an Inundate release build.

## Steps

1. **Decks** (`bellinge_decks.py`). For each event in `events.csv`, the DTU deck is set to the event window, with a report start at the simulation start, a 60 s report step and `ALLOW_PONDING NO`. No junction has a ponded area, so this changes nothing. EPA SWMM runs that deck with its own runoff (`NAME_full`). The node lateral inflows it reports every 60 s (runoff plus dry-weather flow) become direct `[INFLOWS]` time series in `NAME_hyd.inp`, which has no subcatchments, rain gauges or DWF. Both engines then route the same inflows, so only the hydraulics differ.
2. **Compatible deck** (`compat.py`). This makes `NAME_compat.inp` from `NAME_hyd.inp`. It changes what Inundate cannot read yet and lists each change in `NAME_compat_changes.txt`: flap gates on orifices, weirs and conduits (`[LOSSES]`) are removed, falling outlet ratings are replaced by their running maximum, and the unused `[PATTERNS]` section is dropped. EPA SWMM runs both `_hyd` and `_compat`, so the effect of the changes on the scores is measured on its own.
3. **Inundate** runs `NAME_compat.inp` with the default engine: `inundate run NAME_compat.inp --out NAME_ind.csv`.
4. **Observations** (`sensors.py`). This takes each sensor's water level (m DVR90) or pump flow from the cleaned files, for each event window. The cleaned files are in UTC, as are the rain and the model clock.
5. **Scores** (`score.py`, then `report.py`). Simulated level is the node invert plus its depth. The first 4 h of each window are left out, because every run starts with an empty network. The metrics are NSE, RMSE, bias, peak error and peak timing.
6. **Run time** (`time_serial.sh`). Both engines run one deck after the other on an otherwise idle machine.

```sh
python3 -I bellinge_decks.py BellingeSWMM_v021_nopervious.inp rg_bellinge_Jun2010_Aug2021.dat runs E1 "2019-08-12 20:00" "2019-08-14 02:00"
python3 -I compat.py runs/E1_hyd.inp runs/E1_compat.inp runs/E1_compat_changes.txt
# EPA SWMM on _hyd and _compat; Inundate on _compat
python3 -I sensors.py 2_cleaned_data events.csv obs
python3 -I score.py runs obs events.csv score.csv
python3 -I report.py score.csv
```
