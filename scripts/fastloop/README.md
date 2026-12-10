# Fast test loop

`fastloop.sh` scores an Inundate build for speed, identical results and accuracy in under a minute (about 15 seconds per pass, best of three passes for timing). It does not run whole storms. Each case starts from a saved state of a real network at a chosen moment and runs a short simulated span. Full storms against measured data (`scripts/bellinge/`) confirm a milestone; they are not part of the loop.

```text
reference: main-0adb724
case         sim s/s  speedup    work  steps  identical  vs main p99   vs tight p99    status
dry           211.28    0.97x   1.00x    159  yes          0.000e+00      1.517e-03        ok
rising         20.72    0.68x   1.00x     90  yes          0.000e+00      2.087e-03        ok
peak           23.75    0.81x   1.00x     72  yes          0.000e+00      1.922e-02        ok
geometric-mean speed-up vs main: 0.81x
```
The columns are:

- **sim s/s:** simulated seconds per wall-clock second over the span. A change to the step size counts as a change in speed.
- **speedup:** sim s/s over main's, from the references. Each case runs `REPEAT` times (default 3) and keeps the fastest, because timing on a shared machine varies by about 10 % from run to run.
- **work:** main's conjugate-gradient iterations over this build's, from `inundate bench`'s work line. Unlike speed it is exact and repeatable: the run above is main against its own references (with `REPEAT=1`, on an otherwise idle machine), where timing alone gave 0.68x on `rising` while work stayed at 1.00x; another run of the same build gave 1.22x on `peak`. Judge a change that targets the solver's iteration counts by work, and see `docs/TESTING.md` for the other rules.
- **identical:** whether the final state is bit-identical to main's. A change meant not to alter results must show `yes` on every case.
- **vs main p99, vs tight p99:** the 99th percentile over nodes of the water-depth difference (m) from main's final state, and from a run of main with a quarter of the Courant number and steps of at most 0.5 s. A method change shows here how far it moves results and whether it moves them towards the converged answer. Depths, not levels, are compared: an empty node's level is any level at or below its bottom, and compared as levels, empty manholes differed by up to 4.7 m between runs whose depths agreed within 1 cm. `bottoms.txt` (written by `inundate bench --bottoms` on the first run) gives each node's bottom.
- **status:** `FAIL` if the build could not run the span, a robustness failure.

Each run appends a line to `log.csv`: time, label, flags, and each case's figures.

## Set-up (once)

Make a directory (`FASTLOOP_DIR`, default `~/fastloop`) holding:

- `model.inp`: the model. The cases above use the Bellinge hydraulics deck for the cloudburst of 2021-07-31 (`E6_2021-07-31_compat.inp` from `scripts/bellinge/`; DTU data, CC BY 4.0).
- One snapshot per case, written by `inundate run model.inp --save-at T --save-state NAME.state`. The cases above are at T = 10,800 s (dry weather), 22,200 s (rising limb) and 23,400 s (surcharged peak). Each snapshot costs one run up to its time.
- `cases.txt`: one line per case, `NAME SNAPSHOT SPAN_S`, here `dry dry.state 300`, `rising rising.state 60` and `peak peak.state 60`.

Then build the references from main: `FASTLOOP_REF=1 scripts/fastloop/fastloop.sh path/to/main/inundate main-<commit>`. The label is kept in `ref/LABEL` and printed at the top of each run.

## Use

```sh
scripts/fastloop/fastloop.sh target/release/inundate my-idea            # default settings
scripts/fastloop/fastloop.sh target/release/inundate li --local-inertial # extra flags pass through
```

The references are fixed until they are rebuilt. Rebuild them when main's results change on purpose, and say so in the log.

Control rules restart at the snapshot: their timers (`TIMEOPEN`, `TIMECLOSED`) count from the snapshot time. A case is therefore a replay of the state, not of the rules' history. Every build is compared on the same footing.
