# Fast test loop

`fastloop.sh` scores an Inundate build for speed, identical results and accuracy in under a minute (about 15 seconds per pass, best of three passes for timing). It does not run whole storms. Each case starts from a saved state of a real network at a chosen moment and runs a short simulated span. Full storms against measured data (`scripts/bellinge/`) confirm a milestone; they are not part of the loop.

```text
case         sim s/s  speedup  steps  identical  vs main p99   vs tight p99    status
dry           192.97    1.84x    159  yes          0.000e+00      9.697e-02        ok
rising         16.88    1.20x     90  yes          0.000e+00      1.059e+00        ok
peak           19.05    1.22x     72  yes          0.000e+00      4.090e-01        ok
geometric-mean speed-up vs main: 1.39x
```

The columns are:

- **sim s/s:** simulated seconds per wall-clock second over the span. A change to the step size counts as a change in speed.
- **speedup:** sim s/s over main's, from the references. Each case runs `REPEAT` times (default 3) and keeps the fastest, because timing on a shared machine varies by about 10 % from run to run.
- **identical:** whether the final state is bit-identical to main's. A change meant not to alter results must show `yes` on every case.
- **vs main p99, vs tight p99:** the 99th percentile over nodes of the level difference (m) from main's final state, and from a run of main with a quarter of the Courant number and steps of at most 0.5 s. A method change shows here how far it moves results and whether it moves them towards the converged answer. The percentile is used because a few surcharged manholes with small plan areas can jump by metres within seconds.
- **status:** `FAIL` if the build could not run the span, a robustness failure.

Each run appends a line to `log.csv`: time, label, flags, and each case's figures.

## Set-up (once)

Make a directory (`FASTLOOP_DIR`, default `~/fastloop`) holding:

- `model.inp`: the model. The cases above use the Bellinge hydraulics deck for the cloudburst of 2021-07-31 (`E6_2021-07-31_compat.inp` from `scripts/bellinge/`; DTU data, CC BY 4.0).
- One snapshot per case, written by `inundate run model.inp --save-at T --save-state NAME.state`. The cases above are at T = 10,800 s (dry weather), 22,200 s (rising limb) and 23,400 s (surcharged peak). Each snapshot costs one run up to its time.
- `cases.txt`: one line per case, `NAME SNAPSHOT SPAN_S`, here `dry dry.state 300`, `rising rising.state 60` and `peak peak.state 60`.

Then build the references from main: `FASTLOOP_REF=1 scripts/fastloop/fastloop.sh path/to/main/inundate main`.

## Use

```sh
scripts/fastloop/fastloop.sh target/release/inundate my-idea            # default settings
scripts/fastloop/fastloop.sh target/release/inundate li --local-inertial # extra flags pass through
```

The references are fixed until they are rebuilt. Rebuild them when main's results change on purpose, and say so in the log.

Control rules restart at the snapshot: their timers (`TIMEOPEN`, `TIMECLOSED`) count from the snapshot time. A case is therefore a replay of the state, not of the rules' history. Every build is compared on the same footing.
