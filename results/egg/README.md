# Egg waterflood validation

The CPU solver completed Equinor's FlowNet variant of the Delft Egg model
through **day 3,600**. The reference is the OPM Flow 2019.10 history
bundled with the [pinned input archive](https://github.com/equinor/flownet-testdata/tree/30d01907f0f8fea4483a12f7a3a2b499a2ea2330/egg/input_model).
The simulator and version come from the archive's `.PRT` file. This is one
synthetic, two-phase geological realization independent of SPE10 and Norne.
It tests a waterflood with rate-limited injectors and pressure-controlled
producers. It provides no evidence about free gas or dissolved gas.

## Agreement at 120 common dates

Each comparison covers **2,226,360 cell samples** for each of oil pressure
and water saturation, plus field rates, totals and all 12 well pressures.
The [comparison code](../../bench/egg/compare.py) matches every active
global cell to the Flow restart, checks the rock arrays against `.INIT`,
and streams `.UNRST` directly from the archive. The field and well results
must be identical in the small export and the all-cell export. The latter
run is excluded from timing.

| Error vs Flow | Independent timesteps | Replay of Flow steps |
|---|---:|---:|
| Final produced oil | +0.0464% | −0.000149% |
| Final produced water | +0.0696% | −0.000068% |
| Final injected water | +0.0646% | +0.000057% |
| Oil production rate NRMSE | 0.1446% | 0.000781% |
| Water production rate NRMSE | 0.2180% | 0.001490% |
| Water injection rate NRMSE | 0.1325% | 0.000518% |
| Largest BHP error, bar | 0.5452 | 0.00279 |
| Largest hydrocarbon-weighted field pressure error, bar | 0.2269 | 0.000723 |
| Cell pressure RMSE, bar | 0.03998 | 0.000305 |
| Largest cell pressure error, bar | 1.0615 | 0.00280 |
| Cell water saturation RMSE | 0.003356 | 0.00000803 |
| Largest cell water saturation error | 0.11484 | 0.001607 |

Total errors are signed fractions of the reference final total. NRMSE
divides report-time RMSE by the peak absolute reference rate. Cell RMSE
weights all cells and report times equally. The field pressure comparison
uses hydrocarbon pore volume weights derived from restart water saturation.
Reference pore volume is constant across the active grid.

The independent run's largest BHP difference occurred at INJECT4 on day 30.
The largest water saturation difference was **11.48 percentage points** at
global cell 12,797 on day 540. Report-level extrema and their cell indices
are in the [independent results](cpu-comparison.json) and
[replay results](cpu-replay-comparison.json). Both runs meet the regression
screens of 1% on totals and rates, 1 bar maximum BHP error, 0.1 bar pressure
RMSE and 0.01 water saturation RMSE. These screens do not bound local maxima.

## Timestep sensitivity

Darcy respected the input `TUNING` settings in the independent run,
including a 0.1-day initial proposal. Flow's log records
`EclEnableTuning=0` and 123 successful steps. Replaying its step boundaries
substantially reduced the local errors. Replay is an accuracy diagnostic.

The [replay procedure](../../bench/egg/compare.py) reads the Flow log and
uses only deck edits. It replaces the 120 monthly intervals with steps of
1, 3, 9, 17 and 119 × 30 days. The first three extra endpoints appear in
[the replay CSV](cpu-replay.csv) and are excluded from comparison. Setting
`TUNING` record 1 to `30 30 30 /` clips every proposal to the next
endpoint and prevents cutbacks. With the original 12-iteration cap this
failed on the step starting at day 120. The replay sets the first item in
record 3 to 48. The executable and residual tolerances are unchanged.
The replay used 123 steps, zero retries, 534 Newton and 2,323 linear
iterations. Neither run uses reference state to initialize the solver.

## Performance scope

On an Apple M1 Pro, macOS 14.2.1, Rust 1.92.0 release build and one AMG
thread, the independent run took **14.187 s** median process wall time
and **49.5 MiB** median peak host RSS. One export preceded three fresh
no-output processes. This includes setup and initialization. The run took
139 accepted steps, one retry, 563 Newton and 2,438 linear iterations.
The largest absolute reported inventory error was 2.44e-7. CNV tolerance
was 1e-4, balance 1e-7 and relative linear tolerance 0.01.

[All trials](cpu.json) record the executable and source hashes of the same
development build used in the [SPE10-derived sectors](../scale/README.md),
based on `edc599dd`. The [field CSV](cpu.csv) uses FIELD units. The archive
contains an older Flow run on a different system. It cannot support a
runtime speedup claim. No CUDA or JutulDarcy run was made for Egg.

## Input and attribution

The [converter](../../bench/egg/prepare.py) targets this exact archive.
It retains the 60 × 60 × 7 grid, its 18,553 active cells, 8 × 8 × 4 m
dimensions, 20% porosity, permeability and active mask. Eight injectors
completed in layers 4–7 target 79.5 m³/day each up to 420 bar. Four
producers in layers 1–3 operate at 395 bar. These completions reflect
Equinor's modified variant. All 120 report intervals are 30 days long.

Darcy ran a converted FIELD deck. The converter scales the METRIC input
and samples the constant-compressibility oil law as a `PVDO` table every
bar from 300 to 500 bar. The FIELD solver requires a gas equation, so
this deck supplies zero gas mobility, zero initial gas, no gas source
and no dissolution. The comparison checks zero gas at every reported
cell and every field report. This is a case-specific conversion. General
METRIC Cartesian input and direct `PVCDO` parsing remain outside its scope.

The original Egg data are from [J.D. Jansen (2013), 4TU.ResearchData](https://doi.org/10.4121/uuid:916c86cd-3558-4672-829a-105c62985ab2).
See [Jansen et al. (2014)](https://doi.org/10.1002/gdj3.21) for the geological ensemble.
Consult [Equinor's attribution and terms](https://github.com/equinor/flownet-testdata/blob/30d01907f0f8fea4483a12f7a3a2b499a2ea2330/README.md#license--acknowledgements)
and the [4TU terms](https://data.4tu.nl/articles/online_resource/General_terms_of_use_for_4TU_Centre_for_Research_Data/12721292)
before use. The original input, converted deck and reference files stay
under the ignored `.data/egg` directory. This archive includes only Darcy
exports, diagnostics and comparison statistics.

## Reproduction

Check the archived statistics offline with Python 3.12. The fourth test
also checks the reference field history when the inputs are cached.

```sh
python3.12 -m unittest discover -s bench/egg
```

To regenerate from the repository root, use a separate checkout to
preserve the original results. A Unix host is needed for resource counters.
The first command downloads a checksum-pinned 15.2 MB archive. The
remaining commands run locally.

```sh
python3.12 bench/egg/prepare.py
export RUSTUP_TOOLCHAIN=1.92.0
cargo build --release --locked --bin darcy
python3.12 bench/egg/run.py --revision "$(git rev-parse HEAD)"
python3.12 bench/egg/compare.py
python3.12 bench/egg/compare.py --replay
python3.12 -m unittest discover -s bench/egg
```
