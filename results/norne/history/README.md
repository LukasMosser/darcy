# Norne ATW 2013 through day 8

The [143-day study](../extended/README.md) extends this test through gas
injection and a new producer. The GPU timings below use host assembly,
now selected by `darcy-history --gpu-linear`.

Darcy advanced the [original Norne deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA)
from **6 to 14 November 1997** on 44,431 active cells with 132,151 connections.
It stopped at the first schedule date. All three wells and 18 completions
were active. Both Darcy backends and OPM Flow took steps of 1, 3 and 4 days.
The two Darcy runs accepted all three steps without retries.

- On one AMD core, **Darcy took 2.36 s and Flow took 6.48 s** end to end.
  Flow used fewer iterations and reported a faster CPU linear solve.
- On a separate Intel host, **an H100 reduced Darcy's time from 2.46 s to
  1.25 s**. The hybrid solver's day-eight pressure RMSE against Flow was
  0.000774 bar. The largest absolute pressure error was 0.01537 bar.
- [JutulDarcy reached day 8](#jutuldarcy-diagnostic) on a different active
  grid with different well behavior. The paired timing comparisons exclude it.

![Two matched process comparisons and signed completion oil rates in D-1H and B-2H](history.svg)

## Paired timings

Each pair ran as fresh Linux processes on the same worker, with one host
thread per solver. Values are medians of three runs after warm-up. Process
time includes loading, grid construction, initialization, the first interval
and exit. The binaries were already compiled, with inputs on the worker.
Timed runs omitted cell and ECL file output. Darcy emitted its JSON summary.
Setup, simulation and linear solve times are internal measurements. Linear
time is included in simulation time. Peak RSS measures host memory only.

| Host and solver | Process, s | Setup, s | Simulation, s | Linear, s | Peak RSS, MiB | Newton / linear iterations |
|---|---:|---:|---:|---:|---:|---:|
| AMD · Flow 2024.10 | 6.476 | 3.010 | 3.010 | 0.800 | 691.9 | 8 / 9 |
| AMD · Darcy CPU | 2.357 | 0.494 | 1.845 | 1.333 | 199.6 | 16 / 109 |
| Intel · Darcy CPU | 2.456 | 0.358 | 2.095 | 1.572 | 204.5 | 16 / 109 |
| Intel · Darcy + H100 | 1.254 | 0.576 | 0.540 | 0.070 | 372.8 | 15 / 61 |

The [AMD pair](paired.json) used one Modal CPU core, family 25 model 1,
and 4 GiB. Process and simulation speedups were 2.75× and 1.63×.
Flow reported shorter linear time even though its total time was longer.
Each solver has its own convergence criteria, iteration accounting and timer
boundaries. Flow rounds internal times to 0.01 s. This comparison uses CPU Flow.

The [H100 pair](h100.json) used an Intel family 6 model 143 worker with
four allocated cores, 16 GiB and one NVIDIA H100 80 GB HBM3. Both modes
used the same CUDA-enabled binary, Rust 1.88.0 and CUDA 12.8.1. Both CPU
comparisons used `DARCY_AMG_THREADS=1`. CPU code uses pressure AMG and
block ILU(0). The H100 path uses a seven-level aggregation hierarchy,
111 pressure cycles and block DILU. Timings include CUDA initialization in
setup and matrix, residual and correction transfers in the linear solve.

Within this pair the linear solve sped up **22.48×**, the simulation
**3.88×** and the process **1.96×**. After acceleration about 0.47 s
of the 0.54 s simulation elapsed outside linear solves. Rust still evaluates
regional fluids, assembles fluxes and well equations, updates the state
and checks convergence on the host. Startup also costs more with CUDA.
No direct GPU-versus-Flow speedup is inferred across the two hosts.

## Accuracy against OPM Flow

Darcy starts from its [own initialized state](../README.md). The
[Flow reference](flow.json) uses the same pinned 58 input files, terminating
the schedule after the first date and changing output requests for restart
diagnostics. Comparisons use unformatted binary summary and restart data.
The table shows the normal three-step run on the Intel worker. Standard
volumes include oil in gas and gas in oil. Positive signed errors mean
Darcy produced more or reported higher pressure.

| Day-eight quantity | Flow | Darcy CPU | Darcy + H100 | H100 minus Flow |
|---|---:|---:|---:|---:|
| Oil produced, standard m³ | 34,967.15625 | 34,967.15765 | 34,967.15762 | +0.00137 |
| Water produced, standard m³ | 36.031433 | 36.031402 | 36.031405 | −0.000028 |
| Gas produced, standard m³ | 3,797,905.00 | 3,797,905.23 | 3,797,905.23 | +0.23 |
| Field pressure, bar | 271.322144 | 271.322218 | 271.322184 | +0.000041 |
| D-1H bottom-hole pressure, bar | 219.693741 | 219.694112 | 219.694065 | +0.000324 |

D-1H uses the reservoir-volume history target derived from 4,347.7 standard
m³/day of oil and 482,594.703 standard m³/day of gas. The individual phase
rates are predictions. Across all three end-of-step samples the hybrid run's
oil, water and gas rate RMSEs were 0.0000059%, 0.000206% and 0.0000076%
of their respective Flow peaks. Maximum bottom-hole pressure error across
all wells and steps was 0.000448 bar. These small differences include rounding
in Flow's single-precision summary vectors.

Both B-2H and C-4H had zero net production and internal crossflow. Across
all 18 day-eight connections the largest H100 errors were 0.000332 bar,
0.01775 standard m³/day of oil, 0.0000211 of water and 1.927 of gas.
The largest relative component inventory discrepancy in Darcy's hybrid
run was 1.19 × 10⁻⁸ or less, measured against the initial inventory at
each accepted step after accounting for cumulative production.

### Cell errors and timestep sensitivity

Each comparison aligns day-eight cell values by the full-grid cell ID.
The last column shows how much Flow's solution changed when its maximum
step was reduced to one day. The preceding column compares two solvers
both using that daily cap.

| Quantity | CPU RMSE | H100 RMSE | H100 max absolute | H100 daily RMSE | Flow default vs daily RMSE |
|---|---:|---:|---:|---:|---:|
| Pressure, bar | 0.000713 | 0.000774 | 0.01537 | 0.000607 | 0.03678 |
| Water saturation | 1.61e−6 | 1.66e−6 | 3.04e−4 | 5.36e−7 | 1.60e−5 |
| Gas saturation | 1.40e−5 | 1.39e−5 | 0.001233 | 3.85e−6 | 4.14e−5 |
| Dissolved gas ratio Rs | 0.553 | 0.568 | 94.77 | 0.740 | 0.635 |
| Vaporized oil ratio Rv | 6.39e−10 | 6.68e−10 | 4.24e−8 | 4.23e−10 | 2.34e−8 |

Ratios are standard m³ per standard m³. **Rs remains sensitive near
vanishing oil saturation.** The worst H100 difference occurred at zero-based
global cell 78029, where Flow reported no oil. Restricting the comparison
to 19,813 cells with Flow oil saturation above 1e−5 gives Rs RMSE 0.291
and a maximum of 26.30 at cell 89303, where oil saturation was 1.47e−5.
Among 4,032 cells with gas saturation above 1e−5, Rv RMSE was 1.24e−9.
The raw metrics include both masks, all-cell errors and the worst cell
for every field. Timestep refinement changes phase appearance in some cells.

### JutulDarcy diagnostic

The [local run](jutul.json) used Julia 1.11.6, JutulDarcy 0.3.10, Jutul
0.4.27 and GeoEnergyIO 1.1.34. It reached day 8 in three steps ending at
days 1, 3.25 and 8. It used **44,417 active cells**. GeoEnergyIO skipped
`THPRES` and `VAPPARS` and reported partial support for `PINCH` and
`EHYSTR`. This JutulDarcy version disables zero-ORAT wells. The run
reported oil, water and gas totals of 34,961.37, 44.3001 and 3,797,365.73
standard m³, field pressure of 271.32215 bar and D-1H bottom-hole pressure
of 219.59341 bar. The water discrepancy deserves particular attention.
The input semantics and grid differ, so these totals are diagnostic only.
There is no matched JutulDarcy timing or GPU result for this case.

## Reproduction

Run from the repository root. The first command verifies the archived
results without network access or paid compute. The plot uses only JSON.

```sh
python3 bench/norne/check_history.py
python3 bench/norne/plot_history.py
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo test --locked --release --test history -- --include-ignored
```

To regenerate the Flow restart, paired CPU and paired GPU results, the
following Modal commands use paid compute. The H100 runner also exercises
the CUDA integration tests. Raw decks, restarts and cell exports stay under
`.data/`. Once the Flow reference exists locally, `--binary` reruns the
CPU comparisons at both step sizes.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/history_flow.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/time_history.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/history.py
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 python3 bench/norne/check_history.py --binary target/release/darcy-history
```

For the local Julia diagnostic, instantiate [the pinned environment](../../../bench/JUTUL.md)
and run `uv run --no-project --with modal==1.6.4 python bench/norne/jutul.py --simulate`.

See [implemented physics and scope](../../../docs/corner-point.md#first-history-interval).
The [source data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
