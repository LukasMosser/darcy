# Norne through 23 March 1999

Darcy ran **40 original report dates over 502 days** on 44,431 active
cells. The independent CUDA solver took **11.700 s** of simulation
time and produced **2.830480 Sm³** of seawater tracer. Quarter-day
OPM Flow produced **2.831700 Sm³**, a signed difference of
**-0.0431%** for Darcy.

![Cumulative produced seawater in litres, surface injection windows and pointwise errors at 14 report dates](winter.svg)

## What changes after day 360

| Days | Control change |
|---|---|
| 414–421 | C-4H keeps a zero gas target while a workover adds three shallower connections. All five stay open for internal flow. |
| 421–424 | C-4H resumes gas injection. |
| 424–439 | C-1H switches back to water with its original SEA concentration, then returns to gas. |
| 441–502 | The new C-2H well injects water through three connections. |
| 475–480 | D-2H stops producing with its connections open, then resumes reservoir-volume control. |
| 475–484 | C-4H injects water alongside C-2H before returning to gas. |

Nine wells have 54 open connections at day 502. A workover can add
shallower perforations after deeper ones in the schedule. Darcy retains
the schedule numbering for later edits and visits each vertical leg in
depth order for pressure calculations.

A stopped injector can still exchange fluids internally. The solver uses
the injected phase for the stagnant column and evaluates density at the
previous segment midpoint pressure. A changed path keeps its last datum
pressure and starts each connection at its own reservoir pressure. On
the CPU replay, this reduced the absolute C-1H bottom-hole pressure
error on day 345 from 0.430 to 0.0055 bar and the C-4H error on day 421
from 7.047 to 0.0069 bar. Errors after the first timestep split remain
larger, reaching 2.629 bar on the GPU replay.

## Tracer accuracy

All production numbers refer to `FTPTSEA`, cumulative produced SEA
measured in standard cubic metres. The [reference run](refined_flow-4.json)
preserves the original dates and controls, inserts 979 intermediate
reports after day 252, and limits steps to six hours. It uses CPU Flow
2024.10 with both CNV tolerances at 1e-4 and the relaxed material
balance tolerance at 1e-7. The first 252 days retain Flow's own steps. A second CPU run
reproduced all 1,028 cumulative tracer samples and the byte-identical
final restart. Only the CPU-time vector differed in the binary summaries.

| Method | Steps | Day 341, mL | Day 360, mL | Day 502, Sm³ | Final error |
|---|---:|---:|---:|---:|---:|
| Quarter-day Flow | 1,028 | 17.250 | 94.975 | 2.831700 | +0.0000% |
| Flow endpoints | 60 | 6124.353 | 11022.696 | 8.354999 | +195.0524% |
| Field average, half day | 576 | 19.718 | 105.761 | 2.895253 | +2.2444% |
| Field average, quarter day | 1,051 | 17.251 | 94.978 | 2.830122 | -0.0557% |
| Per producer, quarter day | 1,041 | 17.260 | 95.036 | 2.830480 | -0.0431% |

The six-hour cap accounts for most of the improvement. With the cap
held fixed, the previous field-average sensor took 1,051 steps. Checking
each producer separately took 1,041 with zero retries. A producer that
stops flowing starts a fresh pair of samples when it resumes. This
prevents a shutdown from looking like a change in concentration.
The [controller study](sensitivity.json) isolates this change.

The [trajectory comparison](comparison.json) linearly interpolates
cumulative volumes between accepted steps. From 1 mL onward, the maximum
relative error across the refined sample times was 0.0685%.
Interpolating arrival times for cumulative volumes gives the following
differences. Positive values indicate a later arrival than Flow.

| Cumulative SEA | Flow day | Half-day error, h | New controller error, h |
|---|---:|---:|---:|
| 1 mL | 318.8519 | -23.030 | -0.073 |
| 100 mL | 360.3783 | -21.843 | -0.111 |
| 10 L | 402.9836 | -17.128 | +0.027 |
| 1,000 L | 466.0502 | -15.501 | +0.209 |

These checks quantify agreement at the specified resolution. They do
not establish convergence to a timestep-independent physical solution.
Standard CPU Flow produced 8.426321 Sm³ with 58 steps. GPU Flow produced
8.466126 Sm³ with 61. Comparing breakthrough using only these coarser
runs would obscure the effect of temporal resolution.

### Final state against quarter-day Flow

| Darcy H100 run | Pressure RMSE, bar | Sw RMSE | Sg RMSE | SEA fraction RMSE |
|---|---:|---:|---:|---:|
| Flow endpoints | 0.4135 | 0.001923 | 0.002913 | 0.002812 |
| Field average, half day | 0.04104 | 7.619e-05 | 0.0002872 | 0.0004561 |
| Per producer, quarter day | 0.03596 | 5.523e-05 | 0.000273 | 0.0004543 |

All 44,431 active cells are matched by global ID against restart 1,019.
The archive also includes Rs and Rv errors, with separate statistics
where the corresponding phase is present. The maximum relative component
inventory error of the independent run was 1.01e-07. The largest
reported relative SEA mass error was 1.11e-14.

### Field and well accuracy against quarter-day Flow

| Run | Final oil error | Final water error | Final gas error | Peak field pressure error, bar | Peak connected well pressure error, bar |
|---|---:|---:|---:|---:|---:|
| Darcy H100, independent | −0.045% | −0.074% | +0.060% | 0.030 | 5.057 |
| OPM Flow CPU, standard | −0.222% | +1.530% | +0.224% | 0.051 | 14.949 |
| OPM Flow GPU DILU | −0.198% | +1.480% | +0.197% | 0.045 | 15.290 |
| JutulDarcy CUDA | −0.175% | +2.182% | +0.140% | 0.078 | 17.746 |

The production errors use cumulative volumes. Pressure maxima cover the
40 original dates. The well comparison excludes dates when Flow reports
zero pressure for a disconnected well, since Julia can hold its previous
value. The largest remaining independent Darcy pressure discrepancy was
C-1H on day 345, with zero surface injection and internal crossflow.
Its 5.057 bar difference against refined Flow is much larger than the
error on replay of standard Flow's step grid. The well column during a
stop remains sensitive to timestep history.

### Injection accounting

All schedules reached 1,014,840.283 Sm³ of external water injection
up to summary precision. Darcy counts external tracer inflow once.
Standard CPU Flow counts extra water returning through gas injector
connections in its gross tracer vector. Its final `FTITSEA − FWIT`
is +900.9375 Sm³. The restart checks identify returns on C-1H at days
345 and 424 and C-4H at day 502. Standard GPU Flow reports −14.9375 Sm³
for the same difference. We retain each simulator's tracer totals and
compare surface water injection using `FWIT`.

## Timings

The table gives medians of three trials in seconds. Each engine uses its
own internal simulation timer. The last column measures a fresh process
for Darcy and Flow, and a synchronized warm call including setup for Julia.
Compilation, worker initialization and restart or cell exports are excluded.
The quarter-day Flow run writes output and serves as an accuracy reference
only.

| Engine and stepping | Accepted | Newton | Linear | Simulation, s | With setup, s |
|---|---:|---:|---:|---:|---:|
| Darcy H100, independent | 1,041 | 2,340 | 7,064 | 11.700 | 12.620 |
| Darcy H100, previous | 576 | 1,447 | 5,299 | 7.060 | 7.764 |
| Darcy H100, Flow endpoints | 60 | 405 | 1,987 | 1.861 | 2.489 |
| Darcy CPU, Flow endpoints | 60 | 380 | 2,785 | 59.295 | 59.600 |
| OPM Flow CPU | 58 | 202 | 333 | 72.430 | 76.296 |
| OPM Flow GPU DILU | 61 | 280 | 5,020 | 71.360 | 74.117 |
| JutulDarcy CUDA | 89 | 385 | 1,910 | 91.022 | 96.319 |

- [Darcy](h100.json) used Rust 1.88.0, CUDA 12.8.1 and a single H100
  80 GB on a four-core, 16 GiB worker. One host thread handled the
  solver. Each mode had an untimed export before rotating trial order.
  The independent modes received no Flow endpoints. During SEA transport
  they used CNV 1e-4, material balance 1e-9 and linear tolerance 0.01.
  Before transport and during replay the balance limit was 1e-7.
- The two replay runs targeted all 58 [CPU Flow endpoints](steps.txt).
  The time grids agree through day 424. The GPU run retried four times
  and the CPU run twice. Each added two accepted steps. They first split
  at different points, so only the common prefix is an exact step match.
- [CPU Flow](flow.json) used Debian package 2024.10+ds-6 on one CPU
  thread. [GPU Flow](flow_gpu.json) used the 2026.10 NVIDIA image with
  one host thread, GPU DILU and matrix well contributions. Their versions
  and solvers differ. Both used an output-enabled warm-up and fresh
  processes with output disabled for timing.
- [JutulDarcy 0.4.2](jutul_gpu_flat.json) used Julia 1.11.6, Jutul 0.5.13,
  CUDA.jl 6.6.0, GMRES and CPR with `ka_cuda` and flat secondary variables.
  One Julia thread and one BLAS thread ran after a 507.6 s cold call.
  The reservoir residual is a CUDA array. Wells and facility evaluation
  remained on the host. The run exported black-oil and water injection
  results only. No SEA accuracy claim is possible for this run.

The GPU workers were separate Modal H100 instances. Work counts,
convergence criteria, output scope and timing boundaries differ. These
measurements describe this case and the specified configurations.

### CPU and GPU verification

An additional independent run compared 3,381 matrix assemblies,
26,269 well solves and 1,004 accepted tracer steps with host calculations.
The maximum scaled matrix error was 2.51e-10 and the maximum tracer
difference was 5.40e-14. Both backends form the pressure difference
before applying gravity, avoiding cancellation when phase pressures are
nearly equal. The verification overhead is excluded from timings.

## Reproduce

The [measured solver revision](https://github.com/LukasMosser/darcy/commit/ab51d6aa4faec6d4b89dde34231e0306466c411a)
has the source digest in both H100 archives. Use the benchmark scripts
from this directory's revision. These commands check the archived
summaries offline without downloading data or launching workers.

```sh
python3 -m unittest discover -s bench/norne
python3 bench/norne/check_winter.py
python3 bench/norne/compare_winter.py
python3 bench/norne/plot_winter.py
```

For a local CUDA run, fetch the pinned input and run the 40-date prefix.

```sh
python3 bench/norne/fetch.py
cargo run --release --locked --features cuda --bin darcy-history -- .data/norne/NORNE_ATW2013.DATA --intervals 40 --gpu
```

For the previous controller add `--field-tracer --tracer-max-dt 0.5`.
For replay use `--endpoints results/norne/winter/steps.txt`.
To regenerate the benchmark, the following commands use paid Modal
workers with the same local deck. Raw data stay in `.data/`.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow.py --winter
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow_gpu.py --winter
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_gpu.py --winter --seconds 990
uv run --no-project --with modal==1.6.4 modal run bench/norne/refined_flow.py --winter --subdivisions 4 --cells
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --winter
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --winter --sensitivity
python3 bench/norne/compare_winter.py --write
python3 bench/norne/check_winter.py --cells
python3 bench/norne/compare_winter.py --cells
python3 bench/norne/plot_winter.py
```

The [Norne input data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
