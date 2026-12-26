# Norne ATW 2013 through day 252

Darcy advanced **44,431 active cells from 6 November 1997 through 16 July
1998**. Both shut-in producers resumed production through the connections
specified in the workovers. Moving Newton updates and phase switching to
CUDA reduced median process time from **1.742 s to 1.462 s** on the same
H100. The simulation itself took **0.727 s** with device updates.

The comparison with [OPM Flow 2024.10](flow.json) uses the same 28
substep endpoints. Day-252 pressure RMSE was **0.000834 bar** across
all active cells. With [independent adaptive steps](#independent-timesteps),
Darcy finished in **1.609 s** and the pressure RMSE was **0.0609 bar**.

![H100 simulation time by Newton update mode and timestep controller, with B-4H and D-4H oil rates through shut-ins and reopenings](events.svg)

## Shut-ins and reopenings

A whole-well shut-in removes the well from the equations. An open producer
with a zero target can still have internal crossflow. Later `WELOPEN`
records with three zero coordinates close individual connections. Repeated
`COMPDAT` records reopen a subset with updated connection factors.
The [schedule reader](../../../src/corner/wells/schedule.rs) keeps the full
well definitions so these changes can be applied in order.

| Producer | Shut interval, days | Original connections | Reopened | First report after reopening | Oil, Darcy / Flow, Sm³/day | BHP, Darcy / Flow, bar |
|---|---|---:|---:|---:|---:|---:|
| B-4H | 143–168 | 20 | 3 | 176 | 2,015.298 / 2,015.300 | 233.463 / 233.460 |
| D-4H | 201–220 | 26 | 7 | 229 | 2,251.497 / 2,251.483 | 221.390 / 221.387 |

Both producers had zero oil, water and gas rates at every shut-in report.
Across all reports after reopening, the largest absolute oil rate
difference was 0.0061% of the Flow peak for B-4H and 0.0234% for D-4H
at matched steps.
C-1H remained shut after it entered the schedule on day 229. The final six
flowing wells included five producers and one gas injector. All **37**
open connection coordinates matched the Flow restart. In the reference
JSON, `open_connections` records connection flags independently of well
status. For example, B-4H was shut at day 144 even though individual
connections had yet to be closed.

The [day-341 study](../sea/README.md) continues through C-1H water
injection, seawater transport and conversion to gas injection.
The [scope and equations](../../../docs/corner-point.md#norne-history)
describe the current implementation.

## Timings at matched substeps

Numbers are independent medians of three trials after warm-up. Process
time includes reading the deck, initialization, simulation and exit.
It excludes building, staging, worker provisioning and cell or restart
exports. The stage times are included in simulation time. RSS measures
host memory only.

| Worker and solver | Process, s | Setup, s | Simulation, s | Assembly, s | Linear, s | Update, ms | Peak RSS, MiB | Newton / linear iterations |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H100 worker · Darcy CPU | 21.610 | 0.341 | 21.252 | 4.561 | 16.473 | 206.94 | 201.2 | 132 / 1,155 |
| H100 worker · CUDA assembly and solve | 1.742 | 0.604 | 0.984 | 0.089 | 0.578 | 199.10 | 385.2 | 127 / 781 |
| H100 worker · CUDA through Newton updates | 1.462 | 0.589 | 0.727 | 0.051 | 0.539 | 3.75 | 382.6 | 127 / 781 |
| One core · Darcy CPU | 19.190 | 0.488 | 18.672 | 4.185 | 14.197 | — | 198.9 | 132 / 1,155 |
| One core · Flow 2024.10 | 35.302 | 3.060 | 31.560 | 8.650 | 8.180 | — | 718.9 | 83 / 136 |

- The [H100 trials](h100.json) used a single NVIDIA H100 80 GB HBM3
  worker with AMD family 25 model 1, four allocated CPU cores and 16 GiB.
  The same Rust 1.88.0 and CUDA 12.8.1 binary ran all modes, with one host
  thread and rotating trial order. The full GPU path ran **14.78×** faster
  end to end than the CPU mode on this host. The two CUDA modes used seven
  pressure levels and 1,494 AMG cycles each.
- Moving updates to CUDA reduced the update timer by **53.1×** and
  simulation time by **26.1%**. The correction and the next iterate stay
  on the device. Reduced transfers also affect the assembly and linear
  timers. Rust still selects damping, solves well constraints using the
  completion states and advances history on acceptance. Only accepted
  steps and the explicit audit read back the complete state.
- The [one-core pair](paired.json) used a separate AMD family 25 model 1
  worker with 4 GiB and alternating process order. Darcy was **1.84×**
  faster end to end. Flow used fewer iterations and had a faster CPU
  linear stage. Convergence tests, accounting and timer boundaries
  differ. Flow rounds stage timers to 0.01 s.

### Independent timesteps

Both runs below used CUDA for the Newton updates and the original deck
without Flow step data. The previous controller restarted at one day on
each report. The new one carries its proposal across report boundaries,
responds to Newton iteration counts and balances the last few steps
within the 10-day deck limit. Neither run rejected a step.

| Controller | Steps | Newton | Process, s | Simulation, s | Pressure RMSE, bar | Max BHP error, bar | Oil total | Gas total | Water total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Previous | 63 | 253 | 2.029 | 1.261 | 0.07162 | 0.656 | −0.0208% | +0.0665% | −0.991% |
| Adaptive | 37 | 157 | 1.609 | 0.830 | 0.06092 | 0.593 | −0.0367% | +0.0729% | −0.842% |

Simulation time fell **34.2%**. Against the 28-step reference, pressure
and water production improved while cumulative oil and gas errors grew
slightly. These comparisons include temporal discretization differences.
The maximum BHP error covers all 19 dates.

## Validation at matched substeps

The [28 endpoints](steps.txt) come from the Flow summary. They supersede
the deck's timestep sizes for this experiment. Darcy reads the original
[OPM deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA)
and calculates the entire solution from initialization. Flow reads a copy
ending after the 19th date with restart output requests adjusted. The
input manifest covers all 58 files.

| Day 252 | Flow CPU | Darcy H100 | Darcy minus Flow |
|---|---:|---:|---:|
| Field pressure, bar | 249.21127 | 249.21197 | +0.00070 bar |
| Oil produced, Sm³ | 3,748,051.75 | 3,747,998.46 | −0.00142% |
| Gas produced, Sm³ | 422,363,008.00 | 422,341,510.30 | −0.00509% |
| Water produced, Sm³ | 4,668.19 | 4,667.86 | −0.00704% |
| Gas injected, Sm³ | 440,180,768.00 | 440,180,771.10 | +0.00000071% |

- The maximum BHP error across all wells and dates was 0.0284 bar on
  D-1H. The maximum component inventory error relative to initial mass
  was 1.01e−7 or less, including injected gas.
- Global cell IDs matched the Flow active mask at each of the 19 dates.
  The largest pressure RMSE was 0.001303 bar on day 87. Day-252 maximum
  pressure error was 0.00586 bar. Water and gas saturation RMSE were
  1.37e−5 and 1.44e−5. Local dissolved gas ratio errors can still be
  large where little oil remains. The largest Rs difference among cells
  with Flow oil saturation above 1e−5 was 124.63 Sm³/Sm³ on day 41.
- The untimed verification run checked **155 assemblies and 127 Newton
  updates** against Rust. All phase flags agreed. Maximum residual
  difference scaled by timestep over pore volume was 4.65e−12. The
  largest scaled Jacobian entry and primary update differences were
  6.80e−8 and 1.32e−16 respectively. The scale divides the absolute
  difference by the larger of one and the magnitude of the Rust value.

## Other simulator configurations

These runs use separate workers and solver versions. The Flow GPU
comparison uses fresh processes. Julia reports warm in-process calls
including deck parsing, setup, simulation and summary creation. The
timers exclude Julia startup, imports and the first call. Direct speedup
ratios across these different measurement methods would be misleading.

### OPM Flow GPU

[Flow 2026.10 GPU DILU](flow_gpu.json) took **30.374 s** per process
and **28.15 s** for simulation on its H100 worker with one host thread.
The median linear stage took 17.12 s with 103 Newton and 2,440 linear
iterations. Each run confirmed H100 execution and DILU update and apply
kernel tuning. The GPU configuration accelerates the linear solve.
It took 28 substeps with the second ending at day 3.2 instead of day 4.
Final field pressure was 249.22119 bar. Differences from the CPU reference
include the release, solver choice and timestep change.

### JutulDarcy

The [one-core Modal run](jutul_modal.json) used Julia 1.11.6, JutulDarcy
0.3.10 and GeoEnergyIO 1.1.34. It took **43.264 s** per warm call and
**40.112 s** for simulation. The [local run](jutul.json) took 28.158 s
per warm call. Both used 36 accepted steps and reached all 19 dates.
The grid contained **44,417 cells**, 14 fewer than Flow. The parser skipped
`THPRES` and `VAPPARS`. This version disables zero-ORAT producers.
Both shut-in and reopening sequences were observed. On Modal the day-252
field pressure was 249.22137 bar, and cumulative oil, gas and water differed
from Flow by +0.220%, −0.396% and +9.15%. These are diagnostic results.

The [fused CUDA attempt](jutul_gpu.json) used JutulDarcy 0.4.2,
Jutul 0.5.13 and CUDA.jl 6.6.0 on an H100. Julia reported an
`InvalidIRError` while compiling the [three-phase relative-permeability
update](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.4.2/src/variables/relperm/advanced.jl#L246-L262)
before completing a timestep.

The [second H100 run](jutul_gpu_flat.json) used the same packages and
input with `secondary_scheme=:flat`. The reservoir ran on CUDA using
GMRES and CPR. The driver verified `SolveFullyOnDevice` execution and a
GPU-resident residual. Well and facility equations ran on the host.
After a 427.08 s first call including compilation, two warm calls finished
before the 540 s process limit interrupted the third. The archive records
the timeout and both completed measurements. There is no three-run median.

| Warm call | Total, s | Setup, s | Simulation, s | Steps | Newton / linear iterations |
|---|---:|---:|---:|---:|---:|
| 1 | 39.773 | 5.987 | 33.786 | 42 | 141 / 539 |
| 2 | 37.621 | 4.230 | 33.390 | 42 | 141 / 539 |

JutulDarcy 0.4.2 with GeoEnergyIO 1.2.4 used **44,431 active cells**.
All 19 dates and both reopenings appear in the last completed output.
Day-252 field pressure was 249.19012 bar. Cumulative oil, gas and water
differed from Flow CPU by −0.0509%, +0.0464% and +2.70%. The parser still
skipped `THPRES` and `VAPPARS`. Package versions, grid and timestep choices
differ from the JutulDarcy CPU run, so these times cannot isolate the
effect of GPU acceleration.

## Reproduction

The measurements on this page use [revision 4849a74](https://github.com/LukasMosser/darcy/tree/4849a74c5c17770ecb30833fbdeeaeb53de09b8c).
On current builds, use `--gpu-host-wells` in place of `--gpu` to retain
the host well equations and damping used in these measurements.

The first two commands use the published JSON files offline. The Rust
integration tests need the 58 pinned files. The default history run stops
after the first date, so the longer simulations specify `--intervals 19`.

```sh
python3 bench/norne/check_events.py
python3 bench/norne/plot_events.py
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo test --release --locked --test history -- --include-ignored
cargo build --release --locked --features cuda --bin darcy-history
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 19 --gpu
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 19 --gpu --endpoints results/norne/events/steps.txt
```

Use `--gpu-assembly` to keep primary updates on the host or
`--verify-assembly` to check the device computation against Rust. To
reproduce the former timestep controller, use `--legacy-steps` without
`--endpoints`.

The following Modal commands consume paid compute. They run from the
repository root. Generate the CPU Flow reference before the timing runs.
The last command checks raw exported cells and requires the reference and
H100 runs on disk. Raw files, logs and the original deck stay under `.data/`.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/time_extended.py --events
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --events
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow_gpu.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_modal.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_gpu.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_gpu.py --flat
python3 bench/norne/check_events.py --cells
```

Both Julia CUDA commands use a 540 s process limit. For more time to
complete the three warm calls, append `--seconds 720` to the flat run.
For local Julia, instantiate the [pinned packages](../../../bench/JUTUL.md)
and run `uv run --no-project --with modal==1.6.4 python bench/norne/events_jutul.py`.

The [Norne input data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
