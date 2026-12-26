# Norne through water injection and conversion to gas

Darcy ran **44,431 active cells through 13 October 1998** in **1.685 s**
on an H100 and **26.352 s** on a single CPU thread on the same worker.
Both runs used the 39 substeps of [OPM Flow 2024.10](flow.json).
Across the 27 report dates, Darcy matched Flow's water injection history.
Final pressure RMSE was **0.00221 bar**. The largest local difference
occurred on day 329, three days after C-1H switched to gas injection.

The arrival of the first few litres of seawater at producers depended
strongly on timestep size. With Flow's steps, Darcy produced 6.124 L and
Flow produced 6.123 L. With independent adaptive steps, Darcy produced
**0.586 L**. The [refinement study](#timestep-sensitivity) shows why an
agreement check needs to specify the timestep sequence.

![Day-341 seawater concentration and difference from Flow near C-1H, with cumulative arrival under timestep refinement](sea.svg)

## What changed

- After the [day-252 workovers](../events/README.md), C-1H injected
  water for six report intervals with a 600 bar pressure limit.
  `WTRACER` set the SEA concentration to one. By day 326 C-1H had injected
  465,520.59 standard m³. E-3H returned to production and C-1H then
  switched to gas. All 48 final open completion coordinates matched the
  Flow restart, across six producers and two injectors.
- CUDA now solves rate and bottom-hole pressure constraints, differentiates
  completion rates, chooses Newton damping and advances the passive SEA
  tracer. The implicit transport solve mixes water from all completions
  of a well, including crossflow. Rust prepares schedule controls, accepted
  pressure heads and conversion factors, checks convergence, manages
  timesteps and produces reports.
- The [equations and implementation limits](../../../docs/corner-point.md#norne-history)
  cover the first 341 days starting on 6 November 1997. Later history,
  active tracers besides SEA and general group control remain outside
  this benchmark.

## Timings

[Darcy raw trials and accuracy results](h100.json) cover one H100 80 GB
HBM3 worker with Intel family 6 model 207, four allocated CPU cores,
16 GiB and one host thread. Rust 1.88.0 and CUDA 12.8.1 built one binary
for all modes. After verification and cell exports, each mode ran in
three fresh processes with rotating order. Each column reports its own
median. Process time includes parsing, initialization, simulation and
exit. It excludes worker creation, compilation and CSV export.

| Darcy mode | Steps | Newton / linear | Process, s | Simulation, s | Linear, s | Tracer, ms |
|---|---:|---:|---:|---:|---:|---:|
| CPU | 39 | 188 / 1,628 | 26.352 | 26.009 | 20.768 | 56.29 |
| GPU with host wells, damping and tracer | 39 | 181 / 1,081 | 1.721 | 1.063 | 0.747 | 50.39 |
| GPU with host tracer | 39 | 181 / 1,080 | 1.730 | 1.062 | 0.746 | 50.00 |
| GPU | 39 | 181 / 1,080 | **1.685** | **1.022** | 0.747 | **7.78** |
| GPU with independent adaptive steps | 50 | 213 / 1,265 | 1.876 | 1.217 | 0.878 | 9.63 |

The matched GPU run used seven pressure levels and 2,061 AMG cycles.
It ran **15.64×** faster end to end than the single-thread CPU run.
Moving wells and damping alone had little effect on elapsed time.
Moving the tracer reduced its stage time by **6.43×**. Together the
changes reduced median process time by **2.1%** relative to the first
GPU mode. None of the five modes rejected a step.

### Other simulators

The following are separate workers and builds. Each had one application
thread and three measured trials after a warm-up or output run. Elapsed
time covers a fresh process for Flow and a warm, synchronized call for
Julia. Different convergence tests, substeps, supported physics and
timer boundaries limit direct speed comparisons.

| Solver | Steps | Newton / linear | Elapsed, s | Simulation, s | Produced SEA, L |
|---|---:|---:|---:|---:|---:|
| [Flow 2024.10 CPU](flow.json) | 39 | 116 / 181 | 45.127 | 41.52 | 6.1234 |
| [Flow 2026.10 H100 DILU](flow_gpu.json) | 39 | 145 / 3,314 | 46.044 | 43.27 | 6.1037 |
| [JutulDarcy 0.4.2 H100](jutul_gpu_flat.json) | 58 | 206 / 889 | 54.737 | 49.50 | Unmeasured |

Flow CPU ran on AMD family 25 model 1. Both GPU references used Intel
family 6 model 143 and H100 80 GB. Flow recorded GPU DILU setup and
application. Two of its substeps ended at days 3.2 and 335.6 compared
with 4 and 336.8 on CPU. Julia 1.11.6 used the flat CUDA reservoir path,
GMRES and CPR, with wells and the facility evaluated on the host.
The parser reported unsupported `THPRES` and `VAPPARS`. Its water injection
total matched Darcy's. Relative to CPU Flow, cumulative oil, gas and
water production differed by +0.0148%, −0.0538% and +1.180% respectively.
The Julia driver exported no tracer fields.

## Accuracy against CPU Flow

All cell comparisons use the 44,431 active global IDs from the Flow grid.
At the final date the matched GPU run had a field pressure of 244.65745 bar
versus Flow's 244.65692 bar. Cumulative oil, gas and water production
differences were −0.000301%, −0.003434% and −0.003092%. Across reports
the largest bottom-hole pressure difference was 0.2493 bar at C-1H.

| Day 341 quantity | Matched RMSE | Matched max absolute difference | Independent RMSE |
|---|---:|---:|---:|
| Pressure, bar | 0.002206 | 0.25771 | 0.07485 |
| Water saturation | 0.00008414 | 0.01193 | 0.0002449 |
| Gas saturation | 0.00008339 | 0.01193 | 0.0005501 |
| SEA concentration | 0.00005923 | 0.004747 | 0.001303 |

The independent run had a maximum well pressure difference of 3.33 bar.
Its cumulative oil, gas and water production differences were +0.0205%,
−0.0114% and −0.9012%. The largest matched SEA difference was 0.475
percentage points at one-based I, J, K of (25, 41, 18).

### Pressure near the gas switch

Day 329 exceeded the 0.02 bar RMSE check against the original reference.
The largest difference was at (26, 43, 19), next to C-1H. The checker
prints a warning and tracks this known discrepancy separately with
regression bounds of 0.022 bar RMSE and 3.5 bar peak. For a second
comparison we ran [Flow with tighter tolerances](strict/flow.json)
and [the same Darcy GPU solver](strict/h100.json) on its [substep times](strict/steps.txt).
The tighter run sets both CNV tolerances to 0.0001 and relaxed material
balance to 1e−7. It changed three substep endpoints and took 166 Newton
iterations. This was a sensitivity check with output enabled, excluded
from the timing table.

| Day 329 comparison | Pressure RMSE, bar | Largest difference, bar |
|---|---:|---:|
| Original GPU and original Flow | 0.021293 | 3.42326 |
| Unchanged original GPU snapshot and tighter Flow | 0.000145 | 0.00347 |
| GPU and tighter Flow at matching endpoints | 0.000166 | 0.00347 |

With tighter Flow settings, the largest matched pressure RMSE across
all dates was 0.000681 bar. Day 341 reached 0.000113 bar. These results
show sensitivity to the reference run. The tolerance and timestep
changes in Flow prevent isolating either effect entirely.

### Conservation and CPU checks

In a separate audit, Rust evaluated 220 assemblies, 1,153 well solves,
181 damped Newton updates and 11 active transport steps alongside CUDA.
The largest scaled differences were 7.86e−8 for the matrix, 7.38e−12 for
the residual, 9.09e−13 for wells, 2.22e−16 for primaries and 7.62e−14
for SEA. The maximum relative tracer imbalance was 6.75e−15. Component
inventory errors stayed below 1e−7 on the matched GPU run.

## Timestep sensitivity

The [original endpoints](steps.txt) include steps of 16 and 29 days
as water injection starts. Independent adaptive stepping respects the
deck's 10-day maximum. To isolate timestep size during transport, we
replayed the original trajectory through day 252 and subdivided each
remaining step evenly, preserving all existing endpoints.

| Maximum step after day 252 | Accepted steps overall | Produced SEA, standard litres |
|---|---:|---:|
| Original | 39 | 6.12435 |
| 10 days | 42 | 0.54031 |
| 5 days | 50 | 0.13650 |
| 2 days | 77 | 0.041706 |
| 1 day | 118 | 0.026526 |

Every refinement injected the same total water and preserved the tracer
balance. Coarser implicit steps spread tracer farther downstream, which
is consistent with numerical diffusion. The one-day result still differs
appreciably from the two-day result. Early production has yet to show
timestep convergence.

## Reproduce

The first command checks the archived JSON without Modal or CUDA.
The remaining local commands use the [pinned deck](../../../bench/norne/fetch.py).
The CUDA build requires a supported NVIDIA device and toolkit.

```sh
python3 bench/norne/check_sea.py
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo test --release --locked --test history -- --include-ignored
cargo build --release --locked --features cuda --bin darcy-history
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 27 --gpu
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 27 --gpu --endpoints results/norne/sea/steps.txt
```

Replace `--gpu` with `--verify-assembly` for the audit,
`--gpu-host-wells` for host wells, damping and transport or
`--gpu-host-tracer` for host transport alone.

These commands use billable Modal workers. Run each Flow CPU reference
before the corresponding Darcy study. Raw files stay under `.data/`.
The last two commands use those files to recompute cell errors and the
figure, including the original day-329 GPU snapshot against tighter Flow.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow.py --sea
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --sea
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow_gpu.py --sea
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_gpu.py --sea --seconds 720
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow.py --strict
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --strict
python3 bench/norne/check_sea.py --cells
python3 bench/norne/plot_sea.py
```

The [Norne input data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
