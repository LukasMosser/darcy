# Norne through the October 1998 shutdown and reopening

Darcy ran the first **29 reports** of Norne ATW 2013, from 6 November
1997 to 1 November 1998. The 44,431-cell model stopped surface production
and injection for four days, then resumed through a changed completion
set. The GPU run took **1.799 s** using Flow's 42 substeps. Pressure
RMSE at day 360 was **0.00374 bar** against that reference.

For early seawater arrival, the new independent controller brought
cumulative production from **1,685.73 mL to 105.76 mL**. The half-day
Flow study produced 106.90 mL. The extra resolution cost 2.64 seconds
on H100. The quarter-day study produced 94.98 mL, so timestep sensitivity
remains material even at half a day.

![Norne surface rates, C-1H completion water crossflow and early tracer production against three Flow discretizations](reopen.svg)

## Shutdown and reopening

On 13 October, `WELOPEN` closed every C-4H connection. Six producers
and the C-1H gas injector retained open connections with zero targets.
They could still exchange fluids internally. All engines reported zero
net surface production and injection on 17 October, day 345. Darcy
starts a fresh injection column when a zero-rate injector resumes.

Two C-4H completions reopened after day 345 at (11, 35, 19) and
(12, 35, 20). The last 15 days used gas targets of 1,991,812.448
standard m³/day at C-4H and 543,718.785 at C-1H. All six producers resumed.
The final 48 open completion coordinates agreed with the Flow restart.

| Quantity | Darcy GPU on Flow steps | CPU Flow |
|---|---:|---:|
| Day 345 C-1H bottom-hole pressure, bar | 260.6971 | 261.1269 |
| Day 360 C-1H bottom-hole pressure, bar | 277.6852 | 277.7334 |
| Day 360 C-4H bottom-hole pressure, bar | 298.5083 | 298.5034 |
| Day 360 field pressure, bar | 244.00933 | 244.00877 |
| Day 360 oil rate, standard m³/day | 22,017.42 | 22,017.56 |

### What the tracer counters measure

At shutdown, the [CPU Flow restart](flow.json) shows 32.5693 standard
m³/day of water flowing into C-1H from two layers and returning through
two others. Net well flow was below 0.000001 standard m³/day. CPU Flow's
`FTIRSEA` reported the gross return as injection. Its cumulative tracer
injection increased by 130.28 standard m³ over the four days. Flow GPU
reported zero injection and a small positive tracer production rate.
The builds and solver settings differ.

Darcy counts only external seawater in the injection total. Its well
mixing nodes redistribute tracer internally. The injected total stayed
at 465,520.59 standard m³ and cumulative production stayed unchanged
during the shutdown. The adaptive run's largest relative tracer imbalance
was 4.57e−15. The checker preserves the differences between reporting
conventions. JutulDarcy retained the last flowing pressure for disconnected
C-4H while Darcy and both Flow builds reported zero.

## Timing on separate Modal workers

Each row shows the median of three runs. Process time for Darcy and
Flow includes setup and exit. The timed processes omit cell and restart
exports. Julia elapsed time covers a warm, synchronized call including
setup. No timing includes worker provisioning or compilation. Different
versions, physics, timers and timesteps limit comparisons across engines.

| Solver and timestep policy | Steps | Newton / linear | Elapsed, s | Simulation, s |
|---|---:|---:|---:|---:|
| [Darcy CPU, Flow steps](h100.json) | 42 | 210 / 1,779 | 32.067 | 31.718 |
| Darcy H100, Flow steps | 42 | 200 / 1,173 | **1.799** | 1.127 |
| Darcy H100, Newton only | 53 | 232 / 1,362 | 1.996 | 1.327 |
| Darcy H100, adaptive tracer | 273 | 690 / 2,875 | 4.640 | 3.936 |
| [Flow 2024.10 CPU](flow.json) | 42 | 127 / 198 | 46.179 | 42.81 |
| [Flow 2026.10 H100 DILU](flow_gpu.json) | 42 | 160 / 3,540 | 74.934 | 71.00 |
| [JutulDarcy 0.4.2 H100](jutul_gpu_flat.json) | 61 | 224 / 985 | 57.662 | 53.30 |

- Darcy used one Rust 1.88.0 / CUDA 12.8.1 binary on one H100 80 GB
  HBM3 worker, Intel family 6 model 143, four CPU cores, 16 GiB, one host
  thread and rotating process order. The matched GPU run was **17.82×**
  faster than the single-thread CPU mode and used seven pressure levels
  with 2,238 AMG cycles. No Darcy run rejected a step.
- Flow CPU used one AMD family 25 model 1 core. Flow GPU used GPU DILU
  and one application thread. The Julia and Flow GPU workers each had
  H100 80 GB HBM3 and Intel family 6 model 143. Flow GPU spent 52.88 s
  in its linear stage. Its 42 endpoints differ from CPU Flow's.
- Julia 1.11.6 used one Julia and BLAS thread, flat CUDA reservoir
  execution, GMRES and CPR. Wells and facility ran on the host.
  The parser skipped `THPRES` and `VAPPARS`. The driver did not export
  tracer results. Cumulative oil, gas and water differences from CPU
  Flow were +0.0044%, −0.0402% and +1.2203%.

## Accuracy and temporal refinement

The [original substeps](steps.txt) include 16- and 29-day steps when
C-1H begins injecting water. At those endpoints cumulative oil, gas
and water production differed from CPU Flow by −0.00053%, −0.00294%
and +0.00084%. The largest matched day-360 pressure difference was
0.0369 bar. The day-329 peak discussed in the [previous study](../sea/README.md)
persists. The separate CPU/CUDA audit covered 1,323 well solves and
14 tracer steps. The largest scaled tracer difference was 7.62e−14.

The independent [adaptive controller](../../../docs/corner-point.md#timestep-selection)
limits both the concentration change in the most affected cell and
relative growth in the dilute produced stream. It controls the entire
coupled timestep. The [half-day](refined_flow.json) and
[quarter-day](refined_flow-4.json) Flow runs insert intermediate
`TSTEP` records after day 252 while keeping all original controls and
dates. They tighten CNV to 1e−4, including relaxed CNV, and relaxed
material balance to 1e−7. Intermediate reporting can also refresh history
controls. These runs measure sensitivity to the discretization and
convergence settings.

| Independent H100 run vs half-day Flow | Newton only | Adaptive tracer |
|---|---:|---:|
| Day 341 produced SEA error | +2,827% | −1.49% |
| Day 360 produced SEA error | +1,477% | −1.07% |
| Day 360 cell pressure RMSE, bar | 0.31815 | 0.04632 |
| Day 360 cell SEA concentration RMSE | 0.001697 | 0.00000630 |
| Maximum well pressure difference, bar | 11.65 | 1.13 |

See the [cell and well comparison](comparison.json). Against this finer
reference, adaptive cumulative oil, gas and water errors were −0.0479%,
+0.0773% and −0.340%. Against coarse CPU Flow, the same adaptive run
had 0.3325 bar cell pressure RMSE, an 11.30 bar peak well pressure
difference and −2.57% water production error. Its largest relative
component inventory error was 8.68e−8.

At a quarter-day cap, Flow produced 94.98 mL by day 360. The default
adaptive result was 11.36% higher. Subdividing the original Darcy
endpoints after day 252 to a quarter day gave 94.94 mL, within 0.04%
of that study. The capped Darcy runs retain the original initial
trajectory and all original endpoints. They are distinct from independent
adaptation. Agreement at a shared resolution does not establish a
timestep-converged breakthrough time.

## Reproduce

The first two checks use only the archive. The remaining local commands
require the pinned Norne inputs. The final command requires CUDA. Use
`--newton-only` for the previous independent controller, `--endpoints
results/norne/reopen/steps.txt` for replay or `--tracer-max-dt 0.25`
for a tighter independent cap.

```sh
python3 bench/norne/check_reopen.py
python3 bench/norne/compare_refined.py
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo test --release --locked --test history -- --include-ignored
cargo run --release --locked --features cuda --bin darcy-history -- .data/norne/NORNE_ATW2013.DATA --intervals 29 --gpu
```

The measured [source revision](https://github.com/LukasMosser/darcy/commit/201782ed2197443452a6d1f487bbbe1ba83275f0)
is identified by the source digest in h100.json. The commands below
use paid Modal workers and keep raw data under `.data/`. The comparison
script's `--write` mode regenerates the fine cell archive from raw exports.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow.py --reopen
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py --reopen
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow_gpu.py --reopen
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_jutul_gpu.py --reopen --seconds 720
uv run --no-project --with modal==1.6.4 modal run bench/norne/refined_flow.py --cells
uv run --no-project --with modal==1.6.4 modal run bench/norne/refined_flow.py --subdivisions 4
python3 bench/norne/compare_refined.py --write
python3 bench/norne/check_reopen.py --cells
python3 bench/norne/compare_refined.py --cells
python3 bench/norne/plot_reopen.py
```

The [Norne input data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
