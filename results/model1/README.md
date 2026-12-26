# SPE10 Model 1 on H100

Darcy completed the **8,000-day schedule in 3.065 seconds** per fresh process
and **2.714 seconds** per warm call. Against OPM Flow CPU, cumulative oil
differed by −12.30 STB (−0.0291%) and cumulative gas by +0.164 Mscf (+0.0095%).
All six configurations reported every ten days for 800 reports.

The [pinned OPM case](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10/SPE10-MOD01-01.DATA)
has 100 × 1 × 20 active cells, strong permeability contrasts and two wells
completed across all 20 layers. GI01 injects dry gas at 0.2461 Mscf/day
with a 10,000 psia ceiling. OP01 produces at 95 psia. The three-equation
solver handles dead oil and free gas here. Water is immobile. The deck
does not exercise solution gas or vaporized oil.

![Gas breakthrough and cumulative oil production with signed deviations from Flow CPU](history.svg)

## Timings

Each timing is the median of three full runs. The counts describe the
history run for that configuration. Follow the links for trial times,
hardware, solver diagnostics and host memory. The [timing table](timings.csv)
is regenerated directly from those files.

| Simulator and linear solver | Process (s) | Warm call (s) | Steps | Newton | Linear |
|---|---:|---:|---:|---:|---:|
| [Darcy H100, CPR-AMG](darcy-gpu/SPE10-MOD01-01.json) | **3.065** | **2.714** | 843 | 2,497 | 6,105 |
| [Darcy CPU, pressure band + ILU](darcy-cpu/SPE10-MOD01-01.json) | 4.439 | 4.459 | 835 | 2,454 | 4,159 |
| [Flow CPU, CPRW](flow-cpu/SPE10-MOD01-01.json) | 14.570 | — | 820 | 1,998 | 4,051 |
| [Flow H100, cuSPARSE ILU0](flow-gpu/SPE10-MOD01-01.json) | 239.343 | — | 895 | 3,266 | 167,993 |
| [JutulDarcy CPU, CPRW](jutul-cpu/SPE10-MOD01-01.json) | — | 16.840 | 863 | 2,094 | 9,523 |
| [JutulDarcy H100, CPRW](jutul-gpu/SPE10-MOD01-01.json) | — | 29.057 | 863 | 2,118 | 9,838 |

For fresh processes, CPU Darcy took 1.45× and CPU Flow 4.75× as long as
GPU Darcy. For warm calls, CPU JutulDarcy took 6.21× and GPU JutulDarcy
10.71× as long. On this small case each reference ran faster on CPU.
The comparison includes differences in host processors, solver algorithms,
output retention, time stepping and convergence tests. These results
describe this deck and these builds. They do not establish performance on
larger grids or a ranking of GPU CPR implementations.

- **Hardware.** Each GPU was an H100 80 GB HBM3 with driver 620.70.10.
  The Darcy pair ran on the same Intel family 6 model 207 worker.
  Flow and JutulDarcy used AMD family 25 model 1 hosts. CPU solvers used
  one thread. Timings exclude image creation, provisioning and native builds.
- **Fresh process.** Darcy and Flow include launch, parsing, initialization,
  simulation and exit with disk output disabled. Darcy includes CUDA context
  creation and a GNU timeout wrapper. The separate CSV runs are excluded.
- **Warm call.** Both programs reread the deck and rebuild the simulation
  each time. The first run in each process is excluded. JutulDarcy keeps
  more state in memory. Its first script execution including Julia imports
  and compilation took 129.2 s on CPU and 323.9 s on GPU.
- **Flow 2026.10.** The official NVIDIA image rejected GPU CPR because it
  lacked a GPU AMG backend. A 100-day probe selected cuSPARSE ILU0 over
  OPM ILU0 and DILU. The [Flow procedure](../../bench/model1/flow.md)
  includes a separate CUPTI verification of the device kernels. Assembly
  runs on the host. The GPU setting required over 40 times the linear
  iterations of CPU CPRW.
- **JutulDarcy 0.4.2.** Both modes used GMRES with CPRW. The
  [Julia runner](../../bench/model1/jutul.md) verifies CUDA array storage
  and device execution for reservoir assembly and solves. Wells and the
  facility remain on the host. The original Julia metadata includes the
  top-level input hash only. Future runs also record the permeability hash.

## Why the pressure stage matters

The [Rust and CUDA solver](../../docs/blackoil-cuda.md) uses right-preconditioned
BiCGSTAB with a pressure correction followed by block DILU on the remaining
residual. A half-bandwidth of 20 selects seven levels of block reduction.
The pressure stage keeps all well edges. Coloring the physical grid for
the second stage reduces the color count from 20 to two. The full solve
applied 10,980 pressure V-cycles and rejected 17 timesteps.

The [controlled comparison](ablation/SPE10-MOD01-01.json) uses the same H100
and stopping criteria for the **first ten days only**. Each variant ran
once with verbose diagnostics. Counts include failed attempts. The standalone
DILU run repeatedly exhausted its 100-iteration linear limit, forcing much
shorter timesteps. The table measures the combined preconditioner and
coloring change. No full-schedule timing is inferred from this interval.

| GPU preconditioner | Accepted | Rejected | Linear failures | Linear iterations |
|---|---:|---:|---:|---:|
| CPR with block reduction | 18 | 15 | 0 | 303 |
| CPR with graph aggregation | 19 | 15 | 0 | 767 |
| Block DILU | 195 | 203 | 192 | 43,003 |

Forcing the wide-graph aggregation option on this narrow case took
31.15 s in a separate single no-output run over all 800 reports. It used
four levels, 58,998 linear iterations and 1,231 rejected steps. The largest
relative inventory error was 5.16e-6. This run measures solver behavior
only. It has no saved production history. Block reduction was much more
effective for this matrix.

## History agreement

Errors are Darcy H100 minus reference, with equal weight per report. Each
rate RMSE is divided by that reference's peak absolute rate. Total errors
are signed percentages at day 8,000. Pressures are absolute and the RMSE
is expressed in psi. The [85 comparisons](accuracy.csv) include signed
extremes, their dates and block probes where available.

| Reference | Oil rate RMSE | Gas rate RMSE | Oil total | Gas total | Field pressure RMSE | GI01 BHP RMSE |
|---|---:|---:|---:|---:|---:|---:|
| Darcy CPU | 0.0513% | 0.0520% | +0.0102% | −0.0014% | 0.163 | 0.368 |
| Flow CPU | 0.0631% | 0.1470% | −0.0291% | +0.0095% | 0.245 | 0.878 |
| Flow H100 | 0.0883% | 0.0896% | −0.0193% | +0.0027% | 0.252 | 0.628 |
| JutulDarcy CPU | 0.5470% | 0.5608% | −0.6286% | +0.0869% | 0.982 | 1.228 |
| JutulDarcy H100 | 0.5470% | 0.5607% | −0.6285% | +0.0868% | 0.982 | 1.228 |

Darcy H100 produced 42,289.94 STB and 1,731.355 Mscf and injected
1,968.8 Mscf. The largest gas rate deviation from Flow CPU was +9.07 scf/day
on day 1,850. Maximum injector pressure deviation was 9.71 psi. Gas production
first exceeded 0.0001 Mscf/day on day 540 for Darcy and Flow and day 550 for
JutulDarcy. Both JutulDarcy modes show a similar offset in cumulative oil.
The comparisons do not isolate its cause.

The maximum accepted local volume residual was 9.885e-5, the maximum field
component imbalance was 9.813e-8 and the largest final relative inventory
error was 3.01e-6. Both Flow comparisons passed the existing
[project checks](../../bench/blackoil/compare.py). The JutulDarcy comparisons
are reported separately without applying those thresholds.

## Reproduction

From the repository root, regenerate the tables and chart using only the
archived numerical outputs and Python 3.10 or newer.

```sh
python3 -m unittest discover -s bench/model1
python3 bench/model1/compare.py
python3 bench/model1/plot.py
```

To rerun on paid Modal workers, configure Modal authentication first.
The benchmark used Rust 1.88.0, CUDA 12.8.1 and
[solver revision 49caa9b](https://github.com/LukasMosser/darcy/commit/49caa9b828cca2fbd3dd5793fbaf23a71fe7c42c).

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/model1/darcy.py --repeat 3 --test
uv run --no-project --with modal==1.6.4 modal run bench/model1/darcy.py --ablation --seconds 95
uv run --no-project --with modal==1.6.4 modal run bench/model1/flow.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/jutul_modal.py --cases SPE10-MOD01-01
uv run --no-project --with modal==1.6.4 modal run bench/model1/darcy.py --regression
```

The test run passed seven CUDA integration tests. Compute Sanitizer
memcheck returned zero errors on 0.001-day Model 1 runs with both AMG
methods. The final command explicitly selects CPR-AMG on SPE1CASE1,
SPE1CASE2, SPE3CASE1, SPE3CASE2 and SPE9. All 680 reports passed the
comparison against the archived CPU Flow histories. SPE1 used reduction,
SPE3 and SPE9 used aggregation.

For a separate day-zero OPM Flow reference on Norne and the requirements
for running that deck in Darcy, see the
[industry benchmark guide](../../docs/industry-benchmarks.md).
