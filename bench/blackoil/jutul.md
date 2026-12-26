# Black-oil reference runs with JutulDarcy

The [runner](jutul_modal.py) uses JutulDarcy 0.4.2, Jutul 0.5.13,
GeoEnergyIO 1.2.4 and Julia 1.11.6 for both configurations. It creates
a separate Julia project in the worker image. The earlier single-thread
benchmarks in `results/jutul` used JutulDarcy 0.3.10.
Each metadata file includes SHA-256 digests of the input deck and the
resolved Julia manifest. The recorded workers used an identical manifest.

From the repository root with an authenticated Modal account, run

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/jutul_modal.py
```

This starts paid workers for SPE1CASE1, SPE1CASE2, SPE3CASE1, SPE3CASE2
and SPE9. Use `--cases SPE1CASE2,SPE9` for a subset and `--device gpu` or
`--device cpu` for one configuration. Each deck and configuration starts
a fresh Julia process in a separate container. The benchmark requests
four CPU cores and 16 GiB per container. Julia, OpenMP and BLAS each use
one host thread. The GPU configuration requests an NVIDIA H100 with
[automatic H200 upgrades disabled](https://modal.com/docs/guide/gpu#automatic-upgrades-to-h200s).
The worker time limits are 450 seconds on GPU and 310 seconds on CPU.

## Execution and verification

Both configurations use GMRES with JutulDarcy's CPRW preconditioner.
The pressure solver and full-system smoother follow the package defaults
for each backend. The workers are separate hosts. See the `hardware`
record for each CPU family, CPU model and actual accelerator.

- The CPU configuration uses the regular single-process `:default` mode.
- The GPU configuration uses the [documented `:ka_cuda` mode](https://sintefmath.github.io/JutulDarcy.jl/stable/man/advanced/gpu)
  with CUDA.jl 6.6.0 and CUDA 12.8. The [driver](jutul.jl) checks the
  CUDA extension, device availability, reservoir execution policy
  (`SolveFullyOnDevice`) and CUDA storage for the linear residual after
  every simulation. Reservoir properties, equation assembly and linear
  solves run on GPU. [JutulDarcy's default policy](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.4.2/src/utils.jl#L1460-L1487)
  evaluates wells and facility controls on the host. Each JSON file records
  the solver configuration and the GPU checks under `proof`.

## Timings and histories

Each `CASE.json` records the following measurements in seconds.

- `cold_script_s` spans Julia imports, compilation, setup and one simulation.
  It uses precompiled packages and excludes starting Julia, installing
  dependencies, retrieving inputs and exporting results.
- `first_call_s` times the first simulation call after imports.
- `warm_s` and `median_warm_s` describe three further complete calls,
  including deck parsing, model setup, solving, in-memory histories and
  summary generation. Explicit garbage collection before each warm run
  falls outside the timer. Each GPU call synchronizes before and after.
- `solver_s` and `median_solver_s` use Jutul's internal report timings for
  the same three simulations. The medians are computed independently.
- `wall_s` includes Julia startup, the cold call, all three warm calls
  and CSV export. `peak_rss_bytes` measures the Julia host process.
  It excludes device memory.

Repeated GPU times vary considerably on these small grids. For example,
the three [SPE1CASE1 calls](../../results/blackoil/jutul-gpu/SPE1CASE1.json)
took 21.88, 3.94 and 6.23 seconds. The published medians retain all
three measurements. The two early H200 test runs were repeated on H100
and only the H100 results are included.

The counters and CSV histories come from the last warm simulation.
Field totals integrate all accepted steps. CSV rows sample the original
report dates in elapsed days. Pressure is in psia. Oil and water volumes
are STB and gas volumes Mscf. Rates are per day. Block numbers are one-based
global grid indices. Dissolved gas ratios are Mscf/STB and vaporized oil
ratios are STB/Mscf. Files are written to
[CPU results](../../results/blackoil/jutul-cpu/) and
[GPU results](../../results/blackoil/jutul-gpu/).

## Deck interpretation

[GeoEnergyIO skips DRSDT](https://github.com/sintefmath/GeoEnergyIO.jl/blob/v1.2.4/src/InputParser/InputParser.jl#L48).
The SPE1CASE1 result is a diagnostic for gas redissolution and should be
excluded from comparisons requiring the same physics as OPM Flow.
For both SPE3 decks, JutulDarcy reports a negative initial oil saturation
in 243 cells and normalizes the phase saturations before simulation.
JutulDarcy 0.4.2 [reads initial TUNING settings](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.4.2/src/utils.jl#L1699-L1748)
for time-step control and convergence. The runner leaves these settings and
the original input files unchanged.

The [GeoEnergyIO grid builder](https://github.com/sintefmath/GeoEnergyIO.jl/blob/v1.2.4/src/CornerPointGrid/interface.jl#L168-L200)
interpolates SPE9 TOPS depths at grid nodes. [OPM Flow's grid builder](https://github.com/OPM/opm-common/blob/release/2024.10/final/opm/input/eclipse/EclipseState/Grid/EclipseGrid.cpp#L1014-L1056)
assigns a constant top depth within each Cartesian cell. The resulting
differences in which cells connect affect the production histories on SPE9.
