# Darcy

A fully implicit black-oil simulator in Rust. Darcy models oil, water and gas, including gas dissolving into oil and oil condensing from wet gas. The default build uses only the Rust standard library. Large pressure systems can use multithreaded algebraic multigrid. The optional CUDA backend runs three-phase black oil and has a specialized solver for large waterfloods.

**Preprint** · Lukas Mosser (2026). [Simulation of Multiphase Flow in Porous Media on a Single GPU](docs/paper/Darcy-ICML-preprint.pdf) (PDF) · [Download the LaTeX source and figures](docs/paper/Darcy-ICML-source.zip?raw=true)

On macOS, the experimental [Metal backend](docs/metal.md) runs the block sparse matrix products for METRIC history on the GPU and checks the linear residual in double precision on the CPU.

The general CPU solver runs 11 unmodified decks from [OPM/opm-tests](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586) covering SPE1, SPE3, SPE9 and SPE10 model 1. The CUDA solver also runs the full [SPE10 model 2 benchmark](results/spe10/README.md). The Cartesian solvers support a [documented subset of OPM Flow keywords](docs/keywords.md) in FIELD units. The METRIC corner-point solver runs [all 3,312 days of Norne ATW 2013](results/norne/full/README.md) with CPU or CUDA reservoir and well equations, Newton updates and seven passive water tracers.

The [METRIC dry-gas example](docs/corner-point.md#dry-gas-example) models a waterflood across a pinched layer with a pressure barrier. METRIC supports [group rate controls](docs/corner-point.md#norne-history), [native checkpoints](docs/restart.md) and [Eclipse UNRST exchange](docs/restart.md#eclipse-restart-exchange). The FIELD CPU path supports [Fetkovich and prescribed-flux aquifers](docs/aquifers.md). See the [benchmark scorecard](results/scorecard.md), [Egg waterflood](results/egg/README.md) and [SPE10-derived sectors](results/scale/README.md) for case-specific accuracy, memory and speed.

The [regression audit](docs/regressions.md) links recorded failures to tests. See the [Upper Ness rate correction](results/scale/startup/README.md), [Norne pressure and tracer study](results/norne/crossflow/README.md) and [bidirectional Flow restart checks](results/norne/restart/README.md).

Compare Darcy with OPM Flow and JutulDarcy on [GPU](#gpu-comparisons) and [CPU](#general-cpu-solver-performance). See [development, CI and releases](CONTRIBUTING.md) for local checks, supported packages and release verification.

## Run a case

With stable Rust and Cargo installed, try the included three-cell injection test.

```sh
cargo build --release --locked
target/release/darcy tests/small.DATA
```

Fetch the benchmark inputs with Python 3.10 or newer. The downloader checks the Git blob ID of each deck and include file.

```sh
python3 bench/fetch.py
target/release/darcy .data/spe1/SPE1CASE2.DATA --output spe1.csv
target/release/darcy .data/spe3/SPE3CASE1.DATA --blocks 1,304 --output spe3.csv
target/release/darcy .data/spe9/SPE9.DATA --no-output
target/release/darcy .data/spe10/SPE10-MOD01-01.DATA --output spe10.csv
```

Input decks can open local files through `INCLUDE`. Use trusted inputs. CSV goes to stdout by default. A JSON summary on stderr reports work counts, convergence, conservation and time. The [numerical method](docs/numerics.md) explains the residuals, units and limitations.

| Option | Effect |
|---|---|
| `--output FILE` | Write one CSV row per report interval |
| `--no-output` | Suppress CSV for timing |
| `--blocks 1,300` | Override SUMMARY probes with one-based global cell indices |
| `--max-dt DAYS` | Cap the internal timestep, subject to the deck maximum |
| `--cnv X` | Bound local volume residual per pore volume, default 1e-4 |
| `--balance X` | Bound field component imbalance, default 1e-7 |
| `--linear-tol X` | Set the relative linear residual tolerance, default 0.01 |
| `--verbose` | Print convergence and accepted step diagnostics |

## Norne corner-point simulation

`darcy-history` advances 44,431 active cells from 6 November 1997 through 1 December 2006. The full schedule includes 247 reports, 36 wells, shut-ins, workovers, tracer pulses and changes between gas and water injection. The default stops at the first report. Use `--all --reports-only` for all schedule dates and `--max-dt 3 --newton-only` for the coarser timing experiment. The default adaptive controller instead limits the timestep to six hours while tracking the seawater plume.

```sh
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo run --release --locked --bin darcy-history -- .data/norne/NORNE_ATW2013.DATA --intervals 40
# GPU with independent adaptive steps for the entire history
cargo run --release --locked --features cuda --bin darcy-history -- .data/norne/NORNE_ATW2013.DATA --all --reports-only --gpu
# Target the 58 Flow endpoints and export final cell concentrations
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 40 --gpu --endpoints results/norne/winter/steps.txt --cells .data/day-502.csv
```

For the current [Norne comparison](results/norne/crossflow/README.md), add `--flow-tracers --event-steps --max-dt 3` to an independent run. This applies scheduled tracer concentrations to gross inflows and refines injector stops. The solver tracks unproduced tracer returns separately. The default retains conservative well mixing. Use `--completion-history` to inspect pressures at matching perforations.

In the [earlier full-history comparison](results/norne/full/README.md), the adaptive H100 process took **161.35 s**. A three-day cap with Newton-only feedback took a median **27.62 s**. Over the same dates, Flow took 434.48 s on CPU and 507.45 s with GPU DILU. The fast run's cumulative oil, water and gas production differed from CPU Flow by +0.18%, −0.39% and +0.16%. Tracer production and shut-in pressure are more sensitive to timestep choice. See the [pressure study](results/norne/pressure/README.md) before comparing them.

In the [day-502 benchmark](results/norne/winter/README.md), independent adaptive stepping took **11.70 s on H100**. Median simulation times were 72.43 s for CPU Flow, 71.36 s for GPU Flow and 91.02 s for JutulDarcy CUDA on their own timesteps. The Julia run exported no tracer results. Against a separate quarter-day Flow reference, cumulative SEA production differed by **−0.043%** and final pressure RMSE was **0.036 bar**. Use `--field-tracer --tracer-max-dt 0.5` for the previous controller.

See the [supported controls and CUDA modes](docs/corner-point.md#norne-history) and earlier studies through [day 360](results/norne/reopen/README.md), [day 341](results/norne/sea/README.md), [day 252](results/norne/events/README.md), [day 143](results/norne/extended/README.md) and [day eight](results/norne/history/README.md).

### Inspect the initial state

`darcy-init` builds the faulted grid, computes transmissibilities and initializes oil, water, free gas, dissolved gas and vaporized oil. It stops at day zero. Run the included six-cell model or fetch the [pinned Norne deck](results/norne/README.md).

```sh
cargo build --release --locked --bin darcy-init
target/release/darcy-init tests/corner.DATA
python3 bench/norne/fetch.py
target/release/darcy-init .data/norne/NORNE_ATW2013.DATA
python3 bench/norne/check.py
```

All 44,431 active cells and 132,151 positive connection pairs matched OPM Flow 2024.10. At single-precision restart resolution, pressure, gas and water saturation, Rs and Rv matched in every cell. See the [method, output fields and limits](docs/corner-point.md) and the [initial state map and measurements](results/norne/README.md).

## Three-phase black oil on NVIDIA GPUs

The [CUDA black-oil solver](docs/blackoil-cuda.md) models free gas, dissolved gas and vaporized oil. It runs phase switching, wells, Jacobian assembly and the coupled linear solve on the GPU. The [five-case benchmark](results/blackoil/README.md) compares complete SPE1, SPE3 and SPE9 histories with both CPU and GPU runs of OPM Flow and JutulDarcy.

```sh
python3 bench/fetch.py
cargo build --release --locked --features cuda --bin darcy-cuda
target/release/darcy-cuda .data/spe1/SPE1CASE1.DATA > spe1-gpu.csv
target/release/darcy-cuda .data/spe3/SPE3CASE1.DATA > spe3-gpu.csv
target/release/darcy-cuda .data/spe9/SPE9.DATA > spe9-gpu.csv
target/release/darcy-cuda .data/spe10/SPE10-MOD01-01.DATA --preconditioner cpr-amg > model1.csv
```

The general CPU and GPU solvers share the options above. Use `--repeat N` to rerun the entire simulation in one process and keep the last CSV.

## SPE10 model 1 with GPU CPR-AMG

The [Model 1 benchmark](results/model1/README.md) covers 8,000 days of gas displacement on 2,000 active cells. Darcy took a median **3.07 seconds** per H100 process. Final oil and gas production differed by −0.029% and +0.0095% from CPU Flow 2026.10. The comparison includes GPU and CPU runs of Flow and JutulDarcy, a CPU Darcy baseline, and errors over all 800 reports.

The [three-phase pressure solver](docs/blackoil-cuda.md#choosing-the-gpu-preconditioner) supports block reduction on narrow matrices and aggregation AMG on wider graphs. The [industry benchmark guide](docs/industry-benchmarks.md) covers field-scale cases and the full Norne schedule.

## SPE10 model 2 on NVIDIA GPUs

The 60 × 220 × 85 benchmark has 1,094,421 active cells. The full 2,000-day schedule took a median **24.60 seconds on B200** and **35.56 seconds on H100**. Final oil production differed by 0.0094% from 16-rank OPM Flow with a five-day timestep cap. Gas saturation stays zero in this deck. The `darcy-cuda` binary solves the two mobile phases with a coupled Newton method, GPU pressure multigrid and cuBLAS. It checks the supported physics and controls before running.

With an NVIDIA GPU and CUDA Toolkit 12.8 on Linux, run

```sh
python3 bench/spe10/fetch.py
cargo build --locked --release --features cuda --bin darcy-cuda
target/release/darcy-cuda .data/spe10/SPE10-MOD02-01.DATA > model2.csv
```

Set `CUDA_HOME` for a nonstandard toolkit path. `CUDA_ARCH` defaults to `native`. Use `sm_90` for cross-compilation to H100. An optional end day and `--verbose` follow the deck name. See the [full timings and accuracy comparison](results/spe10/README.md) and [CUDA method](docs/cuda.md).

For the general CPU solver, set `DARCY_AMG_THREADS=4` to enable a threaded algebraic multigrid pressure stage when the block half-bandwidth exceeds 48. [The CPU pressure benchmark](results/spe10/amg.md) includes the serial and four-thread measurements.

## GPU comparisons

These are archived measurements. The linked reports identify the solver revisions, hardware, tolerances and trial counts. Run `python3 bench/scorecard.py` to check the [benchmark scorecard](results/scorecard.md) offline.

### SPE decks on NVIDIA H100

On **SPE9**, Darcy took **0.786 s** per fresh process against **9.416 s** for OPM Flow GPU. After warm-up, Darcy took **0.438 s** per call against **10.058 s** for JutulDarcy CUDA. On the smaller SPE1 and SPE3 decks, all three simulators ran faster on CPU.

Times are medians of three full runs in seconds. **Fresh** measures launch through exit. **Warm** skips the first run and Julia compilation, then rereads the deck and rebuilds the model on every call. Each ratio divides the reference time by the matching Darcy time using unrounded medians.

| FIELD deck | Darcy fresh | Flow fresh | Flow / Darcy | Darcy warm | JutulDarcy warm | JutulDarcy / Darcy |
|---|---:|---:|---:|---:|---:|---:|
| SPE1CASE1 | 0.562 | 2.727 | 4.85× | 0.198 | 6.232 | 31.52× |
| SPE1CASE2 | 0.569 | 2.877 | 5.06× | 0.240 | 7.666 | 31.99× |
| SPE3CASE1 | 0.505 | 3.225 | 6.38× | 0.163 | 3.390 | 20.74× |
| SPE3CASE2 | 0.492 | 3.184 | 6.47× | 0.158 | 3.762 | 23.88× |
| SPE9 | 0.786 | 9.416 | 11.98× | 0.438 | 10.058 | 22.98× |
| SPE10-MOD01-01 | 3.065 | 239.343 | 78.08× | 2.714 | 29.057 | 10.71× |

The solvers ran on separate workers and chose their own timesteps. OPM Flow 2026.10 assembled on CPU and accelerated the linear solve with DILU on [SPE1, SPE3 and SPE9](results/blackoil/README.md). On [SPE10 model 1](results/model1/README.md), Flow's build lacked GPU AMG and used cuSPARSE ILU0, while Darcy used CPR-AMG. JutulDarcy 0.4.2 ran reservoir assembly and solves on GPU, kept wells on CPU and retained more output.

Across these six decks, Darcy's [final cumulative oil](results/scorecard.md#three-phase-h100-runs) differed from Flow GPU by at most **0.059%**. Differences from JutulDarcy CUDA reached **10.93%** on SPE1CASE1 and **9.52%** on SPE9. The models differ in gas redissolution and grid geometry, respectively.

### Norne on NVIDIA H100

These METRIC runs use each solver's **internal simulation time in seconds** with independent timesteps. The timers cover different work, and solver revisions vary across studies. Each row links to the work counts and accuracy checks.

| History through day | Darcy CUDA, adaptive | OPM Flow GPU | JutulDarcy CUDA |
|---|---:|---:|---:|
| [252](results/norne/events/README.md) | 0.830 | 28.15 | 33.786 and 33.390 |
| [341](results/norne/sea/README.md) | 1.217 | 43.27 | 49.503 |
| [360](results/norne/reopen/README.md) | 3.936 | 71.00 | 53.296 |
| [502](results/norne/winter/README.md) | 11.700 | 71.36 | 91.022 |
| [3,312 (full history)](results/norne/full/README.md) | 160.659 | 504.69 | — |

Through day 502, times are medians of three trials except for the two JutulDarcy calls shown at day 252. The third call timed out. JutulDarcy's GPU runs omitted tracer results.

The full-history row uses single runs. JutulDarcy completed the full history only on CPU (918.778 s). With a three-day cap and Newton-only feedback, Darcy's median over three runs was 26.876 s. Timestep choice affects tracer production and [shut-in pressures](results/norne/pressure/README.md).

### Cases with CPU references only

| FIELD case | Darcy H100 (s) | OPM Flow CPU (s) | JutulDarcy CPU (s) |
|---|---:|---:|---:|
| [SPE10 model 2](results/spe10/README.md) | 35.557 | 809.615 | 1,143.583 |
| [Tarbert sector](results/scale/startup/README.md) | 0.596 | 20.102 | — |
| [Upper Ness sector](results/scale/startup/README.md) | 0.632 | 23.130 | — |

These are fresh process times, with three-trial medians except for the model 2 CPU references. On model 2, Darcy and 16-rank Flow used a five-day cap. Adaptive Flow took 369.169 s. The 16-thread JutulDarcy run included compilation. The eight-day sectors have no JutulDarcy measurements.

## General CPU solver performance

All 11 cases completed, totaling 1,776 report dates per simulator. Selected median elapsed times in seconds follow. Use the two Darcy columns to compare on the same hardware.

| Deck | Darcy on Linux | Flow 2024.10 | Ratio | Darcy on Mac | JutulDarcy 0.3.10 warm | Ratio |
|---|---:|---:|---:|---:|---:|---:|
| SPE1CASE2 | 0.126 | 1.362 | 10.82× | 0.133 | 1.211 | 9.14× |
| SPE3CASE1 | 0.124 | 1.293 | 10.41× | 0.125 | 1.191 | 9.53× |
| SPE9 | 2.672 | 11.363 | 4.25× | 2.717 | 15.115 | 5.56× |
| SPE10-MOD01-01 | 4.189 | 18.293 | 4.37× | 4.496 | 27.112 | 6.03× |

Each Linux pair ran three alternating single-thread trials on one AMD x86-64 Modal worker with file output disabled. SPE3 and SPE9 ran on Zen 4 after a well-pressure fix. The other eight ran on Zen 3. Mac timings use five runs per simulator on one shared Apple M1 Pro. Darcy includes process startup. JutulDarcy uses warm Julia calls and retains more in-memory output. Each solver has its own convergence tests and adaptive timesteps. See [all timing, memory and iteration measurements](results/timings.md).

Darcy had lower median elapsed time on this suite. It often used more iterations. For example, SPE9 took 330 Newton updates and 1,247 linear iterations in Darcy versus 231 and 389 in Flow. The largest test had 9,000 active cells. These results do not establish performance on field-scale models, GPUs or distributed hardware.

## Accuracy

The [Volve METRIC replay](results/volve/README.md) follows CPU and Apple Metal
through 20 matched Flow timesteps. The [oil entry study](results/volve/oil-entry.md)
documents the remaining water saturation discrepancy, a two-cell gravity test
and the limitations of an experimental Newton predictor.

[Report-date comparisons](results/accuracy.md) and [per-series errors](results/accuracy.csv) cover rates, totals, pressures and saturation probes. The largest oil and gas production rate RMSEs across reporting decks were **0.102% and 0.228%** of each deck's respective Flow peak. Water injection reached 0.893% on SPE9. Absolute final oil and gas production total errors were below 0.074% wherever Flow reported those totals. The largest relative component inventory error in Darcy was 2.75e-6. Individual pressure differences can be larger than the mean errors suggest. The peak well pressure difference was 120 psi on SPE1CASE2_ACTNUM and 48 psi on SPE9.

Three comparisons need particular care.

- JutulDarcy's reader skips `DRSDT`, so SPE1CASE1 allows gas redissolution there. Darcy and Flow enforce the zero limit.
- SPE9 has stepped columns. Flow and Darcy connect overlapping cell faces across different layers. JutulDarcy interpolates the surface at grid nodes. Its gas production curve differs from Darcy by 24.8% of peak in RMSE.
- SPE3 has different initialization and idle well pressure conventions in JutulDarcy. The accuracy report separates flowing and idle intervals.

The stored Linux and Mac Darcy histories match on all shared CSV values. The Mac run requests two extra SPE10 probes for the Julia comparison.

## Verify and reproduce

```sh
cargo test
cargo clippy --all-targets -- -D warnings
python3 -m unittest discover -s tests
python3 -m unittest discover -s bench/flow
python3 bench/fetch.py
cargo test -- --include-ignored
python3 bench/check.py
```

The last command builds a release binary, runs all 11 decks and checks the complete timelines against the saved Flow summaries. The regression limits in [check.py](bench/check.py) are project-specific checks, chosen after inspecting this suite. They are not independent industry acceptance criteria.

To repeat the measurements, use [the Linux Flow and Rust runner](bench/flow/README.md) and [the Julia environment](bench/JUTUL.md). Run the commands below on the Julia host to time Rust, then regenerate the two reports once the result directories are populated.

```sh
python3 bench/local.py
python3 bench/compare.py
python3 bench/timings.py
```

Benchmark inputs remain under their upstream licenses. The repository stores numerical outputs and fetches the original decks separately. Source code is licensed under [Apache 2.0](LICENSE).
