# Three-phase black oil on the H100

**SPE9 was the crossover in this suite.** On its 9,000 cells, the GPU cut Darcy's median process time from 3.635 s to 0.786 s. Flow took 9.416 s with GPU DILU. With the runtimes already initialized, Darcy took 0.438 s and JutulDarcy took 10.058 s on GPU. All three implementations were faster on CPU for the smaller SPE1 and SPE3 cases. Different grid and fluid interpretations affect the JutulDarcy comparison, particularly on SPE1CASE1 and SPE9.

The measured [solver revision](https://github.com/LukasMosser/darcy/commit/ed8044dd909c2ae7beca57af8065d7758bce872e) of the [CUDA implementation](../../docs/blackoil-cuda.md) includes the fully coupled pressure, saturation and hydrocarbon phase change equations. We ran the original [OPM decks](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586) for the full schedule. Each configuration produced 680 report dates across five decks.

![Gas production, injection and three block probes over the full schedules](gas.svg)

## Timing

The tables separate fresh processes and warm calls. All times are medians of three trials in seconds, including deck reading, initialization and the entire schedule. No timings include worker provisioning, input transfer or image builds. [Trial metadata and counters](timings.csv) link the measurements to host CPU family, device and number of reports. Individual timings are in the JSON files beside each history.

### Fresh process, launch through exit

These are single-process, single-host-thread runs without output files. They include runtime initialization and any device tuning. Darcy and Flow used separate Modal H100 workers. Both reported Intel family 6 model 143, NVIDIA H100 80 GB HBM3 and driver 620.70.10. The last column divides Flow GPU time by Darcy GPU time.

| Deck | Cells | Days | Darcy CPU | Darcy GPU | Flow CPU | Flow GPU | Flow GPU / Darcy GPU |
|---|---:|---:|---:|---:|---:|---:|---:|
| SPE1CASE1 | 300 | 3,650 | 0.102 | 0.562 | 1.090 | 2.727 | 4.85× |
| SPE1CASE2 | 300 | 3,650 | 0.116 | 0.569 | 1.088 | 2.877 | 5.06× |
| SPE3CASE1 | 324 | 5,475 | 0.138 | 0.505 | 1.264 | 3.225 | 6.38× |
| SPE3CASE2 | 324 | 5,475 | 0.136 | 0.492 | 1.237 | 3.184 | 6.47× |
| SPE9 | 9,000 | 900 | 3.635 | 0.786 | 9.838 | 9.416 | 11.98× |

- **Darcy** used the same Rust 1.88 release build for [CPU](darcy-cpu/) and [CUDA 12.8.1](darcy-gpu/). The CPU uses block ILU with a banded pressure correction on narrow grids. The GPU uses graph-colored block DILU and BiCGSTAB. Both modes have a relative linear tolerance of 0.01. Gas phase switching, well elimination, Jacobian assembly and the linear solve execute on the device in CUDA mode.
- **OPM Flow 2026.10** used the same NVIDIA image and DILU settings for [CPU](flow-cpu/) and [GPU](flow-gpu/). Assembly runs on the host. Device traces verified the GPU triangular solves independently of the timing trials. The [Flow runner notes](../../bench/blackoil/flow.md) include kernel counts and options. The CPU result is specific to DILU. Other preconditioners, including the default CPRW, can give different performance.

### Warm calls in a running process

The first complete run per case was excluded. Each subsequent call reread the deck and built a new simulation. Darcy suppressed CSV output. JutulDarcy kept additional states in memory for the history export. Its timers exclude package loading and first-call compilation, and include GPU synchronization. The Julia [CPU](jutul-cpu/) and [GPU](jutul-gpu/) processes ran on different hosts. The JSON logs record each host. Short cases showed considerable timing variability, so these medians describe this sample only.

| Deck | Darcy CPU | Darcy GPU | Jutul CPU | Jutul GPU | Jutul GPU range |
|---|---:|---:|---:|---:|---:|
| SPE1CASE1 | 0.097 | 0.198 | 1.287 | 6.232 | 3.94–21.88 |
| SPE1CASE2 | 0.115 | 0.240 | 1.174 | 7.666 | 4.56–20.86 |
| SPE3CASE1 | 0.134 | 0.163 | 1.210 | 3.390 | 3.15–3.75 |
| SPE3CASE2 | 0.133 | 0.158 | 1.180 | 3.762 | 3.52–11.71 |
| SPE9 | 3.634 | 0.438 | 11.486 | 10.058 | 9.46–10.41 |

**JutulDarcy 0.4.2** used one Julia thread and one BLAS thread. The [Julia driver](../../bench/blackoil/jutul.jl) checks for the CUDA extension, the reservoir's `SolveFullyOnDevice` execution policy and a CUDA-resident linear residual. The `:ka_cuda` mode uses GPU reservoir properties, equation assembly and CPRW-preconditioned GMRES. Wells and facility controls stay on the host. See the [run configuration and reader caveats](../../bench/blackoil/jutul.md).

The implementations use different stopping criteria, adaptive timesteps and linear solvers. Faster elapsed time can come with more linear iterations and higher host memory use. For example, Darcy GPU needed 12,369 linear iterations on SPE1CASE2 versus 589 on Darcy CPU. In [timings.csv](timings.csv), Darcy and Flow counters are medians of process trials, while Jutul counters are for the last warm run. The reported RSS is host-process memory from Linux wait4 or Julia's Sys.maxrss. It can include inherited pages and compilation. GPU memory usage was not measured.

## Accuracy

Each report date has equal weight. Rate RMSE is divided by the reference's maximum absolute rate. Total errors are signed, with Darcy GPU minus reference divided by the absolute final reference total. A dash denotes an unavailable reference total. [All per-series errors](accuracy.csv) include pressures, rates, totals, saturations and solution ratios, including idle wells. When a reference is effectively zero, use absolute differences instead of ratios.

### Against Flow GPU

| Deck | Oil rate RMSE | Gas rate RMSE | Final oil | Final gas | Largest well pressure difference |
|---|---:|---:|---:|---:|---:|
| SPE1CASE1 | 0.0026% | 0.0039% | −0.0010% | +0.0002% | 8.9 psi |
| SPE1CASE2 | 0.0792% | 0.1529% | +0.0588% | −0.0254% | 94.0 psi |
| SPE3CASE1 | 0.0287% | <0.0001% | +0.0038% | — | 5.8 psi |
| SPE3CASE2 | 0.0279% | <0.0001% | +0.0001% | — | 5.9 psi |
| SPE9 | 0.0137% | 0.0195% | −0.0166% | +0.0158% | 47.8 psi |

Both Flow comparisons passed the project's [regression limits](../../bench/blackoil/compare.py). These limits were set using this family of decks. They do not establish accuracy on unseen models.

- **SPE1** tests the distinction between dissolved and mobile gas. With `DRSDT 0`, the solution gas ratio in block 1 stayed at 1.27 Mscf/STB. Unrestricted dissolution raised it to 2.495 Mscf/STB in case 2. The largest difference from Flow GPU in sampled gas saturation was 0.0137 in block 1 on day 31 of case 2. The injector pressure differed by 94 psi on the same day.
- **SPE3** prescribes gas rates. The near-exact rate match alone says little about the wet-gas properties. In case 1, oil condensed in block 304, reached saturation 0.27688 and disappeared by the final report. The corresponding oil saturation RMSE against Flow GPU was 0.000549. The solution gas ratio RMSE there was 0.0000198 Mscf/STB.
- **SPE9** changes producer limits on days 300 and 360. The largest water injection difference from Flow GPU was 46.82 STB/day on day 10. Injection RMSE was 6.51 STB/day or 0.896% of peak. At day 310, producer 26 measured 2,816.31 psia in Darcy GPU and 2,817.44 psia in Flow GPU.

### Against JutulDarcy GPU

| Deck | Oil rate RMSE | Gas rate RMSE | Final oil | Final gas |
|---|---:|---:|---:|---:|
| SPE1CASE1 | 12.0731% | 23.4414% | −10.9290% | +3.5418% |
| SPE1CASE2 | 0.7969% | 1.9190% | +0.3239% | +0.0248% |
| SPE3CASE1 | 0.6273% | <0.0001% | −1.0606% | <0.0001% |
| SPE3CASE2 | 0.6489% | <0.0001% | −1.0373% | <0.0001% |
| SPE9 | 9.4411% | 24.8610% | +9.5242% | +0.1176% |

The SPE1 decks differ in their gas redissolution limit. GeoEnergyIO skips `DRSDT`, so JutulDarcy's case 1 permits redissolution. In SPE9, GeoEnergyIO interpolates layer depths at grid nodes. Flow and Darcy connect stepped Cartesian columns using face overlaps. This changes the grid and its flow paths. The SPE9 final gas totals differ by just 0.118%, yet gas rate RMSE reaches 24.86% of peak and final oil differs by 9.52%. The JutulDarcy data are useful diagnostics, with no assertion of matching physical setups in those cases. SPE3 also differs during initialization and idle well intervals. The CSV separates active and idle well pressure RMSE.

### Against Darcy CPU

Across all five cases, sampled gas saturation differed by at most 0.000056, solution gas ratio by 0.000146 Mscf/STB, vaporized oil ratio by 0.0000035 STB/Mscf and well pressure by 0.305 psi. The worst relative final component inventory error in Darcy GPU was 1.82e−6 or less. The largest accepted cell and field volume residuals were below 1e−4 and 1e−7 respectively. These checks measure numerical consistency separately from agreement with another simulator.

## Reproduce

The checked-in data are sufficient for offline verification with Python 3.10 or newer. The optional final command writes one signed difference per series per report.

```sh
python3 -m unittest discover -s bench/blackoil
python3 bench/blackoil/compare.py
python3 bench/blackoil/timings.py
python3 bench/blackoil/plot.py
python3 bench/blackoil/compare.py --daily /tmp/darcy-deltas.csv
```

For new measurements, authenticate the Modal CLI, then run the following from the repository root. These commands launch paid workers and replace the corresponding raw histories. Rerun the offline commands afterwards. The first Julia image build can take several minutes.

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/darcy.py --test
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/flow.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/jutul_modal.py
```

The [Darcy runner](../../bench/blackoil/darcy.py) checks the pinned input blobs before upload. It records a SHA-256 over the sorted source paths, each followed by a NUL and its file bytes. The device tests include a synthetic gas front with a rate change and a rejected-step restart under a dissolution limit. CUDA memcheck found no errors on one-day runs of the three-cell and 9,000-cell models. The benchmark trials run without instrumentation.

The three-phase solver also completed smoke runs of the ACTNUM, FAMII, NOWELLS, OILGAS and SLGOF variants of SPE1CASE2. The original DILU-only run of SPE10 model 1 was stopped after several minutes. The later [GPU CPR-AMG benchmark](../model1/README.md) completed all 800 reports. The [SPE10 model 2 results](../spe10/README.md) use a dedicated waterflood method.
