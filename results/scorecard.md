# Archived solver comparisons

Darcy led OPM Flow on process time and host memory in the paired Linux SPE runs. Host memory measures median peak resident set size (RSS). GPU memory was sampled for the full Norne case. Models and solver tolerances differ and some pressure errors remain large, so leadership across all metrics is unproven.

## Norne through day 3,312

[All 247 report dates](norne/full/README.md) use independent timesteps. Oil, water and gas are signed differences in cumulative production relative to CPU Flow. The GPU figures sample total device memory every 50 ms, including a common 470.19 MiB baseline.

| Solver | Simulation s | Process s | Host MiB | GPU MiB | Oil | Water | Gas |
|---|---:|---:|---:|---:|---:|---:|---:|
| Darcy H100, three-day cap | 26.88 | 27.62 | 315.76 | 1,113.75 | +0.182% | -0.393% | +0.162% |
| Darcy H100, adaptive | 160.66 | 161.35 | 315.61 | 1,113.75 | +0.223% | -0.485% | +0.168% |
| Flow CPU 2024.10 | 428.86 | 434.48 | 760.01 | — | — | — | — |
| Flow H100 2026.10 | 504.69 | 507.45 | 1,873.97 | 1,137.75 | +0.033% | +0.134% | +0.076% |
| JutulDarcy CPU 0.3.10 | 918.78 | — | 4,429.63 | — | -0.884% | +4.105% | -0.781% |

The three-day cap uses the median of three fresh processes. Each other row uses one run. The Julia measurement excludes compilation warm-up and uses 14 fewer cells. Output volume, controller settings, CPU hosts and physics vary. Flow GPU agrees more closely with CPU Flow on all three production totals. The [shut-in analysis](norne/pressure/README.md) separates changes of control from timestep effects.

Additional checks cover the [Egg waterflood](egg/README.md), [two SPE10-derived sectors](scale/README.md) and [water aquifers](aquifers/README.md). Both sector GPU runs used more host memory than single-threaded Flow. Upper Ness initially missed the independent oil-rate screen. The [startup correction](scale/startup/README.md) passed it on CPU and H100.

## Paired CPU runs

Across [11 Linux decks](timings.md) and 1,776 report dates, Darcy had lower median process time on **11/11** (Flow/Darcy 4.25–36.46×) and lower peak host RSS on **11/11** (10.6–47.1×). Darcy used more linear iterations on 8/11. Each pair ran on the same worker with one thread, three fresh processes per solver and output disabled.

The largest absolute [final oil or gas total error](accuracy.md) against Flow was 0.0726% where reported and nonzero. Peak well pressure error reached 119.58 psi on SPE1CASE2_ACTNUM. The macOS trials paired fresh Darcy processes with warm JutulDarcy calls, so they are excluded from the rankings. Their largest final oil difference was 10.95%.

## Three-phase H100 runs

Pairs show Darcy first. Process and peak host RSS compare fresh H100 processes against OPM Flow GPU. Warm times compare H100 calls against JutulDarcy CUDA. Final oil shows Darcy’s signed difference from Flow GPU and JutulDarcy CUDA, respectively.

| Deck | Process s | Host MiB | Warm s | Darcy CPU process s | Final oil |
|---|---:|---:|---:|---:|---:|
| SPE1CASE1 | 0.562 / 2.727 | 1124 / 1464 | 0.198 / 6.232 | 0.102 | -0.0010% / -10.9290% |
| SPE1CASE2 | 0.569 / 2.877 | 1124 / 1463 | 0.240 / 7.666 | 0.116 | +0.0588% / +0.3239% |
| SPE3CASE1 | 0.505 / 3.225 | 1124 / 1464 | 0.163 / 3.390 | 0.138 | +0.0038% / -1.0606% |
| SPE3CASE2 | 0.492 / 3.184 | 1124 / 1464 | 0.158 / 3.762 | 0.136 | +0.0001% / -1.0373% |
| SPE9 | 0.786 / 9.416 | 1130 / 1514 | 0.438 / 10.058 | 3.635 | -0.0166% / +9.5242% |
| SPE10-MOD01-01 | 3.065 / 239.343 | 1126 / 1508 | 2.714 / 29.057 | 4.439 | -0.0193% / -0.6285% |

Darcy CPU beat Darcy GPU on the four small SPE1 and SPE3 decks. The [five SPE cases](blackoil/README.md) used separate workers. [Model 1](model1/README.md) also differed in host CPU and Flow preconditioner. Times and memory use three trials. Julia retains more state and has model differences in redissolution, initialization and SPE9 geometry. Julia comparisons are diagnostic.

## SPE10 Model 2

[1,094,421 active cells](spe10/README.md), 2,000 days and 33 reports. Darcy used a two-mobile-phase specialization. Errors use 16-rank Flow with a five-day cap (809.62 s). Adaptive Flow took 369.17 s and 16-thread JutulDarcy took 1143.58 s including JIT. Each CPU reference ran once. The GPU rows use three fresh processes each. Flow's memory allocation limit cannot establish peak RSS.

| Darcy | Process s | Host MiB | Final oil | Final water |
|---|---:|---:|---:|---:|
| H100 | 35.557 | 1509 | -0.0094% | +0.0034% |
| B200 | 24.605 | 1583 | -0.0094% | +0.0034% |

## Norne prefixes

Darcy / Flow, three fresh processes each. CPU pairs shared a worker. H100 runs used separate workers. The [initialization](norne/README.md) workloads differ in schedule parsing and output. On replay, Darcy targets Flow's substep endpoints. Revisions and timestep limits changed between studies, so these rows cannot establish a scaling trend.

| Day | Configuration | Process s | Host MiB |
|---:|---|---:|---:|
| [0](norne/timings.json) | CPU initialization | 0.353 / 3.323 | 94 / 527 |
| [8](norne/history/paired.json) | CPU first interval | 2.357 / 6.476 | 200 / 692 |
| [143](norne/extended/paired.json) | CPU replay | 8.276 / 14.305 | 197 / 717 |
| [252](norne/events/paired.json) | CPU replay | 19.190 / 35.302 | 199 / 719 |
| [252](norne/events/README.md) | H100 independent | 1.609 / 30.374 | 383 / 1857 |
| [341](norne/sea/README.md) | H100 independent | 1.876 / 46.044 | 384 / 1856 |
| [360](norne/reopen/README.md) | H100 independent | 4.640 / 74.934 | 384 / 1857 |
| [502](norne/winter/README.md) | H100 independent | 12.620 / 74.117 | 386 / 1858 |

Darcy's reported CPU linear solve time was 1.67–1.90× Flow's across the three history prefixes. Internal timer boundaries may differ.

### Norne accuracy through day 502

Signed final cumulative differences and peak absolute connected well pressure error use the [quarter-day Flow reference](norne/winter/refined_flow-4.json) at 40 original dates. The six-hour cap starts after day 252. Simulation times are medians of three internal timers with different scopes.

| Solver | Simulation s | Steps / Newton / linear | Oil | Water | Gas | SEA | Well bar |
|---|---:|---:|---:|---:|---:|---:|---:|
| Darcy H100 | 11.700 | 1041 / 2340 / 7064 | -0.0448% | -0.0737% | +0.0604% | -0.0431% | 5.057 |
| Flow CPU | 72.430 | 58 / 202 / 333 | -0.2219% | +1.5296% | +0.2236% | +197.5711% | 14.949 |
| Flow H100 | 71.360 | 61 / 280 / 5020 | -0.1981% | +1.4803% | +0.1974% | +198.9768% | 15.290 |
| JutulDarcy CUDA | 91.022 | 89 / 385 / 1910 | -0.1752% | +2.1822% | +0.1395% | — | 17.746 |

Darcy used more steps and iterations. Despite its smaller peak pressure error, other solvers matched refined Flow more closely on some connected well dates (Flow CPU 95/253, Flow H100 92/253, JutulDarcy CUDA 17/253). This counts strict differences without a tolerance. CPU Flow took 76.296 s per process with 721 MiB peak host RSS. JutulDarcy omitted SEA and its process peak includes compilation and multiple runs. The [day 252 Julia trial](norne/events/jutul_gpu_flat.json) timed out and is excluded.

Run `python3 bench/scorecard.py` to verify or add `--write` to regenerate. This checks archived measurements of the linked revisions. It does not time the current checkout.
