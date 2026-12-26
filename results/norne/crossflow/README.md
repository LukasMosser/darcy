# Norne stopped wells and tracer transport

These measurements cover all **3,312 days**, 44,431 active cells, 247
original report dates and seven water tracers. The [comparison](comparison.json)
retains signed differences, rate errors, changes of well status, pressure
extrema and both Flow references. It distinguishes an open completion
with zero surface flow from a disconnected well. All pressures are in bar.

## Independent timesteps

The [new CPU Flow reference](flow-events.json) used OPM Flow 2024.10,
a three-day maximum, CNV and relaxed CNV of 0.0001, relaxed material
balance of 1e−7 and six-hour reports inside the [18 short stop
intervals](../pressure/README.md). The schedule and input hashes match
the earlier short-stop study. Flow accepted 1,504 steps. Its log counts
one additional failed attempt at day 572. It logged no control oscillations.

Darcy uses a three-day maximum in both independent experiments.
`--event-steps` also limits the first report interval after a flowing
injector stops to six-hour steps, including longer intervals. The solver
detects the transition from accepted rates and the next schedule controls.
It reads no reference times in either independent run.

| Solver | Accepted | Rejected | Process s | Simulation s | Peak host MiB | Peak device MiB |
|---|---:|---:|---:|---:|---:|---:|
| Flow CPU, refined | 1,504 | 1 | 1,704.42 | 1,700.35 | 783 | — |
| Darcy CPU, injector stops | 1,997 | 35 | 785.22 | 784.58 | 146 | — |
| Darcy H100, Newton feedback | 1,248 | 40 | 26.76 | 26.07 | 317 | 1,114 |
| Darcy H100, injector stops | 1,995 | 31 | 34.23 | 33.48 | 346 | 1,114 |

The H100 event run differed from refined Flow by +0.017% in oil production,
+0.038% in water and −0.020% in gas. At the 575 reports where both models
have a connected, zero-rate well, BHP RMSE fell from 1.505 bar with
Newton feedback alone to **0.681 bar** with event stepping. The largest
difference was still 8.293 bar. Against the original coarse Flow reference,
event stepping gave 2.775 bar RMSE and a 27.076 bar maximum. These numbers
depend on the reference and the observation mask.

All timings above are single processes. There was no whole-history warm-up.
The H100 worker ran tests, two sectors and endpoint studies before these
independent trials. Rust 1.88.0 release binaries used one host solver thread
and CUDA 12.8 on an NVIDIA H100 80 GB HBM3. CPU Flow used one AMD family 25
worker thread and wrote Eclipse output. Darcy emitted accepted steps and
final completions. Setup and output are in process time. Compilation,
container startup and network transfer are excluded. Whole-device usage was
sampled every 50 ms, including baseline allocation. Short peaks can escape
sampling. These trials do not establish a general memory or speed ranking.
[Previous GPU Flow and Julia runs](../full/README.md) used different
configurations. The available Julia results have no matching seven-tracer
history.

## Endpoint diagnostics

A replay visits supplied time targets, with solver cutbacks allowed in
between. Its time does not measure performance with independent timesteps.
On the [351 coarse targets](../pressure/steps.txt), CPU and H100 required
390 and 392 accepted steps. Both completed even with repeated trial
rejections. A pressure pivot that failed on the original CUDA replay now
discards the trial and retries at a smaller timestep. Graph and runtime
errors still terminate the run.

The CPU comparison at 575 shared stops improved from 0.714 bar RMSE in
the [earlier replay](../pressure/replay.json) to 0.551 bar. The H100
replay measured 0.550 bar. The old and new CPU maximum errors are both
about 4.15 bar. A separate comparison uses the [shutdown targets](../pressure/shut-steps.txt)
and the same 30 well events in 18 intervals. The water column above the
uppermost circulating connection now retains liquid density. Against
the earlier quarter-day Flow series, the corrected CPU replay reduced
end-of-interval RMSE from 1.619 to **1.237 bar** and RMSE across all 496
samples from 2.408 to **2.230 bar**. H100 gave 1.240 and 2.231 bar.

At C-4H on day 417.25 the [connection study](../datum/README.md) found
a 10.437 bar difference in BHP, while all 20 paired connection pressures
over four reporting times agreed within 0.078 bar. The pressure drop
above the top perforation explains the discrepancy. Inferring stagnant
fluid composition from tiny residual rates is ill-conditioned. See the
[Flow connection calculation](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/wells/StandardWellConnections.cpp#L342-L383).
The fluid composition in that leg remains uncertain. No well name,
date or reference pressure enters the Darcy rule.

## Produced tracer at day 3,312

Signed percentage difference from the listed reference. All new runs use
`--flow-tracers`. [Gross inflow and return accounting](../../../docs/corner-point.md#flow-tracer-comparisons)
changes the tracer boundary without changing water rates. The default
continues mixing returning tracer at wells. Net production excludes tracer
removed by returning connections that never reaches the surface. The H100
event run recorded 1,096,523 standard m³ of SEA in this separate ledger.
The balance check includes that amount. Analysis reintegrates both rates
at every accepted step and audits every species separately.

| Run | Flow reference | SEA | 2FB | 4FB | DFB | HTO | S36 | TFB |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Earlier replay | Original | +0.082 | +5.188 | −0.365 | −0.079 | −0.072 | +0.645 | +2.343 |
| CPU replay | Original | +0.335 | −0.100 | −0.426 | −0.138 | −0.085 | +0.266 | −0.096 |
| H100 replay | Original | +0.362 | −0.139 | −0.599 | −0.118 | −0.085 | +0.353 | −0.123 |
| H100 events | Original | −1.282 | −0.690 | −12.166 | +0.284 | −7.006 | −0.593 | −1.846 |
| CPU events | Refined | +0.051 | −0.515 | −0.663 | −0.172 | −1.221 | −0.279 | −0.281 |
| CPU replay | Refined | +0.049 | −0.537 | −0.106 | −0.164 | −1.267 | −0.326 | −0.243 |
| H100 events | Refined | +0.050 | −0.500 | −0.677 | −0.173 | −1.241 | −0.286 | −0.281 |
| Original Flow | Refined | +1.349 | +0.191 | +13.081 | −0.457 | +6.200 | +0.309 | +1.595 |

**HTO still misses the 1% replay screen.** CPU Darcy visited all
[1,504 refined Flow targets](event-steps.txt), accepted 22 additional
substeps, rejected 41 trials and finished in 703.16 s. BHP RMSE was
0.654 bar across 575 shared stops. HTO production was 157,522.27 m³
versus 159,544.16 m³ in Flow. Integrating every producing well's rate
gives a 1,881.51 m³ shortfall at B-2H alone, 93% of the net gap.
Both simulators injected 6,898,000 m³ of HTO. At B-2H the concentration
difference accounts for −1,999.001 m³ and the water-rate difference for
+117.495 m³. For each substep we multiply the rate difference by the
average concentration and the concentration difference by the average
rate, then integrate both over time. The comparison holds Flow at its
implicit endpoint value during each Darcy subdivision. The archive stores
the two time series as elapsed days, water rate, HTO concentration and
HTO rate. This localizes the difference without identifying the physical
cause. For the original
351 targets all seven species pass the replay screen on both backends.
The independent run screen is 1.5% for each species.

The two Flow runs differ in both temporal resolution and nonlinear
tolerances. Their difference cannot be assigned to either change alone.
The original Flow comparison is retained even where refinement improves
agreement. For pressure after the C-1H injection phase change see the
[separate tolerance study](../restart/README.md#gas-to-water-switch).

## Reproduce and verify

The archive stores one selected row per original report and the transient
samples. Each Darcy file records the source digest, manifest, command,
step-grid digest and raw stdout digest. CPU files with `before` in their
names predate the water-column correction (source prefix `0dc2988a8b0f`).
The first corrected CPU runs used `79c3a0a71ea0`. The H100 runs used
`23e0280d649b` after the failed-pivot fix. The final CPU study used
`4770bcdfca85` with optional completion history. Later changes extended
restart-only initialization. The experiments all started from EQUIL.

The offline checks need neither the deck nor cloud credentials.

```sh
python3.12 bench/norne/crossflow.py
python3.12 -m unittest discover -s bench/norne
```

For a new independent history on a local CPU, fetch the input once and
retain substeps. Build with `--features cuda` and add `--gpu` for a CUDA
device. The checker reads the new raw JSON without modifying the archive.

```sh
python3.12 bench/norne/fetch.py
cargo +1.92.0 build --release --locked --bin darcy-history
export DARCY_AMG_THREADS=1
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --all \
  --flow-tracers --event-steps --max-dt 3 > .data/event.json
python3.12 bench/norne/crossflow.py --check-run .data/event.json --modes event
```

For a refined replay replace the two timestep options with
`--endpoints results/norne/crossflow/event-steps.txt` and check with
`--modes refined`. The replay input contains elapsed times alone. The current refined
run raises a validation error for HTO. The offline archive check
verifies that this failure remains reported.

The following are **paid** runs on Modal 1.6.4. Prepare the
[sector inputs](../../scale/README.md#reproduce) before the GPU run.
Use a separate checkout for new archives. Worker outputs go under
`.data/crossflow/<digest prefix>/` and the GPU subfolder.
The Flow collector reads `.data/norne-full-flow-events`.

```sh
modal run bench/norne/full_flow.py --event-check
python3.12 bench/norne/crossflow.py --collect-flow
modal run bench/norne/crossflow_cpu.py --modes replay,shutdown,event,refined
modal run bench/norne/crossflow_gpu.py --modes replay,shutdown,fast,event
python3.12 bench/norne/crossflow.py --collect "$cpu_dir" --prefix cpu --modes replay shutdown event refined
python3.12 bench/norne/crossflow.py --collect "$gpu_dir" --prefix gpu
```

## Completion order after workovers

This follow-up retains every earlier measurement above. The METRIC
schedule now follows the [default TRACK path](https://github.com/OPM/opm-common/blob/release%2F2024.10%2Ffinal/opm/input/eclipse/Schedule/Well/WellConnections.cpp#L899-L951)
through the connections. At B-1H the new heel precedes the older toe.
The datum stays at the original first perforation. At day 685 B-1H oil
production changed from 3,949.47 to 3,856.94 standard m³/day. The
refined Flow summary reports 3,857.82. Both inject 6,898,000 standard m³
of HTO at C-1H. These are results of the general path calculation. No
well-specific corrections enter the simulator.

| CPU history | Steps | Rejected | Simulation s | Process s | RSS KiB | Stopped BHP RMSE, bar | Field HTO |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original replay | 389 | 84 | 419.11 | 419.65 | 146,724 | 0.421 | −0.142% |
| Refined replay | 1,525 | 41 | 882.03 | 882.58 | 147,900 | 0.483 | −1.293% |
| Independent events | 1,996 | 35 | 820.07 | 820.79 | 148,868 | 0.497 | −1.252% |

Each row uses 575 common connected stops. The original replay uses the
original Flow reference. The other rows use the refined reference.
The refined B-2H production difference changed from −1,881.51 to
−1,641.08 standard m³, of which +123.08 came from the water rate and
−1,764.16 from concentration. The total refined HTO difference grew
from −1.267% to −1.293%. The 1% screen still fails. See the
[separate HTO mass and linear solver audit](../transport/README.md).

The three `cpu-track-*` files use source digest prefix `12fce6c62634`,
one AMD family 25 model 1 Modal vCPU, 4 GiB, Rust release mode, one AMG
thread and one run per configuration without warm-up. Setup and output
are included in process time. No speed comparison is implied across hosts.
The input manifest, command, tolerances and reference grids are unchanged.
The replay also exercises recovery from an unbracketable injection rate
during a Newton correction on the way to day 1,941.

To regenerate in a separate checkout, run the following after obtaining
the Norne inputs. The first line uses three paid CPU workers.

```sh
modal run bench/norne/crossflow_cpu.py --modes replay,refined,event
python3.12 bench/norne/crossflow.py --collect "$cpu_dir" --prefix cpu-track --modes replay refined event
```
