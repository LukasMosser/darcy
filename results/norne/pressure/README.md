# Norne pressure during shut-ins

[Independent runs](../full/README.md) and [replay](comparison.json) cover
247 report dates. For the original CPU Flow schedule, 3,968 connected
well observations include 576 with zero surface rates. Darcy and Flow
both report zero rates on 575. The remaining observation is a different
operating decision at E-3CH. A well with all completions shut appears
with a zero pressure placeholder and is excluded from connected-pressure
statistics.

## Winter shutdown and workover

All pressures are bar absolute. The quarter-day reference is the earlier
[refined Flow study](../winter/refined_flow-4.json).

| Well and elapsed day | Flow, quarter day | Darcy, previous adaptive | Darcy, revised adaptive | Flow, original | Darcy, original Flow targets |
|---|---:|---:|---:|---:|---:|
| C-1H, 345 | 246.178 | 251.234 | 245.687 | 261.129 | 261.132 |
| C-4H, 421 | 268.808 | 269.185 | 269.170 | 276.909 | 276.916 |

A connected well at zero surface rate can still move fluid between
perforations. The solver now carries signed completion flows between
accepted steps. In the stagnant segment above the highest connection
the net flux is zero. Using residual flow after cancellation to estimate
density can make the hydrostatic head unstable. On an unchanged path
Darcy uses the mixture in the adjacent cell for that segment, while
flowing segments use their own moving streams.

C-4H acquired a new top connection during its workover. That layer's fluid
does not establish the contents of the already filled column above it.
Using the replacement cell's mixture immediately gave 263.203 bar. Retaining
the injection phase in that segment during the workover interval reduced
the absolute error from 5.605 to **0.362 bar**. The result at C-1H was
unchanged, with **0.490 bar** absolute error. Neither rule uses the well
name, date or reference pressure.

## Time resolution

With independent adaptive stepping, Darcy's RMSE against CPU Flow at
the 575 shared stops was **2.785 bar**. The largest difference was
24.455 bar at C-1H on day 3,037. The three-day cap gave 1.908 bar RMSE.
When Darcy targeted the [351 original Flow step boundaries](steps.txt)
the RMSE fell to **0.714 bar** and the maximum was 4.153 bar at C-3H on
day 1,803. The CPU replay took 390 accepted steps and 89 rejected attempts.
It visits all requested boundaries but can cut back inside an interval.

Endpoint selection also affects transport. For instance the independent
adaptive run differed by −15.52% in cumulative 4FB production at day
3,312. The replay differed by −0.37%. The largest cumulative tracer
production error in replay was +5.19% for 2FB. The [selected replay
vectors](replay.json) retain all seven species. These diagnostics use
the reference grid in time and are excluded from timing comparisons.

## Automatic control changes

The original Flow 2024.10 log reported repeated control switching in two
intervals. A second full CPU Flow run inserted daily boundaries only in
days 2,510–2,521 and 2,733–2,764. It reported no control oscillations.
The target pressures agree with the GPU run of Flow 2026.10 and both
Darcy stepping modes. [Control data](controls.json) also show differences
in the resulting rates.

| Well and day | Original CPU Flow | Daily CPU Flow | GPU Flow | Darcy |
|---|---:|---:|---:|---:|
| C-1H, 2,521 | 653.419 | 600.000 | 600.000 | 600.000 |
| E-3CH, 2,764 | 318.184 | 1.01325 | 1.01325 | 1.01325 |

The original C-1H result kept rate control beyond the scheduled pressure
ceiling. The original E-3CH result stopped the well. Including this event,
the original CPU reference has a 317.171 bar maximum discrepancy. Darcy
enforces the pressure floor and produces oil, as do the other two Flow
runs. This explains the status mismatch. It does not establish exact
pressure agreement at the other wells.

## Six-hour checks after injector stops

We selected every original report interval lasting up to eight days in
which a previously flowing injector stopped at the surface with a positive
bottom-hole pressure. The 18 intervals cover 76 days and contain 30
well stops. A separate CPU Flow 2024.10 run inserted 286 extra report
dates within those intervals. All other controls and dates were retained.
The Darcy CPU replay targeted the same six-hour boundaries inside each
window and the original Flow timesteps elsewhere. Outside those windows
the two solvers can follow different timestep sequences.

These [errors](shut-comparison.json) compare the last pressure in each
window against the six-hour Flow run, weighting all 30 stops equally.

| Candidate | RMSE, bar | Maximum absolute error, bar |
|---|---:|---:|
| Adaptive Darcy H100 | 1.883 | 3.728 |
| Three-day Darcy H100 | 6.185 | 17.783 |
| Original CPU Flow | 10.561 | 27.125 |
| GPU Flow | 10.246 | 25.577 |
| CPU JutulDarcy, pressure only | 101.651 | 274.051 |
| Darcy CPU replay, original targets | 10.345 | 25.656 |
| Darcy CPU replay, six-hour windows | 1.619 | 3.576 |

The Julia archive provides well pressure but lacks a zero-rate mask.
Its row uses the same wells and dates without confirming their operating
status. The replay rows use prescribed time grids and are excluded
from independent performance comparisons.

At C-1H on day 3,037, adaptive Darcy reported 337.272 bar. Refining
Flow in the short intervals changed its pressure from 361.727 to
334.602 bar, reducing the discrepancy from 24.455 to 2.670 bar. The
earlier winter reference refined **every** interval after day 252
through day 502. Its different pressure history explains why the
two six-hour references can give different values on the same date.

Across all [496 within-window pressure pairs](shut.json), the refined
replay RMSE was 2.408 bar. A 10.438 bar difference remains at C-4H
on day 417.25. Six hours later Flow moved from 270.579 to 279.939 bar,
while Darcy continued declining. Report-end comparisons alone miss
that transient. The refined reference tests timestep sensitivity and
does not establish the true downhole pressure.

## Native checkpoint across the full schedule

The single-threaded CPU replay took 675 accepted steps with 90 retries.
We repeated it in two processes, writing a [native checkpoint](../../../docs/restart.md)
at day 1,883 after 352 accepted steps with all seven tracer histories
present. The resumed process took 323 steps. All 216,186 summary
entries and the 155 final completion records were identical to the
continuous run. The Newton, linear iteration, assembly and retry counts
also matched. The [archive](shut.json) records SHA-256 hashes of the
canonical JSON rows and final completions. Rechecking the actual
trajectory requires the local inputs and a new pair of runs.

## Reproduction

Use the [full history inputs and references](../full/README.md) and the
same source tree as the archived solver, with Rust 1.92.0 for the CPU
replay. Each Modal command runs a separate billed reference case. Raw
restart files stay under `.data/`.

```sh
python3.12 bench/norne/pressure.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/full_flow.py --control-check
python3.12 bench/norne/pressure.py --endpoints .data/full-final-steps.txt
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA \
  --all --endpoints .data/full-final-steps.txt --reports-only --cells .data/full-final.csv \
  --verbose >.data/full-final.json
python3.12 bench/norne/pressure.py --collect
```

To reproduce the short shut-ins and the split run, start with the same
build and a fresh checkpoint path. The restart reads the entire list of
target times and continues after report 148.

```sh
python3.12 bench/norne/shutdown.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/full_flow.py --shut-check
python3.12 bench/norne/shutdown.py --endpoints .data/full-shut-steps.txt
export DARCY_AMG_THREADS=1
replay_norne() {
  target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --all \
    --endpoints .data/full-shut-steps.txt --verbose "$@"
}
replay_norne > .data/full-shut-replay.json
replay_norne --checkpoint .data/full-1883.dcr --checkpoint-at 148 > .data/full-restart-first.json
replay_norne --restart .data/full-1883.dcr > .data/full-restart-last.json
python3.12 bench/norne/shutdown.py --collect
```

Running either comparison script without flags checks its archive offline.
`--collect` regenerates the files in this directory. Norne data © 2015
Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
