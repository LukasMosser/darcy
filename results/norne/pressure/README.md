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

## Reproduction

Use the [full history inputs and references](../full/README.md) and the
same source tree as the archived solver, with Rust 1.92.0 for the CPU
replay. The Modal command runs a separate billed reference case. Raw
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

Running without flags recomputes the published comparison offline.
`--collect` regenerates the files in this directory. Norne data © 2015
Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
