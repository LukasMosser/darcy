# Norne C-4H pressure across the day 417 shut-in

At day 417.25 Darcy reports **10.437 bar higher bottom-hole pressure**
than Flow. At the shallowest open connection Darcy is **0.074 bar lower**.
The pressure head between the two depths contributes **+10.511 bar** to
the reported difference. All 20 pairs of connection pressures agree to
within 0.078 bar.

| Day | Flow BHP | Darcy BHP | Flow top | Darcy top | Flow head | Darcy head | Darcy − Flow at top |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 417.00 | 271.714 | 282.139 | 284.670 | 284.592 | 12.955 | 2.454 | −0.077 |
| 417.25 | 270.580 | 281.017 | 283.536 | 283.462 | 12.956 | 2.445 | −0.074 |
| 417.50 | 279.938 | 279.949 | 282.458 | 282.387 | 2.520 | 2.437 | −0.071 |
| 417.75 | 278.889 | 278.918 | 281.416 | 281.348 | 2.526 | 2.430 | −0.067 |

Pressures are bar absolute. Head is the top connection pressure minus
the BHP at the original well datum. We use Flow's restart depth records
to locate the datum at 2,542.873 m and the shallowest open connection
(11, 35, 16) at 2,675.734 m. Both solvers have zero surface rates and
opposing gas flows through the five open connections. No fluid crosses
the upper segment at the surface.

Between days 417.25 and 417.50, Flow's top pressure declines by 1.078 bar,
close to Darcy's decline of 1.076 bar. Flow's head falls by **10.437 bar**,
so its reported BHP rises by 9.358 bar. Treating the head as hydrostatic
over 132.861 m gives equivalent densities of 994 and 193 kg/m³ for Flow.
Darcy retains a gas column, with equivalent densities of 188 and
187 kg/m³. These inferred densities locate the discrepancy. They do
not measure the stagnant fluid composition or establish which BHP is
physically correct.

[Measured pressures and signed gas rates](measurements.json) preserve
the original BHP values. The [decomposition](comparison.json) also
subtracts Flow's head from Darcy's top pressure. At day 417.25 this gives
270.506 bar at the common datum. This diagnostic uses the reference
result and is excluded from solver accuracy statistics.

## Scope and provenance

* The 44,431-cell METRIC case uses the [pinned inputs](../../../bench/norne/inputs.json)
  from OPM/opm-tests revision `9707edc3cc965f107bd00234b61dd8f4b180f586`.
  We preserve the first 32 schedule dates through day 421. Flow inserts
  six-hour boundaries in days 341–345 and 414–421. Darcy targets the
  [earlier six-hour replay grid](../pressure/shut-steps.txt) through day
  421. The earlier time grids can differ. Both models reproduce their
  [full-history traces](../pressure/shut.json) to 0.002 bar here.
* One CPU run each, no warm-up, for pressure diagnosis only. Flow
  2024.10+ds-6 used one Modal CPU with 4 GiB and default tolerances,
  taking 90 steps and 228 Newton iterations. The local arm64 release
  build used one AMG thread, 88 accepted targets, zero retries and
  330 Newton iterations. Darcy used CNV 1e−4, material balance 1e−7
  and linear tolerance 0.01. The measurements include source and binary
  hashes. Timings across these machines and time grids are incomparable.
* We extract restart reports 58–61, check elapsed days in `DOUBHEAD[0]`
  and compare `XWEL[6]` against summary WBHP. We filter open completions
  by `ICON[5]`, match by one-based IJK, and use `SWEL[9]`, `SCON[1]`,
  `XCON[34]` and `XCON[2]` for datum, depth, pressure and gas rate.
  Array offsets are zero-based. Original layers 1 and 2 are closed,
  and the first open record lies deeper than the new top connection.
  The UNRST hash covers the four-report extract.

## Reproduction

Check the archive and run the regressions offline with Python 3.12.

```sh
python3.12 bench/norne/datum.py
python3.12 -m unittest bench.norne.test_datum
```

Test the current CPU solver against the saved Flow values. Fetching
uncached inputs requires network access. The check verifies solver
convergence, inventory, zero surface rates, signed gas balance, all
five open pressures within 0.1 bar, and a stable gas column with
equivalent density between 180 and 200 kg/m³.

```sh
python3.12 bench/norne/fetch.py
awk '$1 <= 421' results/norne/pressure/shut-steps.txt > .data/datum-grid.txt
DARCY_AMG_THREADS=1 cargo +1.92.0 run --release --locked --bin darcy-history -- \
  .data/norne/NORNE_ATW2013.DATA --intervals 32 --endpoints .data/datum-grid.txt \
  --completion-history --flow-tracers > .data/datum-darcy.json
python3.12 bench/norne/datum.py --check-darcy .data/datum-darcy.json
```

Only run the following with authorized Modal spend. This launches one
paid Flow job, then rewrites the derived archive using the local exports.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/datum_flow.py
python3.12 bench/norne/datum.py --collect
```

Norne data © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).

## Explicit pressure reference after recompletion

A second experiment changes only the reference depth in a repeated
`WELSPECS` record after the replacement `COMPDAT`. Both simulators start
from EQUIL. The modified deck stops before production resumes. This
isolates the reporting effect without applying the original 600 bar
flowing limit at a new depth. No pressure from Flow enters Darcy.

| Datum in both simulators | 28-sample BHP RMSE (bar) | Peak absolute difference (bar) |
|---|---:|---:|
| Original 2,542.873 m | 6.880764 | 10.523844 |
| First open connection, 2,675.734 m | 0.000107 | 0.000287 |

These are all quarter-day observations in (414, 421]. Flow used the
refined 3-day cap and strict convergence settings from the
[full-history reference](../crossflow/README.md). Its original-datum
head differs from the earlier trial above. Darcy used the first 196
refined time targets and a tighter material balance tolerance of 1e-9.
The reference shift changed Darcy's top connection pressure by at most
7.2e-11 bar over the week. The [paired archive](workover.json) retains
both raw BHP series, top pressure, signed rates and pressures for all
five open connections on the four restart dates. Each reading contains
elapsed days, Flow BHP, Darcy BHP and Darcy top pressure, in that order.

The comparison verifies agreement at the physical connection. It leaves
the original-datum pressure uncertainty visible. Predicting the stagnant
column composition independently would require information about the
wellbore fluid during the workover. The solver has no measured column
composition and does not switch phases based on cancellation noise.

### Reproduction

Run `python3.12 bench/norne/workover.py` to check the committed archive.
To regenerate it, fetch the pinned inputs, build a release binary and
run the following from the repository root. The two Modal commands use
paid CPU workers. There was one run per configuration with no warm-up.
Darcy used one solver thread on Apple M1 Pro. Each Flow simulation used
one Modal vCPU with 4 GiB. These are accuracy trials.

```sh
python3.12 bench/norne/workover.py --prepare
awk '$1 <= 421' results/norne/crossflow/event-steps.txt > .data/workover-steps.txt
export DARCY_AMG_THREADS=1
for mode in workover original; do
  folder=.data/norne-workover
  if [ "$mode" = original ]; then folder=.data/norne; fi
  target/release/darcy-history "$folder/NORNE_ATW2013.DATA" \
    --intervals 32 --endpoints .data/workover-steps.txt --balance 1e-9 \
    --flow-tracers --completion-history > ".data/$mode-tight.json"
done
modal run bench/norne/datum_flow.py --refined
modal run bench/norne/datum_flow.py --workover --refined
python3.12 bench/norne/workover.py --collect .
```
