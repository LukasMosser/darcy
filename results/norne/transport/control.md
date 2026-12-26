# Controlled tests of the Norne HTO discrepancy

The default serial Flow tracer solve accounts for **99.76% of the
B-2H difference** on this replay. The two instrumented Flow builds
produced identical time grids, reservoir field totals, field pressure,
well pressures and phase rates at all 1,504 accepted steps. Both made
one cutback and took 4,542 Newton and 6,273 reservoir linear iterations.
The 0.01 control also matched the unmodified Flow field tracer summaries
and B-2H history exactly. All 10,528 tracer solves per run reported
convergence. A converged relative residual can still leave a signed mass
error that accumulates over many steps.

| Day 3,312 HTO, equivalent standard m³ | Flow 0.01 | Flow 1e−9 | Darcy conservative |
|---|---:|---:|---:|
| B-2H produced | 120,983.13 | 119,077.08 | 119,072.56 |
| Field produced | 159,544.16 | 157,091.67 | 157,091.65 |
| In place | 6,815,808.23 | 6,737,438.63 | 6,737,438.68 |
| In place + produced − injected | +77,352.39 | −3,469.70 | −3,469.67 |
| Cumulative signed linear residual | +80,857.93381 | −0.00011 | Separate transport method |

The difference between the two last rows implies losses of 3,505.54
and 3,469.70 m³ in Flow, subject to restart precision and any clipping.
Darcy directly counted 3,469.67 m³ of crossflow loss in the conservative
solution. Its auxiliary 0.01 solve counted 3,505.50 m³.

Against tight Flow, Darcy is 0.00380% low at B-2H and 0.0000126% low
on field HTO. Of the remaining 4.52 m³ well difference, 0.80 m³ is
attributable to water rates and 3.72 m³ to concentrations using
[symmetric product differences](../../../bench/norne/crossflow.py).
Darcy needed two extra endpoints at days 573.484985 and 1,709.
There is no evidence here for a unique cause of the remaining small
differences. The largest relative difference across all seven field
tracer totals was 0.01223% for 4FB. Against stock Flow, the conservative
HTO field difference remains −1.537%, outside the 1% replay screen.
We kept the conservative solver and the original screen unchanged.

## Independent check on stock Flow

One unmodified Flow 2024.10+ds-6 run and one unmodified Flow 2026.10
run used the same schedule through day 725 on a single CPU each.
The 2026.10 executable comes from the official NVIDIA image with the
CPU solver selected. Both use the refined Flow controls. Accepted
step counts were 311 and 313 respectively. Each had one cutback.
Both injected 6,898,000 equivalent standard m³ of HTO by day 685.

| Elapsed days | 2024.10 inventory + production − injection | 2026.10 inventory + production − injection |
|---:|---:|---:|
| 685 | −20,937.75 | −20,936.21 |
| 725 | +76,474.89 | +76,467.99 |

Inventory comes from each run's own INIT, EGRID and restart reports
102 and 108 using the [cell calculation](README.md#what-is-being-compared).
Production was below 0.003 m³ in each run at day 725. Unreported
crossflow losses are nonnegative and would increase the mass excess.
The defect changes sign during transport. The early shortfall alone
would give a misleading impression of its impact at breakthrough.
The near agreement between releases makes this a useful check on
both the input processing and the separate instrumented builds.

## Independent Rust calculation

Two Rust 1.92 release replays used source digest `385211d2b2b7`.
Each accepted 1,506 steps including the 1,504 reference targets, with
24 rejected attempts, 5,611 Newton iterations and 40,545 reservoir
linear iterations. Their complete primary report histories have
identical hashes. With the 0.01 tolerance the auxiliary solution
created 80,856.68130 m³ through the signed linear residual alone.
Clipping added zero. The tight auxiliary solution's corresponding
defect was −0.00012 m³. Its B-2H output differs from the conservative
result by less than 0.00001 m³.

The initial tight Rust trial failed to converge in the tracer update.
The final implementation discards a stalled BiCGSTAB iterate and
restarts from the original increment equation using successive ILU(0)
corrections. Each pass checks the true residual of that increment.
Only day 685 needed this recovery, with three passes and a final
relative residual of 2.24e−11. The default audit never used it.
The [three-cell and five-cell tests](../../../src/corner/tracer/audit.rs)
cover mass creation without clipping and a shadow residual breakdown.

## How the controlled test works

The [build script](../../../bench/norne/flow_tolerance.py) uses matching
Debian Flow 2024.10 binaries and development headers. It compiles just
the [batch tracer solver](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/GenericTracerModel_impl.hpp#L440-L493)
twice with the same compiler flags, verifies its dynamic symbol against
the executable and loads it only for the corresponding Flow process.
Both versions record the true residual before clipping. The sole
difference in the two templates is the target relative residual,
0.01 or 1e−9. The [2026.10 serial path](https://github.com/OPM/opm-simulators/blob/release%2F2026.10/opm/simulators/flow/GenericTracerModel_impl.hpp#L444-L502)
also uses 0.01. We instrumented only the 2024.10 solver.

Flow [subtracts the solved increment](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/TracerModel.hpp#L711-L746).
Given the original right hand side b, matrix M and increment dx, the
signed mass error for a water tracer is the sum of the water entries
of b − M dx times the step duration in seconds. Flow stores TIMESTEP
in days. We read every batch in the TRACER declaration order, including
zero right hand sides. Positive error creates tracer. This diagnostic
uses the original matrix and a saved copy of the right hand side
because the iterative solver can overwrite its input.

Darcy uses the opposite update sign and assembles volumes per step.
Its independent audit sums A x − b before clipping, where x is the new
concentration and b includes the previous inventory and sources. The
primary transport algorithm runs alongside the audit. All four full
runs are accuracy experiments. Each uses one CPU solver thread,
one run per configuration and no warm-up. The two Darcy replays run
on Apple M1 Pro, targeting the refined Flow times. Each Modal trial
uses a single vCPU with 6 GiB. Compilation, instrumentation and hardware
differ, so timings in the archive do not rank the simulators.

## Audit the measurements

The [control archive](control.json) stores the Flow and Darcy run
metadata, input identities, source hashes and accepted histories.
Flow series columns are elapsed days, B-2H water rate, HTO concentration,
well and field HTO rates, signed HTO defect per second, solver iteration
count and timestep in days. Darcy audit columns are elapsed days, field
and B-2H HTO rates, relative residual, cumulative signed linear defect
and count of extra ILU refinement passes. The [original series](measurements.json)
retains the conservative solution and the original 1% screen.

Run the offline checks from the repository root.

```sh
python3.12 bench/norne/flow_accuracy.py
python3.12 -m unittest bench.norne.test_flow_accuracy
```

To regenerate, prepare the pinned [Norne data and Flow reference](README.md#reproduction).
The first two commands below use paid Modal CPU workers. Raw restart
files and DUNE traces remain under `.data/`.

```sh
modal run bench/norne/pulse_flow.py
modal run bench/norne/flow_tolerance.py
cargo +1.92.0 build --release --locked --bin darcy-history
for tol in 1e-2 1e-9; do
  DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA \
    --all --endpoints results/norne/crossflow/event-steps.txt --flow-tracers \
    --audit-tracer HTO --endpoint-continuation --audit-tolerance "$tol" \
    > ".data/audit-$tol.json"
done
python3.12 bench/norne/flow_accuracy.py --collect .
```

Norne data © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
