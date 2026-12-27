# Norne HTO through day 3,312

**Follow-up experiment.** Changing only the [serial Flow tracer solver
tolerance](control.md) reduced the B-2H difference from 1,910.58 to
4.52 m³ and the field difference from 2,452.50 to 0.020 m³. The stock
Flow run and its original accuracy screen are retained below.

The serial Flow tracer linear solve explains nearly all of the B-2H
difference on a matched water trajectory. The same Darcy run carries
two independent solutions. Its conservative solution closes the tracer
ledger. Its optional audit reproduces Flow's production and excess mass.

| HTO, equivalent standard m³ | OPM Flow 2024.10 | Darcy conservative | Darcy Flow-style audit |
|---|---:|---:|---:|
| Injected | 6,898,000.00 | 6,898,000.00 | 6,898,000.00 |
| B-2H produced | 120,983.13 | 119,072.56 | 120,978.52 |
| Field produced | 159,544.16 | 157,091.65 | 159,544.12 |
| In place | 6,815,808.23 | 6,737,438.68 | 6,815,807.06 |
| Removed by crossflow | Unavailable | 3,469.67 | 3,505.50 |
| In place + produced − injected | +77,352.39 | −3,469.67 | +77,351.18 |

B-2H is 4.62 m³ low in the audit (−0.00382%). The field difference is
−0.0405 m³ (−0.0000254%). The auxiliary balance has **80,856.68 m³ of
excess HTO** including returned tracer. The cumulative amount added by
clipping was zero. Holding water flux, implicit discretization and well
boundaries fixed isolates the effect of the iterative concentration
update. The close agreement in both production and excess strongly
supports this explanation. It does not establish that the excess is
physical. No gain factor or well-specific adjustment enters either solve.

The conservative result remains −1.537% against this Flow field total,
outside the 1% replay screen. Its absolute HTO ledger error was less
than 0.000003 m³ including crossflow. The other six tracer totals are
each within 0.6%. Oil, water and gas cumulative differences are
+0.000273%, −0.000458% and −0.000040% respectively. The
[standard replay](../crossflow/README.md#completion-order-after-workovers)
uses more timestep subdivisions. It is retained independently.

This CPU trial used a Rust 1.92 release build (source prefix
`4f414cc83bf5`), default solver tolerances, `--endpoint-continuation`
and all 1,504 refined Flow targets. Darcy accepted 1,506 steps and
rejected 24 attempts. The two extra substeps are included in both
solutions. Simulation took 617.78 seconds. Later CLI changes added
the audit species, tolerance and continuation flag to the JSON metadata.
The archived raw digest identifies the original output.

## What is being compared

The [measurements](measurements.json) contain one row per accepted step.
Columns are elapsed days, Darcy field and B-2H HTO production rates,
auxiliary field and B-2H HTO rates, relative linear residual and B-2H water rate.
The checker integrates the four rates independently, verifies that every
refined target is present and checks the conservative tracer ledger.
The final auxiliary mass defect is reported explicitly.

Both solutions use the same accepted water fluxes and the same gross
connection sources and sinks. They begin at zero concentration. The
auxiliary solve approximates the
[serial Flow 2024.10 linear solve](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/GenericTracerModel_impl.hpp#L440-L492)
with ILU(0) and BiCGSTAB on the concentration increment. The relative
residual threshold is 0.01. Flow
[clips negative concentrations](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/TracerModel.hpp#L711-L746).
The audit records the corresponding increase in cell inventory.
The physical transport uses a conservative residual iteration and
continues to enforce its 1e-9 balance limit.

For Flow, compute the final inventory independently over the 44,431
active cells. Take the reference pore volumes from the pinned INIT,
select the grid's active entries and multiply each by the ROCK factor,
SWAT, 1OVERBW and HTOF from the day-3,312 state. For this deck both
rock regions use a factor of 1 + x + x²/2 with x equal to
0.0000484 times the pressure in bar above 277 bar. The restart values
are single precision. The summary gives total injection and production.
Crossflow losses would add a nonnegative term to the excess. The Flow
estimate excludes them since no corresponding gross ledger is available.

### Reproduction

The offline check uses Python 3.12 and the committed archive.

```sh
python3.12 bench/norne/tracer_audit.py
python3.12 -m unittest bench.norne.test_tracer_audit
```

Regeneration uses local Norne data and the archived
[Flow reference configuration](../crossflow/README.md#reproduce-and-verify).
Prepare the initial Flow output in `.data/norne-flow` and the refined
Flow outputs in `.data/norne-full-flow-events`. The latter should include
the last unified restart report. Generating missing Flow exports on Modal
incurs charges. The following local run is an accuracy replay on one
Apple M1 Pro solver thread with no warm-up. The timing includes both
transport solutions. The target file supplies times only.

```sh
cargo +1.92.0 build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA \
  --all --endpoints results/norne/crossflow/event-steps.txt --flow-tracers \
  --audit-tracer HTO --endpoint-continuation > .data/path-audit.json
python3.12 bench/norne/tracer_audit.py --collect .data/path-audit.json
```

Norne data © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
