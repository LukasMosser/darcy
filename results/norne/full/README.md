# Norne production history through 1 December 2006

Darcy completed all **247 original report intervals** on the 44,431-cell
active grid. The run spans 3,312 days from 6 November 1997. It includes
oil, water, free and dissolved gas, vaporized oil and seven passive
water tracers. Each simulator chose its own internal timesteps.

[Comparison and error locations](comparison.json) ·
[CPU Flow](flow.json) · [GPU Flow](flow_gpu.json) ·
[JutulDarcy](jutul.json) · [Adaptive Darcy](darcy-adaptive.json) ·
[Three-day Darcy](darcy-fast.json) · [Pressure study](../pressure/README.md)

Adaptive Darcy took 12,411 accepted steps with zero retries. The
largest relative component inventory error was 3.06e-7. Across all
seven tracers, the largest reported mass imbalance was 9.18e-14
relative to injected volume. These are conservation checks. The largest
production discrepancy for an individual tracer was 15.52% for 4FB.

## Timing and memory

| Engine | Steps | Newton | Linear | Simulation, s | Process, s | Peak RSS, MiB | GPU peak, MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Darcy H100, adaptive | 12,411 | 26,254 | 72,915 | 160.659 | 161.345 | 315.6 | 1,113.75 |
| Darcy H100, three-day cap | 1,248 | 5,047 | 22,178 | 26.876 | 27.619 | 315.8 | 1,113.75 |
| OPM Flow CPU 2024.10 | 351 | 1,272 | 2,251 | 428.860 | 434.484 | 760.0 | — |
| OPM Flow H100 2026.10 | 392 | 1,948 | 30,030 | 504.690 | 507.452 | 1,874.0 | 1,137.75 |
| JutulDarcy CPU 0.3.10 | 541 | 3,204 | 10,076 | 918.778 | — | 4,429.6 | — |

The three-day row gives medians of three fresh processes on one worker.
Process times ranged from 27.457 to 27.786 s. Each process took 40
retries and returned identical selected values on all 247 dates.
Only the first process exported cells. The same worker ran adaptive
Darcy next. Each of the remaining rows represents a single run.
The CPU and GPU Flow process times were 15.73 and 18.37 times the
three-day median, respectively. GPU peak memory differed by 24 MiB
between three-day Darcy and GPU Flow with the same 470.19 MiB baseline.
The solvers differ in convergence criteria, host CPUs, output volumes
and timestep counts.

The [solver revision](https://github.com/LukasMosser/darcy/commit/b177e7b904bb69143b0c32085322fba587130d65)
has source digest `7b36b5767ce9`. Its digest covers Cargo.toml, Cargo.lock,
build.rs and 52 Rust and CUDA files. The independent Darcy controller
uses CNV 1e-4, component balance 1e-7 and relative linear tolerance 0.01.
During tracer tracking it tightens the component balance limit to 1e-9
and caps timesteps at six hours. The three-day mode uses Newton feedback
alone to choose steps and retains the 1e-7 balance tolerance throughout.
Both modes solve all seven tracer equations.

The [earlier pilot](darcy-pilot.json) used snapshot `24f0b664ce6a`
with the three-day cap, verbose logging and checkpoints every five
reports. The [previous adaptive run](darcy-before.json) used
[revision 5a7758f](https://github.com/LukasMosser/darcy/commit/5a7758f07236c707f489bab20b071aad6396d13a).
Both precede the change to the stagnant injector column after a workover.

The Darcy H100 runs used Rust 1.88.0 and CUDA 12.8 with one host solver
thread. Build, CUDA tests and worker startup are outside the measurements.
Process time includes initialization, simulation and output.
Flow wrote Eclipse output. Darcy exported report-date summaries
plus the last active-cell state on the first run of each mode.
Peak RSS measures host memory. Device measurements sample whole-GPU
memory use every 50 ms.
The peak includes the baseline and sampling can miss short allocations.
The GPU Flow run used DILU, matrix well contributions and one CPU thread.
The archive records the H100 and DILU kernel tuning messages. The older
CPU Flow package used its default solver settings. No timed run in the
table used a separate untimed full-history warm-up.

JutulDarcy ran with Julia 1.11.6, Jutul 0.4.27 and a single Julia and
BLAS thread. A 40-date warm-up took 147.929 s. The full warm call took
935.857 s including setup, and 541 of 596 attempted steps were accepted.
The reported RSS covers the Julia process including warm-up. Its active
grid had 44,417 cells, 14 fewer than Flow and Darcy. JutulDarcy reported
unsupported keywords including `THPRES`, `GRUPTREE`, `GCONINJE` and
`WTRACER`. The Julia comparison covers field and well summaries only.
On day 2948 Julia reported 43,556.36 Sm³/day of water injection.
Its oil, water and gas production totals differed from CPU Flow by
−0.884%, +4.105% and −0.781%, respectively. The archive includes direct
Darcy comparisons against Julia and both Flow versions.
The JutulDarcy GPU image build was stopped before a simulation ran.
All full-history JutulDarcy results here use the CPU.

## Interpreting the comparisons

Each row in a text archive contains one date in the order given by
`columns`. A null marks an unavailable value. Flow's report is the last
`PARAMS` in each numbered `SEQHDR` block. A checksum covers all 247
original dates. The CPU Flow reference uses OPM 2024.10 with a single
thread and output enabled. Its input differs from the pinned Norne deck
only in reporting and restart requests.

Signed errors are candidate minus reference. Relative errors divide by
the reference total. Rate RMSE uses equal weights over all 247 dates,
divided by the largest absolute reference value of that vector.
Pressures are in absolute bar. Surface volumes are in standard cubic
metres. Flow is a cross-simulator reference. Comparing these results
does not establish agreement with measured production.

### Adaptive Darcy against CPU Flow

| Surface volume | Darcy, Sm³ | Flow, Sm³ | Relative difference | Peak-normalized rate RMSE |
|---|---:|---:|---:|---:|
| Oil produced | 67,341,910 | 67,192,112 | +0.223% | 0.696% |
| Water produced | 23,132,506 | 23,245,262 | −0.485% | 0.845% |
| Gas produced | 14,637,206,657 | 14,612,706,304 | +0.168% | 0.528% |
| Water injected | 102,163,162 | 102,027,760 | +0.133% | 0.280% |
| Gas injected | 8,684,539,883 | 8,684,539,904 | <0.001% | <0.001% |

Final field pressure was 272.184 bar in Darcy and 272.103 bar in Flow.
The largest absolute difference was 0.749 bar on day 2764.
On day 2948, Darcy reached the 42,000 Sm³/day group water injection
target. Flow reported 41,999.914 Sm³/day. The agreement at field level
hides a difference in allocation. F-1H took 9,157.535 Sm³/day in
Darcy and 9,393.88 Sm³/day in Flow.

With the three-day cap, Darcy reached 41,962.98 Sm³/day on day 2948.
The largest field pressure difference from CPU Flow was 0.997 bar.
The final cell pressure RMSE was 0.5332 bar.

### Production differences by reference

Each percentage compares Darcy's final cumulative volume with the
corresponding simulator's volume on day 3312.

| Darcy mode | Reference | Oil | Water | Gas |
|---|---|---:|---:|---:|
| Adaptive | CPU Flow | +0.223% | −0.485% | +0.168% |
| Adaptive | GPU Flow | +0.190% | −0.618% | +0.092% |
| Adaptive | CPU JutulDarcy | +1.116% | −4.409% | +0.956% |
| Three-day cap | CPU Flow | +0.182% | −0.393% | +0.162% |
| Three-day cap | GPU Flow | +0.149% | −0.526% | +0.086% |
| Three-day cap | CPU JutulDarcy | +1.075% | −4.321% | +0.950% |

### Stopped wells and changes of control

There are 3,968 observations with positive CPU Flow bottom-hole pressure,
including 576 with zero oil, gas and water surface rates. A connected
well can exchange fluids between completions while its surface rate is
zero. The archive gives maxima for all connected observations and for
the zero-rate subset. It also counts disagreements when CPU Flow reports
zero pressure. A missing pre-completion value remains distinct from a
reported zero.

CPU Flow recorded two oscillating controls in its [run diagnostics](flow.json).
Both remain in the error statistics.

* **C-1H, day 2521.** Flow held the scheduled rate at 11,057.064 Sm³/day
  after repeated switches. Its pressure reached 653.419 bar. Darcy
  enforced the 600 bar injection limit.
* **E-3CH, day 2764.** For the 31 days beginning on day 2733 the deck
  requested production under reservoir-volume control. Flow stopped
  the well during Newton iteration and reported 318.184 bar at day
  2764. Darcy produced at its 1.01325 bar floor. The difference of
  317.171 bar dominates the all-well maximum. Flow resumed production
  at the pressure floor by day 2765.

Adaptive Darcy and CPU Flow both had zero surface rates at 575 of the
576 stops. Across the 575 shared stops, the pressure RMSE was 2.785 bar
and the maximum was 24.455 bar at C-1H on day 3037. Including the
E-3CH discrepancy gives 13.505 bar RMSE over all 576 stops. The RMSE
across all connected observations was 5.678 bar.

**GPU Flow selected the same pressure limits as Darcy in both oscillating
cases.** It reported 600 bar at C-1H on day 2521 and 1.01325 bar at
E-3CH on day 2764. Across the same 3,968 observations, adaptive Darcy
and GPU Flow agreed on which wells had zero surface rates. The pressure
RMSE was 2.219 bar, with a maximum of 34.328 bar at C-1H on day 1760.
Across the 575 shared stops their RMSE was 2.697 bar and their maximum
was 22.907 bar at C-1H on day 3037. Versions and timesteps differed
between the two Flow runs, so they cannot isolate hardware effects.
The [pressure study](../pressure/README.md) also repeats CPU Flow with
daily steps in just the two affected intervals. Those runs reach the
same pressure limits as GPU Flow and Darcy.

### Transport and final cells

The archive compares field injection and production rates, cumulative
volumes and produced concentrations for SEA, 2FB, 4FB, DFB, HTO, S36
and TFB. A secondary species is zero until its first injection. Darcy
accounts for external tracer inflow. CPU Flow can include water returning
through gas injectors in gross `FTITSEA`, as documented in the
[day-502 study](../winter/README.md#injection-accounting).
Use `FWIT` for cumulative external water injection.

| Produced tracer | Adaptive Darcy, Sm³ | CPU Flow, Sm³ | Relative difference |
|---|---:|---:|---:|
| SEA | 5,266,721 | 5,354,347 | −1.64% |
| 2FB | 865,654 | 833,248 | +3.89% |
| 4FB | 41,502 | 49,128 | −15.52% |
| DFB | 966,787 | 965,736 | +0.11% |
| HTO | 156,096 | 169,435 | −7.87% |
| S36 | 123,462 | 123,905 | −0.36% |
| TFB | 1,440,713 | 1,438,071 | +0.18% |

For temporal sensitivity, the first 40 original dates are also checked
against [quarter-day CPU Flow](../winter/refined_flow-4.json). Its
six-hour cap applies after day 252 and the reference ends on day 502.
The full run exports report dates only, so it cannot resolve substep
arrival times. At day 502 adaptive Darcy had produced 2.830247 Sm³ of
SEA versus 2.831700 Sm³ in quarter-day Flow, a difference of −0.0513%.
Standard CPU Flow produced 8.427076 Sm³ by that date. The largest
adaptive relative difference at an original report date after 1 mL
of cumulative production was 0.0623%. The three-day run produced
3.578105 Sm³ by day 502, a 26.36% excess against quarter-day Flow.
For studies of early breakthrough, use the adaptive run.

Final cells are joined by zero-based global ID to the active entries of
the CPU Flow EGRID mask at restart 247. The comparison rejects missing,
duplicate or inactive IDs. Separate Rs and Rv statistics restrict the
comparison to cells where Flow oil and gas saturation respectively
exceed 1e-5. Only SEA is exported as a cell concentration by Darcy.
Adaptive pressure RMSE was 0.5968 bar, water saturation RMSE 0.002015,
gas saturation RMSE 0.002479 and SEA concentration RMSE 0.007285.

## Reproduction

From the repository root, these commands run offline and require no
simulator or worker. They recompute the report errors and check the
archived hashes. Recomputing cell statistics requires the local raw
exports described below.

```sh
python3.12 -m unittest discover -s bench/norne
python3.12 bench/norne/full_compare.py
```

For a local CUDA run, fetch the verified data and run the history
binary. Add `--newton-only --max-dt 3` for the three-day cap.

```sh
python3.12 bench/norne/fetch.py
cargo run --release --locked --features cuda --bin darcy-history -- \
  .data/norne/NORNE_ATW2013.DATA --all --reports-only --gpu \
  --cells .data/final.csv > .data/reports.json
```

The benchmark workers below use paid Modal compute. They leave raw
inputs, cell files and simulator outputs under `.data/`. Use the
benchmark scripts from this archive's revision. To measure the same
Darcy sources, supply `--root PATH` pointing at a checkout of the solver
revision above. For a fresh comparison, use a separate output directory.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/full_flow.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/events_flow_gpu.py --full
uv run --no-project --with modal==1.6.4 modal run bench/norne/full_jutul.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/full_gpu.py --mode paired --repeats 3 --tests
python3.12 bench/norne/full_compare.py --write --output .data/full-comparison \
  --darcy fast=.data/norne-full/fast/7b36b5767ce9 \
  --darcy adaptive=.data/norne-full/adaptive/7b36b5767ce9
```

Use the source digest printed by the worker if it differs. Repeat
`--darcy NAME=PATH` for additional trials. The script finds each
`run-*.json` under the named directory. It records individual timings
and counters, preserving one copy of identical selected vectors.
The first trial's CSV is compared against the original CPU
Flow restart when the command requests cell output. Replace `--write`
with `--check` to recheck the same comparison from the same raw files.
Fresh processes have different runtimes and archive hashes.

The [Norne inputs](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under
[ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/) and
[DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
