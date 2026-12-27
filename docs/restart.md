# METRIC history checkpoints

`darcy-history` can continue at the next scheduled date using either a
native checkpoint or a [unified Eclipse restart](#eclipse-restart-exchange).
Both require a trusted METRIC deck with its includes and original schedule. Use the native format and the same build to reproduce a
Darcy trajectory. Eclipse exchange with OPM Flow requires wet gas.
For dry gas (`PVDG`) use native checkpoints. The Eclipse writer and reader
assume vaporized oil and its restart arrays. If `THPRES` omits a value,
retain the original `EQUIL` section so Darcy can resolve the barrier
before exporting or validating the threshold matrix. The FIELD drivers
use separate state representations.

## Split a run

The following commands split the first two Norne report dates at day 8.
The second JSON contains results after day 8 through day 25. Both runs
use the matrix graph for both dates, including later well connections.

```sh
cargo build --release --locked --bin darcy-history
deck=.data/norne/NORNE_ATW2013.DATA
export DARCY_AMG_THREADS=1
target/release/darcy-history "$deck" --intervals 2 --checkpoint-at 1 \
  --checkpoint .data/day8.dcr > .data/before.json
target/release/darcy-history "$deck" --intervals 2 --restart .data/day8.dcr \
  > .data/after.json
```

- `--intervals N` counts report dates from START. `--all` reads the full
  schedule. With prescribed stepping, supply the full ordered endpoint list
  through the requested horizon, including the dates already completed.
- `--checkpoint FILE` saves the final accepted report. `--checkpoint-at K`
  stops early at absolute report K while retaining the longer schedule graph.
  `--checkpoint-every N` also refreshes the file on multiples of N.
  The solver first writes and syncs a sibling temporary file. It creates
  a new destination with a hard link and replaces subsequent versions by
  rename. Use a filesystem with these operations. For rolling updates
  after a restart, use the same path for `--restart` and `--checkpoint`.
  Other existing checkpoint files are protected against overwrite.
- `--reports-only` discards internal step rows, retaining the scheduled
  reports. Times, produced and injected amounts, and material balance
  remain cumulative from START. Work counters, maximum errors, timings
  and exports cover only the current invocation. Timing includes any
  requested checkpoint writes.

The [implementation](../src/corner/history/restart.rs) stores primary
variables and phase flags, scanning-curve extrema, accepted component
volumes and solution ratios, well pressures, completion heads and signed
rates, cumulative production and injection, all active water tracer masses
and concentrations, and adaptive controller history. CPU AMG stores the
coefficients used to build its aggregates. CUDA restores the accepted
seawater masses on the device before advancing transport.

Input checks cover the parsed static deck and controls through the saved
date. Later schedule edits are allowed. Changing the future matrix graph,
backend, solver settings or timestep policy can change the numerical
trajectory. Checkpoints include a format identifier and corruption checks.
They are private to the solver build and should stay outside source control.
Version `DRCMET03` adds each species' signed opening balance and cumulative
crossflow loss. Older `DRCMET02` files initialize both fields to zero.

## Eclipse restart exchange

Write one report and continue from it with the same original deck.
The input can also be an unformatted unified file written by Flow.

```sh
deck=.data/norne/NORNE_ATW2013.DATA
target/release/darcy-history "$deck" --intervals 2 --checkpoint-at 1 \
  --unrst .data/SAVED.UNRST > .data/export.json
target/release/darcy-history "$deck" --intervals 2 \
  --eclipse-restart .data/SAVED.UNRST --restart-report 1 > .data/resumed.json
```

Alternatively add the following record under `SOLUTION` in a copy of the
original deck and omit both restart flags. The basename is relative to
the main deck. The restart can replace `EQUIL` and `RSVD` when the file
includes the scaled capillary endpoint `PPCW`.

```text
RESTART
 'SAVED' 1 /
```

With no `EQUIL`, Darcy divides each saved `PPCW` by the maximum capillary
pressure in that cell's drainage table. A zero endpoint in both sources
preserves the zero curve. A nonzero value on a zero curve fails. Darcy
derives the inventory basis by adding cumulative production to the
opening in-place volumes and subtracting cumulative injection. The JSON
then sets `reconstructed_initial` to true. Material-balance checks cover
the continuation only. Retain the initialization tables for an independent
day-zero inventory check or to save a native checkpoint. A deck with
`RESTART` alone can continue writing `--unrst` files.

The report is a positive absolute `SEQNUM` from the original schedule.
It must precede the requested stop. The reader scans forward to that
report, checking record boundaries, date, elapsed days, units, phase mask,
dimensions and active count. Keep the same grid, PVT data, well schedule
and tracer declaration order through the selected report. External files
can lack the active-cell index map, so equal dimensions and counts alone
cannot prove identical cell order.

`--unrst` creates a new file at the final accepted report. It never appends
or overwrites. A separate native `--checkpoint` can be written in the same
invocation. Native `--restart` cannot be combined with Eclipse exchange
because the native checkpoint lacks per-well cumulative history.

### State and limits

- The [reader and writer](../src/corner/history/eclipse.rs) implement
  big-endian three-phase METRIC unified files. The reader accepts `REAL`
  and `DOUB`. Cell solution output uses `DOUB`. Required active-cell
  arrays are `PRESSURE`, `SWAT`, `SGAS`, `RS`, `RV`, `SOMAX`, `SGMAX` and
  one `<name>F` concentration per water tracer. Flow can write extrema
  that lag the solution. Darcy includes the accepted state in both maxima.
  With `EQUIL` the reader checks `PPCW` if present and requires matching `THRESHPR`
  for decks with threshold pressures.
- The original schedule supplies controls and topology. Wells match by
  `ZWEL` name and open completions by one-based IJK. Darcy restores BHP,
  signed rates, completion heads and cumulative surface amounts using
  `IWEL`, `XWEL`, `ICON`, `XCON` and the FIELD window of `XGRP`. If the
  FIELD window is absent, it sums per-well totals. Tracer ledgers follow
  `TRACER` declaration order and the water capacity in `TRACERS`.
  Well and group names must fit eight ASCII bytes and tracer names seven.
- The import preserves the cumulative injection and production in `XWEL`.
  It also records the initial difference between reconstructed inventory
  plus production and total injection. Subsequent tracer balance checks
  include any crossflow losses and subtract the signed opening balance.
  `sea_opening_balance` reports the inherited difference separately.
  Imported discrepancies remain visible even when all new steps balance.
- Darcy writes optional `DRCYACT`, `DRCYPHAS` and `DRCYCTRL` arrays for
  the active index map, exact phase choices at saturation boundaries,
  adaptive timestep and plume feedback, and cumulative crossflow losses.
  Without these arrays Darcy infers phases, initializes its own timestep
  controller and starts a fresh crossflow ledger. Reconstructed masses,
  phase decisions and solver history can change the trajectory.
- Formatted or split restart files, local grid refinements, multisegment
  wells, dynamic networks, general schedule reconstruction from a binary
  file and arbitrary third-party extensions are outside this subset.
  Interoperability was tested with OPM Flow 2024.10 and resdata 7.0.2.
  The proprietary Eclipse simulator was not tested.

The [Norne exchange study](../results/norne/restart/README.md) includes
the Flow-specific restart deck and `--sched-restart=true` settings, both
exchange directions and a [gas-to-water switch diagnostic](../results/norne/restart/README.md#gas-to-water-switch).
Tightening Flow's convergence criteria reduced the largest C-1H pressure
difference from 5.366 to 0.079 bar over the same three daily steps.
Vector offsets follow OPM's
[restart headers](https://github.com/OPM/opm-common/tree/release/2024.10/opm/output/eclipse/VectorItems)
and [restart loader](https://github.com/OPM/opm-common/blob/release/2024.10/opm/output/eclipse/LoadRestart.cpp).

## Verify

```sh
cargo test --locked --test restart
cargo test --locked --test eclipse
python3 bench/norne/eclipse.py
DARCY_AMG_THREADS=1 cargo test --release --locked --test restart norne_restart_after_first_report -- --ignored
# With cached day 8 and day 502 Flow reports
DARCY_AMG_THREADS=1 cargo test --release --locked --test eclipse -- --ignored
# On a CUDA host
cargo test --release --locked --features cuda --test restart
```

The [tests](../tests/restart.rs) compare continuous and split histories,
including a stop, a recompletion, two tracers and prescribed endpoints.
The ignored full-grid test needs the cached Norne inputs.
The [full-history restart study](../results/norne/pressure/README.md#native-checkpoint-across-the-full-schedule)
checks all 675 accepted CPU replay steps through day 3,312, including
the 323 steps after restarting with all seven tracer histories present.
