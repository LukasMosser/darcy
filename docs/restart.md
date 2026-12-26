# METRIC history checkpoints

`darcy-history` can continue a run at the next scheduled date without
simulating the earlier intervals again. Use the same build, a trusted
original deck with its includes, and a native Darcy checkpoint. Eclipse
`RESTART`, `UNRST`, and cell CSV files cannot initialize this reader.
The FIELD drivers use separate state representations.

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

## Verify

```sh
cargo test --locked --test restart
DARCY_AMG_THREADS=1 cargo test --release --locked --test restart norne_restart_after_first_report -- --ignored
# On a CUDA host
cargo test --release --locked --features cuda --test restart
```

The [tests](../tests/restart.rs) compare continuous and split histories,
including a stop, a recompletion, two tracers and prescribed endpoints.
The ignored full-grid test needs the cached Norne inputs.
The [full-history restart study](../results/norne/pressure/README.md#native-checkpoint-across-the-full-schedule)
checks all 675 accepted CPU replay steps through day 3,312, including
the 323 steps after restarting with all seven tracer histories present.
