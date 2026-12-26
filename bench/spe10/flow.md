# SPE10 model 2 with OPM Flow

Run from the repository root using an authenticated Modal account.
Each command launches a paid worker with 16 CPU cores and 32 GiB of RAM.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/spe10/flow.py
uv run --no-project --with modal==1.6.4 modal run bench/spe10/flow.py --tuning
```

The [runner](flow.py) uses the [Debian Flow image](../flow/Dockerfile)
and 16 Open MPI ranks with one thread per rank. Flow 2024.10 reads
[the pinned deck and includes](fetch.py) on the worker. The deck requests
three immiscible phases. This is a waterflood with no initial free gas or
gas injection. Of 1,122,000 cells, 1,094,421 are active. The producers
operate at 4,000 psia with the deck's quarter-well multiplier. The injector
targets 5,000 reservoir barrels/day under a 10,000 psia ceiling.

Both runs keep all 33 report dates and use the CPR preconditioner, selected
by `--linear-solver=cpr` in this version of Flow. The two modes isolate the
impact of smaller time steps on production forecasts.

- **flow** uses adaptive time stepping with `--enable-tuning=false`, as in
  [OPM's parameter file](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10/SPE10-MOD02-01.param).
  Other numerical options retain Flow's defaults. The longest accepted step
  was 100 days. The worker timeout is 12,000 seconds.
- **flow5** enables the deck's `TUNING` options, starting at 0.1 day,
  and sets `--solver-max-time-step-in-days=5`. Smaller adaptive steps are
  allowed. The worker timeout is 1,800 seconds.

Flow 2024.10 rejects `OLDTRAN` under normal parsing strictness. Both runs
use `--parsing-strictness=low` to proceed with Flow's default face
transmissibilities on this uniform rectangular grid. Additional warnings
cover `NSTACK`, `MESSAGES(STOPPROB)`, and echo controls. Eleven completion
warnings correspond to inactive cells. The runner removes `INIT`, changes
`GRIDFILE` to `0 0` and sets `RPTRST BASIC=0` to suppress large periodic
output. Flow still reports a restart write at step zero.

## Results

Each mode writes files with its own prefix to [results/spe10](../../results/spe10/).

- The CSV holds elapsed days, field and well rates in STB/day, cumulative
  surface volumes in STB and pressures in psia. The [summary reader](../flow/run.py)
  processes SMSPEC and UNSMRY as Flow runs. Rates are the last values at each
  report end. Totals include all accepted internal steps. Field water rates
  sum the corresponding well vectors.
- JSON `wall_s` starts immediately before launching MPI and ends when it
  exits. It includes setup, partitioning, output and rejected work. Input
  retrieval, image build and worker provisioning are excluded. Checkpoint
  counters include only accepted steps and iterations. Flow's own
  `final_log` gives the totals including failed attempts. Successful runs
  have status `completed`, return code zero and final day 2,000.
- The log contains selected timestamped lines with attempted step sizes,
  accepted iteration counts and warnings. The primary run emitted five
  warnings that an inner linear solve stopped short of the requested reduction.
  Flow continued and completed all report intervals.

The two runs were on separate AMD hosts. Compare their solution curves to
assess time discretization. A wall-time comparison also reflects differences
in host performance, setup, nonlinear work and solver choices.

| Run | CPU family and model | Wall time (s) | Setup (s) | Simulation (s) | Accepted / attempted steps | Longest step (days) | Final oil (STB) |
|---|---|---:|---:|---:|---:|---:|---:|
| [flow](../../results/spe10/flow.json) | 25, model 1 | 369.169 | 31.22 | 336.53 | 52 / 63 | 100 | 2,866,052 |
| [flow5](../../results/spe10/flow5.json) | 25, model 17 | 809.615 | 28.59 | 779.72 | 409 / 409 | 5 | 2,888,388.75 |
