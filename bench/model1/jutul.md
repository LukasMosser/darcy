# SPE10 Model 1 on JutulDarcy

The [shared benchmark runner](../blackoil/jutul_modal.py) accepts Model 1
as an explicit case. Run these commands from the repository root with an
authenticated Modal account. The second command starts paid CPU and H100
workers.

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/jutul_modal.py --cases SPE10-MOD01-01
```

Add `--device cpu` or `--device gpu` to select just one worker. The workers
request four CPU cores and 16 GiB of memory each. The CPU timeout is 590
seconds and the GPU timeout is 1,080 seconds. Julia, OpenMP and BLAS each
use one host thread.

## Model and controls

Before submitting a Model 1 run, the launcher verifies the Git blob IDs of
the [OPM deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10/SPE10-MOD01-01.DATA)
and its permeability include against [the pinned input list](../fetch.py).
Each worker receives those bytes and records `deck_sha256` and
`include_sha256` in its JSON.

The published CPU and GPU runs predate this launcher check. Their JSON
records the deck hash only. The local permeability file matched the
pinned Git blob when checked afterwards, but the original worker records
cannot independently establish which permeability bytes they used.

The grid has
100 × 1 × 20 cells. This is a three-phase gas displacement with dead
oil and dry gas. Gas moves as a separate phase. The deck has no dissolved
gas or vaporized oil, so the histories omit `BRS` and `BRV`.
The gas injector GI01 targets 0.2461 Mscf/day subject to a 10,000 psia
ceiling. The OP01 producer targets 95 psia. Both wells are open across
all 20 layers.

GeoEnergyIO warns that it skips `MESSAGES`, which controls logging.
The timing metadata's `unsupported_keywords` flag covers `DRSDT`, which
is absent here.

## Execution and output

Both configurations use Julia 1.11.6, JutulDarcy 0.4.2, Jutul 0.5.13 and
GeoEnergyIO 1.2.4. See the [shared timing definitions](../blackoil/jutul.md)
and [Julia driver](../blackoil/jutul.jl). The CPU run uses `:default`.
The H100 run uses `:ka_cuda` with CUDA.jl 6.6.0 and CUDA 12.8. The driver
checks the device execution policy and CUDA storage of the linear residual
on all four simulations. Reservoir assembly and linear solves run on GPU,
with host evaluation of well and facility controls.

The CSV holds all 800 report dates from day 10 through day 8,000. Rates
are evaluated at report endpoints and totals integrate all internal steps.
Oil and water volumes are STB and gas volumes are Mscf. Rates are per day.
Pressures use psia. `FPR` is the hydrocarbon-pore-volume-weighted pressure.
Block probes include pressure and all three saturations at cells 1 and
2,000 in one-based global ordering.

The JSON files include the first call and three warm repeats. The median
warm time includes reading the deck, model setup, simulation, in-memory
state histories and summaries. Julia's cold script time also includes
imports and compilation. Both exclude provisioning, image preparation,
Julia process startup and CSV export. The wall time covers all four
simulations in a single process, including startup and export.

## Measured results

Both runs completed 863 accepted steps without a rejected step on AMD
family 25, model 1 hosts. Both used GMRES with CPRW. The GPU worker
reported an H100 80 GB HBM3 with driver 620.70.10.

| Worker | Cold script (s) | Median warm (s) | Median solver (s) | Newton iterations | Linear iterations |
|---|---:|---:|---:|---:|---:|
| [CPU](../../results/model1/jutul-cpu/SPE10-MOD01-01.json) | 129.195 | 16.840 | 15.530 | 2,094 | 9,523 |
| [H100](../../results/model1/jutul-gpu/SPE10-MOD01-01.json) | 323.852 | 29.057 | 26.973 | 2,118 | 9,838 |

At day 8,000 the [CPU history](../../results/model1/jutul-cpu/SPE10-MOD01-01.csv)
reported 42,557.46 STB of oil and 1,729.852 Mscf of produced gas. The
[H100 history](../../results/model1/jutul-gpu/SPE10-MOD01-01.csv)
differed by less than 0.001% in both totals. Both histories record
1,968.8 Mscf of injected gas. Relative to [Flow 2026.10 on CPU](../../results/model1/flow-cpu/SPE10-MOD01-01.csv),
both Jutul runs produced about 0.60% more oil and 0.077% less gas.
The first report with gas production above 0.0001 Mscf/day was day 550
for Jutul and day 540 for Flow.
