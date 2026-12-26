# Norne Eclipse restart exchange

OPM Flow 2024.10 continued both UNRST reports written by the Rust
`darcy-history` driver. Darcy also advanced the corresponding Flow reports.
Both directions use the 44,431 active cells of the [original Norne
case](../README.md). In a [controlled follow-up](#gas-to-water-switch),
tightening Flow convergence criteria reduced the maximum C-1H pressure
difference from 5.366 to 0.079 bar over the three days after it switched
from gas to water injection.

## Measured differences

Each comparison uses a fresh Flow continuation from **Flow's own restart**
as the reference. The maximum differences cover every daily endpoint
and all wells, including zero-rate wells. Cumulative differences are signed
candidate minus reference at the last endpoint.

| Days | Writer → reader | Endpoints | Wells | Max BHP (bar) | Max field pressure (bar) | Δ oil produced (m³) | Δ seawater produced since restart (m³) |
|---|---|---:|---:|---:|---:|---:|---:|
| 8 → 25 | Darcy → Flow | 17 | 3 | 0.000763 | 0.000122 | 0 | 0 |
| 8 → 25 | Flow → Darcy | 17 | 3 | 0.000293 | 0.000169 | −0.00593 | 0 |
| 502 → 505 | Darcy → Flow | 3 | 9 | 0.380280 | 0.000610 | +1,454 | −0.003518 |
| 502 → 505 | Flow → Darcy | 3 | 9 | 5.366174 | 0.000040 | +0.02277 | +0.000000921 |

Darcy generated report 1 independently from START. For report 40 it
loaded Flow report 29 at day 360 and replayed the remaining
[winter endpoints](../winter/steps.txt) through day 502. Four cuts led to
19 accepted steps. The two day-502 files already differed by 1,431 m³
of oil at export (9,989,637.58 in Darcy and 9,988,207 in the
[Flow history](../winter/flow.json)). The Darcy → Flow comparison
therefore includes differences accumulated before the handoff.

The 5.366174 bar deviation occurs on day 504 in C-1H after switching from
gas to water injection. Darcy gives the lower pressure. All eight other
wells stay within 0.001 bar. The [regression](../../../bench/norne/test_eclipse.py)
retains the original default-tolerance result separately from the follow-up.

On its own restart Flow starts `FTITSEA` and `FTPTSEA` at zero, while the
per-well cumulative tracer vectors carry the opening `XWEL` totals. Darcy
retains both field totals from START. At day 502 those totals from Flow
are 1,015,741.23 m³ injected and 8.426321 m³ produced. The checker verifies
the daily rate integrals and Flow well sums separately. It compares field
tracer increments relative to each reader's opening total. The reconstructed
opening seawater inventory plus production minus injection is −1,797.16 m³.
Darcy reports this inherited imbalance separately. The largest relative
balance error over the three new steps is 5.86 × 10⁻¹⁵ or less.

## Gas-to-water switch

Two additional Flow → Flow runs used the same Flow day-502 restart, the
same controls and three one-day steps. Both inserted `TSTEP 2*1 /` before
the day-505 date to request binary restart reports at days 503 and 504.
The default run reproduced all three original C-1H summary pressures
within 0.00002 bar. The second run set `--tolerance-cnv=0.0001`,
`--tolerance-cnv-relaxed=0.0001` and `--tolerance-mb-relaxed=1e-7`.
Flow used seven Newton iterations with defaults and fourteen with tighter
criteria. Darcy repeated the same sixteen Newton iterations with completion
output enabled. All three Darcy BHP values matched the original run exactly.

The [12 completion samples](switch.json) cover the four open connections
at I=26, J=44, K=16,18,19,20 on each day. The [checker](../../../bench/norne/eclipse_switch.py)
aligns the one-based IJK coordinates and compares Darcy with Flow's binary
`XWEL[6]` pressure and `XCON[34]` pressure and `-XCON[1]` water injection.
Each archived connection stores I, J, K, pressure in bar and injection in
Sm³/d. Values below are absolute differences from Darcy.

| Day | Default BHP (bar) | Tight BHP (bar) | Max tight completion pressure (bar) | Max default completion water (Sm³/d) | Max tight completion water (Sm³/d) |
|---|---:|---:|---:|---:|---:|
| 503 | 1.07143 | 0.07864 | 0.10350 | 238.110 | 2.195 |
| 504 | 5.36616 | 0.00935 | 0.00930 | 217.996 | 0.975 |
| 505 | 1.36606 | 0.00229 | 0.00229 | 22.150 | 0.169 |

The surface target stays at 6,314.1 Sm³/d. Default Flow reaches that
target while allocating materially different rates across the four
connections. Tightening convergence substantially reduces both pressure
and allocation differences with the same input bytes. This isolates a
strong sensitivity to Flow tolerances during this switch. The test does
not establish that any one tolerance alone accounts for the discrepancy.

## Verification

[handoffs.json](handoffs.json) contains the original selected summary
vectors, the independent reader results, work counts, input digests and
solver source digest. [comparison.json](comparison.json) is derived from
those measurements. The offline check needs Python 3.12 only.

```sh
python3 bench/norne/eclipse.py
python3 -m unittest bench.norne.test_eclipse
cargo +1.92.0 test --locked --test eclipse
```

During collection, resdata 7.0.2 read both Darcy files with Flow's EGRID.
Every value of 15 active-cell arrays per report matched the repository's
independent binary decoder. These include pressure, two saturations, Rs,
Rv, two extrema, capillary scaling and all seven tracer arrays. The
collector also checks date, FIELD and tracer totals and each exported BHP
against Darcy's JSON. Raw binaries remain local. The implementation and
format limits are in [the restart guide](../../../docs/restart.md).

## Reproduction

Darcy used a release build on Apple M1 Pro with one AMG thread. Each
continuation took one run with no warm-up, one-day step cap, independent
stepping and default solver tolerances. Both solvers accepted every daily
endpoint. Flow ran with one thread on fresh CPU workers with one vCPU
and 4 GiB per worker. The archive records package `2024.10+ds-6`, CPU IDs,
commands and timings for provenance. These different hosts and single runs
do not support a speed comparison.

Prepare the pinned inputs with `python3 bench/norne/fetch.py`. Use the
cached Flow EGRID and UNRST files under `.data/norne-{8,360,502}-flow`.
The [day 8](../history/README.md), [day 360](../reopen/README.md) and
[day 502](../winter/README.md) studies describe how to regenerate them
with `history_flow.py`, `events_flow.py --reopen` and
`events_flow.py --winter` respectively. Those jobs incur compute charges.

Use a fresh output directory. The exporter refuses to replace an existing
file.

```sh
mkdir -p .data/eclipse
export DARCY_AMG_THREADS=1
cargo +1.92.0 build --locked --release --bin darcy-history
exe=target/release/darcy-history
deck=.data/norne/NORNE_ATW2013.DATA
$exe "$deck" --intervals 2 --checkpoint-at 1 --unrst .data/eclipse/CLEAN8.UNRST \
  > .data/eclipse/source-8.json
$exe "$deck" --intervals 2 --restart-report 1 --max-dt 1 \
  --eclipse-restart .data/norne-8-flow/NORNE_ATW2013.UNRST \
  > .data/eclipse/darcy-8.json
$exe "$deck" --intervals 41 --restart-report 40 --max-dt 1 --newton-only --flow-tracers \
  --eclipse-restart .data/norne-502-flow/NORNE_ATW2013.UNRST \
  > .data/eclipse/darcy-502.json
$exe "$deck" --intervals 40 --restart-report 29 --flow-tracers \
  --eclipse-restart .data/norne-360-flow/NORNE_ATW2013.UNRST \
  --endpoints results/norne/winter/steps.txt --unrst .data/eclipse/CLEAN502.UNRST \
  > .data/eclipse/source-502.json
cargo +1.92.0 test --release --locked --test eclipse -- --ignored
```

The following two **paid** Modal runs each execute the Flow control and
candidate with identical deck and schedule digests. The [driver](../../../bench/norne/eclipse_flow.py)
replaces the initialization include in Flow's deck with `RESTART`, retains
the original schedule through the next date, and enables
`--sched-restart=true`. Only the bytes of `SAVED.UNRST` differ between
control and candidate. Collection regenerates this directory's two JSON
files.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/eclipse_flow.py --day 8
uv run --no-project --with modal==1.6.4 modal run bench/norne/eclipse_flow.py --day 502
uv run --python 3.12 --no-project --with resdata==7.0.2 python bench/norne/eclipse.py --collect
```

For the switch diagnostic, reuse the same deck and day-502 restart.
Each `--switch` invocation runs one **paid** Flow control. The final
collection command reads the local binaries and regenerates only
`switch.json`. Pass `--source PATH` if the Darcy executable came from
a separate source tree.

```sh
$exe "$deck" --intervals 41 --restart-report 40 --max-dt 1 --newton-only --flow-tracers \
  --eclipse-restart .data/norne-502-flow/NORNE_ATW2013.UNRST --completion-history \
  > .data/switch.json
uv run --no-project --with modal==1.6.4 modal run bench/norne/eclipse_flow.py --day 502 --switch
uv run --no-project --with modal==1.6.4 modal run bench/norne/eclipse_flow.py --day 502 --switch --strict
python3 bench/norne/eclipse.py --collect-switch
```

The [Norne input data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
