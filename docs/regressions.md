# Solver and benchmark regressions

The audit covers all 28 commits reachable through `6c50447`, from the
initial commit `1d02f5f` through the full Norne restart study. It uses
the checked-in fixes, test cases, archived reports and retained failed
runs. The merge `edc599d` brought the day-502 work onto the main branch.
Unrecorded failures cannot be reconstructed from this history.

**How to read the table.** A small Rust case runs on every CPU test job.
An archive check reruns the analysis on existing measurements and can
test that a deliberately corrupted result is rejected. A cached case
executes the current solver with large inputs excluded from git. Tests
marked CUDA require a device. A successful compile checks linkage only.

## FIELD and linear solves

| Revisions | Failure or risk | Regression |
|---|---|---|
| `4fac1cd`, `002cdea` | A repeated rate control discards a well column. Idle SPE3 injector pressures vanish from the comparison. | [Repeated control](../tests/simulation.rs) compares complete pressure histories. [FIELD checks](../tests/test_field_regressions.py) perturb the 60 idle dates and the flowing dates independently on both SPE3 cases. |
| `4fac1cd`, `002cdea` | Missing SPE9 wells, isolated pressure spikes, inactive SPE1 cells, lost water totals, fractional SPE3 dates, inconsistent oil saturation or solution gas. | [Comparison tests](../tests/test_compare.py) and [FIELD checks](../tests/test_field_regressions.py) inspect both 11-deck archives. [Live check](../bench/check.py) uses the same limits on fresh exports. [Deck tests](../src/deck.rs) cover family II, wet gas, dates, repeats, control records and include syntax. |
| `4fac1cd`, `ed8044d`, `3f0e16a` | A rejected trial advances DRSDT, gas appears without mass balance, or a pressure bound is ignored. | [CPU](../tests/simulation.rs) and [CUDA](../tests/blackoil.rs) force cutbacks, compare gas fronts through a rate change and pin pressure-limited and closed cases. [History checks](../bench/blackoil/test_histories.py) include condensate and dissolution. |
| `c94df4c`, `6592ca4` | RESV conversion, quarter connections or inactive layers change the waterflood. A truncated 33-date history looks complete. | [Waterflood tests](../tests/water.rs), [deck tests](../src/deck.rs) and [SPE10 archive checks](../bench/spe10/test_compare.py). The Julia RESV workaround remains a [comparison limitation](../results/spe10/README.md). |
| `c94df4c`, `49caa9b`, `307c145` | AMG reuses stale coefficients, changes with thread count, loses well couplings or crosses the 32-cell reduction width incorrectly. | [AMG](../src/amg.rs), [block solver](../src/linear.rs) and [aggregation](../src/gpu_aggregation.rs) unit tests. [CUDA](../tests/blackoil.rs) compares reduction, padded tiles and aggregation to CPU. The cached pressure test uses 1,094,421 cells. |
| `49caa9b`, `307c145` | DILU exhausts its iteration budget. A ten-day diagnostic gets mistaken for a full 800-report timing. | [Evidence checks](../tests/test_regression_evidence.py) distinguish the two CPR variants from DILU and separate horizons. [Model 1 checks](../bench/model1/test_compare.py) require device execution and reject bad residuals in a timed trial. |
| `5a7758f`, `4e5efc8` | Aquifer sign, head, boundary area or pressure derivatives are wrong. Retry volumes leak into totals. | [Analytical tests](../tests/aquifers.rs) include reverse flow and unsupported CUDA dispatch. [Archive](../bench/aquifers/test_compare.py) checks 48 values, including intermediate dates. |
| `cb2feda` | Egg exhausted 12 Newton iterations at day 120 on the forced Flow grid. | [FIELD regressions](../tests/field_regressions.rs) force a failed minimum step on three cells and prohibit a report. The cached replay runs all 123 steps with the original replay budget of 48 iterations. [Egg checks](../bench/egg/test_egg.py) cover global cell IDs and conversions. |
| `cb2feda` | Upper Ness first-day gas injection causes extra substeps and a large instantaneous oil-rate error despite good cumulative totals. | [Startup regression](../tests/gas_startup.rs) checks a single implicit day, no duplicate production and gas arrival on CPU and CUDA. [Revised sector tests](../bench/scale/test_startup.py) compare against Flow separately from the [original failed screen](../results/scale/README.md). |

## METRIC history

| Revisions | Failure or risk | Regression |
|---|---|---|
| `a9b504a`, `a7521a5` | Faulted faces connect the wrong layers, a MINPV bridge ignores its gap, or regional equilibrium and global indices drift. | [Grid](../tests/corner.rs), [connection](../src/corner/connections/tests.rs) and [equilibrium](../src/corner/equil/tests.rs) tests plus [edge masks](../bench/norne/test_check.py). The day-zero all-cell match needs cached Flow exports. |
| `449e25b`, `bb8ad05` | Wrong primary phase, unaccepted hysteresis, wrong RESV target, or a restart from another grid enters the comparison. | [Properties](../src/corner/properties/tests.rs), [history](../tests/history.rs), [well Jacobians](../src/corner/wells/tests.rs) and [restart masks](../bench/norne/test_history_compare.py). |
| `62bb868`, `4849a74` | A late gas well is dropped, a shut connection reopens, or the controller loses the previous proposal and cutback. | [Cached controls](../tests/history.rs) through days 143 and 252, [step tests](../src/corner/history.rs) and [event mutations](../bench/norne/test_events.py) for B-4H and D-4H. |
| `48b2b5b`, `201782e` | A GPU worker rejects a documented mode. A rejected step transports tracer, or SEA is created during the field stop. | [CLI regression](../tests/norne_history.rs) requires explicit CPU-build rejection for each device mode. [Tracer](../src/corner/tracer.rs) and [reopening](../bench/norne/test_reopen.py) tests separate net surface injection from internal crossflow. [CUDA](../tests/history.rs) checks well, damping and tracer work. |
| `ab51d6a`, `3526efe` | Opposing producer changes hide dilute breakthrough. Nearly balanced gas heads change the upstream derivative. | [Per-well controller](../src/corner/history.rs), [pressure drop](../src/corner/tracer.rs), [trajectory](../bench/norne/test_compare_winter.py) and [retry accounting](../bench/norne/test_winter.py). [Verification mutations](../tests/test_regression_evidence.py) reintroduce both historical Jacobian errors above 1e−7. |
| `5a7758f` | D-2H productivity failed after day 743. D-1H could not reach its target after day 1,001. C-1H failed at the pressure limit after day 1,874 and at the gas conversion following day 1,883. | [Pressure constraints](../tests/groups.rs) force no delivery and release. The [cached replay](../tests/norne_history.rs) checks D-2H at days 737/755/786, D-1H at 1,001/1,018/1,024 and the two C-1H phase changes through day 1,901. |
| `5a7758f`, `4e5efc8` | Wrong group allocation, reverse delivery, or comparison against an oscillating control at C-1H day 2,521 or E-3CH day 2,764. | [Group hierarchy](../src/corner/wells/tests/full_schedule.rs), [group targets](../tests/groups.rs), [daily and GPU reference checks](../bench/norne/test_pressure.py) and the [cached group ceiling](../tests/norne_history.rs) at day 2,948. |
| `5a7758f`, `4e5efc8` | Secondary pulses share stale GPU storage or disappear. A missing tracer is mistaken for zero. | [Multi-species CPU and CUDA](../tests/history.rs), [sparse export checks](../bench/norne/test_full_compare.py) and the [cached replay](../tests/norne_history.rs) independently integrate every accepted step for all seven tracers. |
| `b177e7b`, `6c50447` | Stagnant column changes when the top connection is replaced. Checking only the last pressure misses a transient. | [Top-leg workover](../src/corner/wells/tests.rs) and [shutdown checks](../bench/norne/test_pressure.py) cover C-1H and C-4H, 18 short intervals and 496 pressure pairs. |
| `5a7758f`, `6c50447` | Corrupt or incompatible checkpoint, changed accepted state, or a blank time grid silently selects adaptive stepping. | [Native restart](../tests/restart.rs) compares split runs including workovers and tracers. [Replay CLI](../tests/norne_history.rs) rejects empty and duplicate grids. [Shutdown checks](../bench/norne/test_pressure.py) reject changed tracer and completion records. |

Additional cases exercise the changes after the audit. [Eclipse exchange](../tests/eclipse.rs)
tests the selected report number, restored tracer plume, reopening, grid,
units, dates and corrupted records. [Well tests](../src/corner/wells/tests.rs)
check the transition into a connected injector stop and distinguish
gross tracer sources and returns from the net surface stream. A
[split history](../tests/restart.rs) exercises those modes together.

The [restart switch check](../results/norne/restart/README.md#gas-to-water-switch)
keeps the original C-1H discrepancy and the tighter Flow run. Eclipse
fixtures include a deck with `RESTART` in place of the initialization
tables, missing `PPCW`, standard-only records and native handoff.

| Failure observed during this work | Regression |
|---|---|
| A nonpositive pressure pivot aborts the H100 replay. | [CUDA status test](../src/blackoil/linear.rs) allows a numerical retry and preserves fatal graph errors. [Live GPU replay](../tests/norne_history.rs) and [offline histories](../bench/norne/test_crossflow.py) require the last day, cutbacks and tracer totals. |
| Gross tracer returns are silently reinjected, double counted, or omitted. | [Well source tests](../src/corner/wells/tests.rs) cover zero net rate, producer crossflow and the low-water cutoff. The [archive checks](../bench/norne/test_crossflow.py) perturb individual rates, totals, returns and opening balances. |
| A water injector uses the density of gas circulating below its stagnant column. A BHP jump obscures agreement at the open perforations. | [Stopped water injector](../src/corner/wells/tests.rs), [completion export](../tests/restart.rs) and [C-4H checks](../bench/norne/test_datum.py) cover both effects. |
| A new heel was traversed after the original toe. This distorted B-1H connection pressures and phase rates. | [TRACK ordering](../src/corner/wells/tests.rs) checks nearest-column selection, a vertical tie and all 14 Norne B-1H connections on day 685. |
| A C-4H reference change could duplicate a restart well or replace a control. | [Schedule tests](../src/corner/wells/tests.rs) check well identity, old and new datums and invalid edits. The [paired experiment](../bench/norne/test_workover.py) covers all 28 observations and both pressure references. |
| A transient Newton correction left no bracket for C-1H injection at 600 bar, aborting the interval ending on day 1,941. | [Failure classification](../src/corner/history.rs) separates retriable trials from bad initial states and backend errors. The [coarse replay](../tests/norne_history.rs) checks the pressure cap, phase and seven tracer ledgers. |
| A rejected Flow trial makes the log count exceed the summary row count. Missing transient points make scores look better. Modal rejects a generator with a retry argument. | [Crossflow tests](../bench/norne/test_crossflow.py) check the attempt ledger, all 496 timestamps and the bounded worker definition. |

The [refined Flow replay](../results/norne/crossflow/README.md) still
exceeds the 1% HTO production screen. A regression requires the failure
to remain visible in the archive and reconciles the B-2H contribution
against all producing wells. The [independent HTO audit](../results/norne/transport/README.md)
checks the serial Flow linear solution, B-2H well rate integral, signed
mass discrepancy and physical ledger separately. The original acceptance
thresholds still apply to the conservative solution.

## Benchmark and release integrity

| Revisions | Failure or risk | Regression |
|---|---|---|
| `002cdea`, `3f0e16a`, `cb2feda` | Invalid summary records, a different CPU or input, inconsistent medians or failed processes are credited as wins. | [Flow reader](../bench/flow/test_run.py), [unit and sign checks](../bench/blackoil/test_compare.py) and [scorecard mutations](../tests/test_scorecard.py). |
| `62bb868`, `4849a74`, `4e5efc8` | Julia initialized 14 fewer cells, corrected saturation and half-transmissibilities, or skipped tracers and group controls. The fused GPU trial failed and the flat trial timed out. | [Evidence checks](../tests/test_regression_evidence.py) preserve the different grid and unsupported physics and reject success or median claims for both incomplete trials. |
| `999251b`, `37f853b`, `4431ce3` | Issue text initiates an assignment, Windows probe cleanup omits the executable suffix, or a release archive loses a file. | [Triage tests](../tests/test_triage.py), [probe execution and cleanup](../src/gpu_fluid.rs) and [package tests](../tests/test_package.py). The release rehearsal separately executes extracted binaries. |

## Running the checks

[CI](../.github/workflows/ci.yml) runs the default Rust and Python tests.
The following checks use cached inputs prepared by the repository fetchers.
Run them from the repository root with Rust 1.92.0 and Python 3.12.

```sh
export RUSTUP_TOOLCHAIN=1.92.0
python3.12 bench/check.py
python3.12 bench/egg/prepare.py
python3.12 bench/norne/fetch.py
python3.12 bench/spe10/fetch.py
python3.12 bench/scale/generate.py
DARCY_AMG_THREADS=1 cargo test --locked --release --features amg-bench -- \
    --ignored --test-threads=1 --skip resumes_flow_norne
```

The additional Eclipse import test requires local day-8 and day-502 Flow
`.UNRST` files under `.data/norne-8-flow/` and `.data/norne-502-flow/`.
With those available, omit `--skip resumes_flow_norne`.

The full Norne regression targets [351 Flow boundaries](../results/norne/pressure/steps.txt)
and allows internal cutbacks. It compares final oil, gas and water production
within 0.5% of CPU Flow and field pressure within 0.5 bar. The case-specific
tracer production bounds range from 0.5% to 6%, with the largest allowance
for 2FB. These are regression limits for this replay. Independent stepping,
gross connection accounting and Eclipse restart exchange require their
own comparisons.

The FIELD checks keep the original 60 psi pressure RMSE screen and add
peak screens of 75 psi, 125 psi for SPE1 ACTNUM and 6 psi for the SPE3
injector. For that injector the flowing and idle RMSE limits are 0.1
and 3.5 psi respectively. The new cumulative water limit is 0.5%, with
an absolute allowance of 0.2 STB when Flow reports zero production.
These bounds flag deterioration from the archived runs. The large
historical SPE1 ACTNUM pressure spike still warrants investigation.

Run `cargo test --release --locked --features cuda` on a CUDA host.
Provider access denials, interrupted cloud builds and missing runtime
dependencies are environmental failures. The tests check that incomplete
results receive no credit. They cannot guarantee provider availability
or establish a fresh performance ranking without new measurements.
