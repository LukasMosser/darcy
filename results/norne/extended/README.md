# Norne ATW 2013 through day 143

The [day-252 study](../events/README.md) adds shut-ins, selective reopenings,
adaptive stepping and GPU primary updates. To reproduce this earlier study,
use `--gpu-assembly` for device assembly with host updates and
`--legacy-steps` for the earlier timestep controller.

Moving reservoir residual and Jacobian assembly to CUDA cut median
end-to-end time from **3.36 s to 1.21 s** on one H100 host. That is a
**2.77×** speedup over GPU linear solves alone and **8.39×** over Darcy
CPU on the same machine. On a separate one-core worker, Darcy CPU took
**8.28 s** and OPM Flow took **14.31 s**.

The benchmark covers **6 November 1997 to 29 March 1998**, seven reports
and 44,431 active cells. Darcy used [Flow's ten substep end times](../../../bench/norne/steps.txt)
to isolate differences at the same temporal resolution. It computed the
initial state, well responses and all reservoir states from the deck.
Final H100 cell pressure RMSE against Flow was **0.00107 bar**. With
[Darcy's own timestep selection](#independent-timesteps) the CPU run
took 30 steps and the error was **0.125 bar**.

![Matched process timings on two hosts and Darcy GPU cell pressure RMSE against Flow over seven dates](extended.svg)

## What changed

The [history solver](../../../docs/corner-point.md#norne-history) advances
past the [first eight days](../history/README.md). C-4H converts from a
zero-rate producer with internal crossflow to a gas injector, with a
600 bar pressure limit. B-2H starts producing after day 25. D-2H adds
nine directional completions after day 41, bringing the totals to four
wells and 27 completions. The validated schedule ends before the next
well shut-in. The full history through 2006 remains open.

The GPU evaluates regional fluid laws and their derivatives, builds the
residual and 3 × 3 block Jacobian, adds well terms, normalizes the system
and runs BiCGSTAB with CPR-AMG and block DILU. Rust retains the well
constraint solves, state updates, phase switching and accepted history.
Ordinary GPU runs keep the assembled system on the device.

## Timings

Each row gives the median of three fresh processes after warm-up. Process
time includes deck input, initialization, simulation and exit. It excludes
provisioning, building, staging files and exporting cell snapshots. Internal
stage timers overlap the overall simulation timer. RSS is host memory only.

| Host and solver | Process, s | Setup, s | Simulation, s | Assembly, s | Linear, s | Peak RSS, MiB | Newton / linear iterations |
|---|---:|---:|---:|---:|---:|---:|---:|
| H100 host · Darcy CPU | 10.170 | 0.349 | 9.805 | 2.119 | 7.578 | 200.1 | 63 / 523 |
| H100 host · GPU linear solve | 3.361 | 0.632 | 2.539 | 2.018 | 0.401 | 375.8 | 62 / 385 |
| H100 host · GPU assembly and solve | 1.213 | 0.640 | 0.430 | 0.040 | 0.282 | 384.8 | 62 / 385 |
| One core · Darcy CPU | 8.276 | 0.357 | 7.889 | 1.731 | 6.059 | 197.3 | 63 / 523 |
| One core · Flow 2024.10 | 14.305 | 2.470 | 11.370 | 3.280 | 3.190 | 716.8 | 36 / 67 |

- The [H100 trials](h100.json) used an NVIDIA H100 80 GB HBM3, AMD family
  25 model 1, four allocated cores and 16 GiB. All three modes ran the same
  Rust 1.88.0 and CUDA 12.8.1 binary with one host thread. A separate
  assembly check and three accuracy runs preceded the timed runs. The
  starting mode rotated each round. GPU process times ranged from 1.209
  to 1.250 s. Both GPU modes used seven pressure levels and 732 AMG cycles.
- The assembly timer includes the local well solves, completion properties,
  per-iteration uploads and reservoir assembly through normalization.
  It excludes setup, accepted-state transfers and Newton updates. Moving
  assembly to CUDA reduced this stage by **50.8×**. The linear timer also
  benefits from avoiding per-iteration matrix and residual uploads.
  Simulation time fell by **5.90×**. GPU setup took longer than CPU setup.
- The [one-core pair](paired.json) used AMD family 25 model 17 and 4 GiB,
  alternating the first solver after warm-up. Process speedup was **1.73×**.
  Flow used fewer iterations and had a faster linear stage. Timer definitions
  and convergence tests differ by simulator. Flow rounds stage times to
  0.01 s. Flow ran on CPU. The two hosts do not provide a paired GPU vs
  Flow comparison. No competitor GPU timings were measured here.

## Accuracy at matched timesteps

The [Flow reference](flow.json) uses OPM Flow 2024.10+ds-6 on the
[pinned deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA).
The reference copy stops at the seventh schedule date and adjusts output
requests to save restarts. Darcy reads the original deck. All three Darcy
modes accepted the ten substeps without retries. The field totals below
use standard m³. Differences are Darcy H100 minus Flow.

| Day 143 | Flow | Darcy H100 | Difference |
|---|---:|---:|---:|
| Field pressure, bar | 259.59305 | 259.59402 | +0.00097 bar |
| Oil produced | 1,334,959.63 | 1,334,888.31 | −0.00534% |
| Gas produced | 143,430,432.00 | 143,421,918.79 | −0.00594% |
| Water produced | 1,365.23 | 1,364.87 | −0.02590% |
| Gas injected | 129,083,224.00 | 129,083,221.49 | −0.00000195% |

Across all seven dates, maximum absolute bottom-hole pressure error was
0.0284 bar at D-1H. Field rate RMSE divided by each Flow peak was
0.00650% for oil, 0.00693% for gas and 0.01698% for water. Injection is
rate controlled. The maximum absolute component imbalance divided by
initial inventory was 3.20e−8, including injected gas.

All 44,431 global cell IDs were checked against Flow's active mask at
every date. Day-143 pressure error peaked at 0.01338 bar. Water and gas
saturation RMSE were 5.78e−6 and 2.06e−5. The highest cell pressure RMSE
was 0.001335 bar on day 87.

Solution ratios have larger local discrepancies near phase disappearance.
The [raw metrics](h100.json) include every cell and subsets where the
corresponding Flow phase saturation exceeded 1e−5. In this oil subset
the largest Rs error was 124.63 standard m³/m³ at zero-based global cell
100848 on day 41. Flow oil saturation there was only 0.000241. The final
oil-subset Rs RMSE was 0.439. The largest gas-subset Rv error across
all dates was 5.75e−7.

### Assembly verification

A separate `--verify-assembly` run recomputed the normalized system in
Rust at each GPU iterate. It checked all 72 assemblies including the ten
final convergence evaluations. The largest residual difference scaled
by timestep over pore volume was 2.51e−11. The largest Jacobian entry
difference divided by max(1, absolute CPU entry) was 2.34e−8. Both checks
use a limit of 1e−7. The verification run is excluded from timings.

### Independent timesteps

A [local CPU control](adaptive.json) used the original tuning and restarted
the initial step size at each schedule date. It accepted 30 steps without
retries. Compared with the same ten-step Flow reference, final cell pressure
RMSE rose to 0.12472 bar and maximum bottom-hole pressure error across
dates reached 0.656 bar. Final oil, gas and water totals differed by
−0.0373%, +0.210% and −1.94%. These differences include temporal
discretization. The smaller matched errors apply to the common endpoints.

### JutulDarcy diagnostic

The [Julia CPU run](jutul.json) completed the same seven dates in 15
steps with Julia 1.11.6, JutulDarcy 0.3.10 and GeoEnergyIO 1.1.34.
It used 44,417 active cells. The parser skipped `THPRES` and `VAPPARS`,
and this solver disabled zero-ORAT producers. Initialization normalized
negative saturations in 215 cells. The run also replaced two nonfinite
half-transmissibilities with zero. Final field pressure was 259.57516 bar.
Oil, gas and water production were 1,334,355.72, 143,592,350.30 and
1,491.86 standard m³. Water production differed from Flow by +9.28%.
The grid and control differences preclude a matched timing comparison.

## Reproduce

The checker and plot work offline with the published files. For a local
simulation, fetch the 58 verified inputs first. Replace `--endpoints` and
its file with `--legacy-steps` to repeat the independent control.

```sh
python3 bench/norne/check_extended.py
python3 bench/norne/plot_extended.py
python3 bench/norne/fetch.py
DARCY_AMG_THREADS=1 cargo test --locked --release --test history -- --include-ignored
cargo build --locked --release --features cuda --bin darcy-history
target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 7 --endpoints bench/norne/steps.txt --gpu-assembly
```

The following three Modal jobs use paid compute. Run from the repository
root. The first creates the reference restarts. The H100 job also runs
the assembly audit and CUDA integration tests. Decks and raw exports
stay under `.data/`.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended_flow.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/time_extended.py
uv run --no-project --with modal==1.6.4 modal run bench/norne/extended.py
```

To repeat the independent CPU control after generating the Flow restarts,
and to recheck the full cell exports from all runs, use the following commands.

```sh
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 7 --legacy-steps --snapshots .data/norne-143/adaptive | python3 bench/norne/adaptive.py
python3 bench/norne/check_extended.py --cells
```

For the Julia diagnostic, instantiate the [pinned environment](../../../bench/JUTUL.md)
and run `uv run --no-project --with modal==1.6.4 python bench/norne/extended_jutul.py --simulate`
locally.

The [source data](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/norne)
are © 2015 Statoil, licensed under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
