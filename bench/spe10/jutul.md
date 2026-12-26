# SPE10 model 2 with JutulDarcy

Run from the repository root with an authenticated Modal SDK.

```sh
modal run bench/spe10/jutul_modal.py
```

The image uses Julia 1.11.6 and [the pinned project](../julia/Project.toml).
The launcher retrieves only SPE10-MOD02-01 and its three include files
through [fetch.py](fetch.py), verifies their Git blob IDs, and passes the
unmodified deck to JutulDarcy. Use `--seconds` to select a shorter Julia process
limit than the default 3,750 seconds. The outer function timeout is 4,200
seconds. The function requests 16 CPU cores and 64 GiB of memory with limits
of 16 cores and 96 GiB. Image preparation has a separate 850-second timeout.

To run locally with the same Julia environment, install the dependencies as
described in [the smaller benchmark notes](../JUTUL.md), then run

```sh
python3 bench/spe10/fetch.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia --startup-file=no \
  --threads=16 --project=bench/julia --heap-size-hint=55G \
  bench/spe10/jutul.jl .data/spe10/SPE10-MOD02-01.DATA
```

## Solver and well controls

All 60 × 220 × 85 grid cells are read. Inactive cells are removed by the
simulator. JutulDarcy uses the deck's three immiscible phases and its default
fully implicit Newton method with CPR-preconditioned BiCGSTAB. The driver
rebuilds the pressure hierarchy once per internal step. It starts at 0.1 day
and uses adaptive timestepping to reach the original report dates. Jutul
ignores OLDTRAN and TUNING. BLAS and OpenMP each use one thread.
Julia uses 16 threads.

**The water injector uses a rate conversion in the driver.** JutulDarcy 0.3.10
parses WCONINJE RESV but its injector limit check raises an error for
`:resv_rate`. For this one-region water injector the driver converts the
reservoir-volume target into a surface-volume target and keeps the original
BHP ceiling. The driver recomputes this target after each accepted step.
[Jutul applies a new target at the next report interval](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.3.10/src/facility/controls.jl#L34-L51),
so the operating rate uses PVTW at the previous report's hydrocarbon-pore-volume
weighted pressure, or the initial mean pressure for the first interval.
With `x = cw * (p - pref)`, the converted rate is
`q_surface = q_reservoir * (1 + x + x²/2) / Bw_ref`. The numeric deck target
is 5,000 reservoir barrels/day despite a different value in a header comment.
Treat this result as JutulDarcy with an external RESV adapter.

### Interpreting early water production

JutulDarcy's DATA reader [multiplies the volume of each well by 20](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.3.10/src/input_simulation/data_input.jl#L376-L388).
Its [simple well model](https://github.com/sintefmath/JutulDarcy.jl/blob/v0.3.10/src/facility/wells/wells.jl#L496-L514)
includes fluid storage over all perforations. The four producers have 330
active completions, each 2 ft long with a diameter of 0.8333 ft. With the
volume multiplier, a water saturation of 0.2 and a water formation volume
factor of 1.01, they initially hold about 254 STB of water. This is consistent
with JutulDarcy's additional 252 STB of cumulative water production relative
to Flow at day 3. The reported values include this startup transient.

## Results

The [recorded run](../../results/spe10/jutul.jsonl) completed all 33 reports
on 1,094,421 active cells in 78 accepted steps, with no rejections. Its longest
step was 55.134 days. Wall time from Julia launch to exit was 1,143.583 seconds,
including 1,083.312 seconds in the solver call. The worker reported the CPU
model as unknown. See [the comparison](../../results/spe10/README.md) for
timing and accuracy against other configurations.

[The launcher](jutul_modal.py) writes report endpoints to
`results/spe10/jutul.csv` as they finish. Pressures use psia, rates STB/day
and surface totals STB. Totals integrate every accepted internal step.
Full reservoir state histories and restart files are disabled.

`results/spe10/jutul.jsonl` contains one JSON object per event. Use the
`values.day` of each `report` event to join to the CSV. `elapsed_s` measures
seconds since the start of the Julia script including imports, setup and JIT
compilation. `solver_s` begins immediately before the first call to
`simulate!` and includes compilation in the solver and summary callback.
The launcher's final `exit` event separately measures remote process wall time
including input retrieval. `rss_bytes` is the Julia process high-water mark.
An incomplete history is a partial run even if its last row is a valid report.
A full run has a `complete` event at day 2,000 and exit code zero.
