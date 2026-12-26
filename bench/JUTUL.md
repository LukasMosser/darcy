# JutulDarcy reference runs

The Julia environment in `bench/julia` pins Julia package versions for these
runs. Use Julia 1.11.6 with the unmodified OPM decks and include files in
`.data/`. Run the commands from the repository root. The MPI dependency may
initialize a local network interface even for a single Julia process.

```sh
python3 bench/fetch.py
julia --startup-file=no --project=bench/julia -e 'import Pkg; Pkg.instantiate()'
for deck in .data/spe1/SPE1CASE2.DATA .data/spe1/SPE1CASE1.DATA \
            .data/spe1/SPE1CASE2_ACTNUM.DATA .data/spe1/SPE1CASE2_SLGOF.DATA \
            .data/spe1/SPE1CASE2_FAMII.DATA .data/spe1/SPE1CASE2_OILGAS.DATA \
            .data/spe1/SPE1CASE2_NOWELLS.DATA \
            .data/spe3/SPE3CASE1.DATA .data/spe3/SPE3CASE2.DATA \
            .data/spe9/SPE9.DATA .data/spe10/SPE10-MOD01-01.DATA
do
    OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=bench/julia \
        --threads=1 bench/jutul.jl "$deck" 5 results/jutul || exit 1
done
```

The runner is specific to the listed grids and wells. JutulDarcy 0.3.10
uses Jutul 0.4.27 and GeoEnergyIO 1.1.34. It runs the default fully implicit
solver with its own adaptive step selection, tolerances and CPR-preconditioned
BiCGSTAB. The default initial step is one day, the cell convergence tolerance
is 0.001 and the material balance tolerance is 1e-7. Each simulation is
independent and includes re-reading the deck.
The Julia and BLAS thread counts are both one.

## Timing

Each process runs one deck. The JSON files record the hardware, main deck
SHA-256, trial times and iteration counts.

- `cold_script_s` runs from the first line of the Julia script through completion
  of the first simulation. It includes package imports, script compilation and
  JIT work with installed package caches. It excludes launching Julia,
  instantiating the environment and exporting the results. `first_call_s`
  times only the first call to the simulator after imports.
- `warm_s` measures repeated deck parsing and `simulate_data_file`, including
  model construction, simulation, in-memory substep states and summary
  generation. A full garbage collection before each timed call is excluded.
  Allocations and collections during the call count towards the time.
- `solver_s` uses the total simulation time in `Jutul.report_stats` for each
  warm call. The two medians are independent. Julia's own time measurements
  may differ in scope from other solvers. Compare like-for-like metrics on
  identical hardware and thread counts. The host was shared during these runs.
- `peak_rss_bytes` is the process high-water mark through all repetitions,
  including Julia and cached code. Iteration counters and output curves are
  from the final repetition. Attempted steps and iteration counts include
  failed attempts.

## Accuracy

CSV rows contain report dates in elapsed days. Rate vectors are end-of-step
values. Jutul integrates surface totals from **every accepted internal step**
before report-date sampling. Oil and water use STB, gas uses Mscf and rates
are per day. Pressure uses absolute psi. `FPR` is Jutul's mean pressure weighted
by reference pore volume times hydrocarbon saturation. Cell labels use one-based global indices
before ACTNUM compression. The SPE9 water sample at (10,25,15) is cell 8986.
SPE3 dissolved gas ratios use Mscf/STB. The Jutul initializer reports that it
normalizes negative oil saturations in 243 cells in each SPE3 deck. In the
last five years, injection is set to zero. Jutul retains the last flowing
injector pressure in its summary. The [accuracy report](../results/accuracy.md)
separates flowing and zero-rate pressures while keeping both in the overall
well pressure metric.

[GeoEnergyIO skips DRSDT](https://github.com/sintefmath/GeoEnergyIO.jl/blob/v1.1.34/src/InputParser/InputParser.jl#L53). SPE1CASE1 therefore runs with gas redissolution
enabled and is useful only as a diagnostic against SPE1CASE2. Exclude it from
matched-physics comparisons with Jutul. GeoEnergyIO also skips the SPE9
`TUNING` records. Jutul selects its own internal steps and convergence
settings while honoring the input report times. The JSON
`unsupported_keywords` flags these two exceptions in the main file. The
SPE10 `MESSAGES` logging options are ignored as well.

On SPE9, [GeoEnergyIO interpolates the TOPS values at grid nodes](https://github.com/sintefmath/GeoEnergyIO.jl/blob/v1.1.34/src/CornerPointGrid/interface.jl#L172-L203),
producing a continuous dipping layer. [OPM 2024.10 gives each cell a flat top](https://github.com/OPM/opm-common/blob/release/2024.10/final/opm/input/eclipse/EclipseState/Grid/EclipseGrid.cpp#L1014-L1056).
The 52.9 ft change in depth from one column to the next exceeds the
thickness of most layers, so the grids connect different cells. The SPE9
curves characterize the simulators' native deck interpretations. They cannot
isolate the effects of the solver algorithms.

GeoEnergyIO's `EQUALS` parser represents an initially undefined `ACTNUM` as
floating-point values with NaN outside edited boxes. Its grid builder needs a
Boolean array. For SPE1CASE2_ACTNUM the timed driver converts these flags to
Boolean values and assigns unedited cells their default active status. This
leaves 278 active cells. The original deck is unchanged.
