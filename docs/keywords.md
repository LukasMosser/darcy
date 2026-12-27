# Deck support

For `darcy-init` and `darcy-history`, see [METRIC corner-point initialization and history through day 3,312](corner-point.md).
The following coverage applies to time stepping with `darcy` and `darcy-cuda`.

The time-dependent solver reads an uppercase, single-region subset of the OPM Flow input format.
Use `FIELD` units throughout. Pressures are psia, lengths are ft, permeabilities
are mD, time is in days, liquid rates are STB/day and gas rates are Mscf/day.
Dissolved gas is measured in Mscf/STB and vaporized oil in STB/Mscf.

## Tested input decks

Run these commands at the repository root to fetch the pinned [OPM test
decks](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586)
and verify their parsed geometry, fluid data and schedule.

```sh
python3 bench/fetch.py
cargo test deck::tests -- --include-ignored
```

| Deck | Active cells | Reports | Distinguishing input |
| --- | ---: | ---: | --- |
| SPE1CASE1 | 300 | 120 | Gas injection with `DRSDT 0` |
| SPE1CASE2 | 300 | 120 | Gas injection with unrestricted dissolution |
| SPE1CASE2_ACTNUM | 278 | 15 | Inactive cells, nonzero capillary pressure and `SWATINIT` |
| SPE1CASE2_FAMII | 300 | 120 | Separate oil and phase relative permeability curves |
| SPE1CASE2_SLGOF | 300 | 120 | Liquid saturation axis |
| SPE1CASE2_NOWELLS | 300 | 5 | Closed reservoir |
| SPE1CASE2_OILGAS | 300 | 36 | Two phases with dissolved gas |
| SPE3CASE1 | 324 | 175 | Wet gas, gas production and ten years of injection |
| SPE3CASE2 | 324 | 175 | Wet gas with a change in injection rate after five years |
| SPE9 | 9,000 | 90 | Water injection, dipping layers and changes to 25 producer targets |
| SPE10-MOD01-01 | 2,000 | 800 | Dead oil, gas injection and 20 completions per well |
| SPE10-MOD02-01 | 1,094,421 | 33 | Four quarter wells and a reservoir-volume water injector |

Model 2 uses a separate download and test, described below. These are input
tests. Numerical convergence, agreement with reference results and elapsed
time are separate checks.

## What the simulator uses

- **Syntax.** Records end in `/`. Tables can span lines. Values support `--`
  comments, single or double quotes, commas, `E` or `D` exponents, `N*value`
  repetitions and `N*` default slots. A standalone `/` ends a list of records.
  `INCLUDE` reads a path relative to the including file. Quote paths containing
  slashes. `PATHS` supports leading `$alias/` substitutions. Recursive includes
  fail. Use trusted inputs since include files are opened with local permissions.
- **Grid.** `DIMENS`, `DX`, `DY`, `DZ`, `TOPS`, `PORO`, `PERMX`, `PERMY`, `PERMZ`
  describe Cartesian cells. Supply all cell arrays in I-fastest order. The first
  layer of `TOPS` suffices for contiguous columns. `ACTNUM` defaults to one.
  Zero porosity deactivates a cell. Positive porosity, including very small
  values, is retained. Active cells need positive permeability. `BOX` and `ENDBOX`
  restrict assignments. `COPY`, `MULTIPLY`, `ADD` and `EQUALS` accept optional
  inclusive I, J and K bounds. The reader limits grid dimensions and repeat
  expansion to 32 million values each.
- **Fluids.** Specify `OIL` and `GAS`, optionally `WATER`. Provide `DENSITY`,
  `ROCK`, `PVDG` for dry gas and `PVTW` for water. For live oil, add `DISGAS` and `PVTO`
  with increasing solution ratios and bubble pressures. The final branch must
  contain undersaturated data. For dead oil, use `PVDO`. Without `WATER`, water
  saturation and mobility stay zero.
- **Saturation functions.** Use `SWOF` with `SGOF` or `SLGOF`. Oil–gas decks
  omit `SWOF`. Alternatively, supply `SWFN`, `SGFN` and `SOF3` together. Darcy
  takes the union of the saturation knots when converting family II tables.
- **Dry-gas initialization.** Use `EQUIL` with an oil-zone datum and cell-center
  initialization, plus `RSVD` and item 7 set to 1 for live oil. The initial
  gas–oil contact must be above all active cell centers. Gas contact capillary
  pressure must be zero. `SWATINIT` values below connate water saturation
  are clamped. Capillary rescaling above connate saturation is unsupported.
  Alternatively provide `PRESSURE`, `SGAS`, `SWAT` for water and `RS` for live oil.
- **Wells.** Define all wells using `WELSPECS` and `COMPDAT` before the first
  report interval. Use open, vertical completions with one diameter, skin and
  connection factor per well. A missing reference depth uses the first
  active completion center. The reader skips inactive completions and rejects
  wells with none left. The default diameter is 1 ft. A positive connection factor
  overrides the geometric well index. `WCONPROD` accepts `ORAT`, `GRAT` and `BHP`.
  `WCONINJE` accepts `RATE` and `BHP` for gas or water and `RESV` for water in
  reservoir bbl/day. Darcy converts this target to surface volume at the
  hydrocarbon pore volume weighted field pressure of the previous accepted
  state. `WAT` is an alias for `WATER`. `WPIMULT` scales the
  productivity of all connections in matching wells. Injection rates can be
  reduced to zero between intervals. Rate controls may also
  specify a BHP bound. Darcy uses 14.7 psia for producers and 100,000 psia for
  injectors when the bound is absent. The drainage radius in `WELSPECS` is
  accepted as metadata. Use exact well names or a trailing wildcard such as
  `'PRODU*'` for a group of wells sharing a prefix.
- **Schedule.** `START` defaults to 1 January 1983. `TSTEP` specifies positive
  report intervals. `DATES` specifies increasing Gregorian dates with an optional
  time of day. A new control applies before the next interval. A single
  `DRSDT` with option `ALL` sets the maximum daily increase in solution ratio.
- **Water aquifers on CPU.** The [analytical aquifer models](aquifers.md)
  support `AQUANCON`, `AQUFETP`, `AQUFLUX`, scheduled flux changes and
  `AQUDIMS` metadata. Signed transfers appear separately from well totals.
- **Timestep and iteration limits.** The reader accepts one `TUNING` keyword
  before the first interval. Record 1 sets the initial, maximum and minimum
  timestep sizes in days. Record 2 must be defaulted. Record 3 sets the
  maximum and minimum Newton iteration counts and the maximum linear iteration
  count. Darcy defaults missing sizes to 1 day, no upper bound and 0.00001
  day. Missing iteration limits default to 15, 0 and 100, respectively.
- **Results.** `BPR`, `BGSAT`, `BWSAT`, `BOSAT`, `BRS` and `BRV` in `SUMMARY` select I, J, K triplets
  for the CSV report. `--blocks` overrides this selection. CSV block identifiers
  are one-based global indices, including inactive cells in the numbering.
  Selecting an inactive block is an error. Other summary selections do not
  alter the fixed field and well columns.

The [three-phase CUDA backend](blackoil-cuda.md) uses the same parser. It requires a fixed well layout, reference depths and flow directions throughout a simulation. Timesteps of 1e-9 days or less are below the supported time resolution.

## SPE3 wet gas

Darcy accepts `VAPOIL` only with `DISGAS`, `WATER`, `PVTO` and `PVTG`.
Each `PVTG` record gives a pressure followed by one or more triples of
vaporized oil ratio, gas formation volume factor and gas viscosity. Pressures
increase between records. Within a record, the vaporized oil ratio decreases
from a positive saturated value. The last record needs undersaturated data.

The initial hydrocarbon phase must be gas throughout the active grid. Both
contacts and the pressure datum coincide below all active cell centers.
Specify zero contact capillary pressures and zero for `EQUIL` items 7–9.
Oil can condense and migrate during the run. The oil–gas capillary pressure
curve must be zero. Wet gas with a mixed initial oil and gas column,
`SWATINIT`, `RSVD`, `DRSDT` or explicit initial state arrays is unsupported.

## SPE10 model 2

Fetch the larger includes with `python3 bench/spe10/fetch.py`. The original
60 × 220 × 85 grid has 27,579 cells with zero porosity. Eleven inactive
completions are omitted. Active completion counts are 82, 83, 84 and 81 for
the producers and 84 for the injector. The producers use a factor of 0.25.
The water injector targets 5,000 reservoir bbl/day with a 10,000 psia limit.

`OLDTRAN` uses Darcy's standard Cartesian transmissibilities. The reader
accepts an empty `CPR` record, `NSTACK` and the `MXWSIT` well-iteration item of
`TUNING` as metadata. Darcy makes its own pressure preconditioning choice
and solves the common well pressure analytically. The [CUDA waterflood solver](cuda.md)
retains the injector pressure in the linearized system to preserve sparse
coupling across layers. See [model 2 histories](../results/spe10/README.md)
for the 2,000-day schedules.

The [model 2 pressure test](../results/spe10/amg.md) checks the input,
builds a scalar operator on all active cells and exercises the CPU algebraic
multigrid preconditioner. It includes the command to reproduce the timings.

## Limits

Section markers, `TITLE`, `ECHO`, `NOECHO`, `UNIFIN`, `UNIFOUT`, `INIT`,
`WELLDIMS`, `GRIDFILE`, `MESSAGES`, `RPTSCHED` and `RPTRST` are accepted as
metadata. The FIELD drivers write CSV. The separate METRIC history
driver supports [Eclipse UNRST exchange](restart.md#eclipse-restart-exchange).
`EQLDIMS`, `TABDIMS`, `NUMRES`, `REGDIMS` and `GRIDOPTS` accept only the
single-region or default options needed here. Solver tolerances follow
Darcy's own settings.

Unsupported simulation keywords outside the summary section produce an error.
Examples include solvents, thermal models, corner-point
geometry, numerical aquifers, multiple PVT regions, multisegment wells, group controls
and well shut-ins. SPE5 is outside this coverage.
