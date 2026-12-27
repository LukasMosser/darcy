# Metric corner-point initialization and history

`darcy-init` loads a trusted Eclipse-style METRIC deck, builds the grid and
the two-point transmissibility graph, and computes initial pressure, saturation,
composition and component volumes. It stops at `SUMMARY`, `SCHEDULE` or `END`.
The [Norne comparison](../results/norne/README.md) covers this static path.
The [first history interval](#first-history-interval) uses the same METRIC grid. The [Cartesian solvers](keywords.md) retain their FIELD input.
The history driver supports [native checkpoints and Eclipse UNRST exchange](restart.md).

```sh
cargo build --locked --release --bin darcy-init
target/release/darcy-init tests/corner.DATA --cells /tmp/initial.csv --connections /tmp/edges.csv
```

The [six-cell fixture](../tests/corner.DATA) has sloping pillars and a 3 m
fault offset. Its nine connections include two cross-layer contacts. Use
`--grid-only` to skip fluid equilibration. All runs print JSON to standard
output. Both CSV exports are optional. Use separate output files.

## Rust API

```rust
use darcy::corner::{Inventory, Reservoir};

fn initial_oil(path: &str) -> Result<f64, String> {
    let model = Reservoir::read(path)?;
    let state = model.initialize()?;
    let totals = Inventory::sum(&state);
    Ok(totals.liquid_oil + totals.vaporized_oil)
}
```

The [reservoir](../src/corner/mod.rs) owns the static input, grid and connections.
`state[i]` corresponds to `model.grid.cells[i]`. Each active cell holds its
logical index, center, corners, bulk volume and reference pore volume. The
inverse lookup `grid.local[g]` is `usize::MAX` for an inactive cell.

| CSV field | Meaning |
|---|---|
| `global`, `a`, `b` | Zero-based logical indices, I fastest. For zero-based coordinates, g = i + nx (j + ny k). |
| `axis`, `trans` | 0, 1, 2 for I, J, K. One positive coefficient in m³ cP/(bar day) per pair, from the positive face of a to the negative face of b. Faulted neighbors can have b < a. |
| `x`, `y`, `depth` | Arithmetic corner means in the input coordinate system, metres, depth positive down |
| `bulk`, `pv`, `pore_volume` | Bulk, reference pore and pressure-adjusted pore volume in reservoir m³ |
| `eqlnum` | One-based equilibrium region |
| `pressure`, `water_pressure` | Oil and water pressure, bar absolute. Gas pressure equals oil pressure for the supported zero Pcgo curves. |
| `sw`, `sg` | Water and gas saturations. Oil saturation is 1 − sw − sg. |
| `rs`, `rv` | Standard m³ gas per standard m³ oil, and standard m³ oil per standard m³ gas |
| `pcow_scale`, `pcow_max` | Dimensionless multiplier on the scaled water capillary curve and its maximum in bar |
| `oil`, `vaporized_oil`, `water`, `free_gas`, `dissolved_gas` | Standard m³ per cell. The oil column measures liquid-phase oil only. |

## Numerical method

The [reader](../src/corner/input.rs) expands quoted includes, repetitions,
defaults and property edits in input order. `DIMENS` and `SPECGRID` must
agree. The [geometry code](../src/corner/geometry.rs) interpolates each
`ZCORN` depth along its `COORD` pillar. Two-point Gauss quadrature on each
axis integrates the trilinear hexahedron's Jacobian. Multiplication by
`PORO` and `NTG` gives the reference pore volume. The active map excludes
`ACTNUM` zeros and cells below `MINPV` or with zero pore volume.

The [connection builder](../src/corner/connections.rs) intersects lateral
faces along sloping pillars. A single face can meet several layers. The
area vector is accumulated from triangles in local coordinates. Each half
conductance uses the original cell face center, normal permeability and
the projected contact area. Lateral halves include net-to-gross. The
reciprocal sum of half resistances gives pair conductance before unit
conversion and fault, region and vertical multipliers. The implementation
was checked against Flow's [face geometry](https://github.com/OPM/opm-grid/blob/release%2F2024.10%2Ffinal/opm/grid/cpgrid/CpGrid.cpp#L1126-L1238),
[transmissibilities](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/Transmissibility_impl.hpp#L310-L399)
and [pinch handling](https://github.com/OPM/opm-grid/blob/release%2F2024.10%2Ffinal/opm/grid/MinpvProcessor.cpp#L105-L272).

The [initializer](../src/corner/equil.rs) integrates dP/dz = ρg in each
region with fourth-order Runge–Kutta and cubic Hermite interpolation.
For wet gas, oil pressure starts at the gas-oil datum. Water pressure starts at the
water-oil contact. The gas column starts at the gas-oil contact.
`RSVD` supplies dissolved gas subject to saturation limits. Gas in
contact with oil carries saturated vaporized oil. The gas cap uses a
contact-based upper limit on Rv. `SWATINIT` scales the local capillary
curve to the hydrostatic pressure difference where possible. In water-only
cells, pressure follows the water column and endpoint capillarity.

For undersaturated metric oil, the code interpolates inverse formation
volume factors between adjacent Rs branches at the same absolute pressure.
The FIELD solver retains its overpressure interpolation. Pressure-adjusted
pore volume uses the quadratic `ROCK` multiplier. Initial component volumes
include both dissolved gas and vaporized oil. See Flow's
[equilibration implementation](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/equil/InitStateEquil_impl.hpp)
and [material law manager](https://github.com/OPM/opm-common/blob/release%2F2024.10%2Ffinal/opm/material/fluidmatrixinteractions/EclMaterialLawManager.cpp#L151-L221).

## Tested scope

- Use the [pinned Norne input](../bench/norne/inputs.json) as the compatibility
  target. Input is metric, with positive downward depths and full-grid
  arrays. `MAPAXES` is retained as metadata. No map transformation is
  applied. Use one record per line when including trailing annotations.
  `BOX` supports the full grid. `COPY`, `EQUALS`, `ADD` and `MULTIPLY`
  accept one-based inclusive subranges.
- Supported graph options include named `FAULTS` and `MULTFLT`, `MULTZ`,
  all-direction `MULTREGT` based on `FLUXNUM`, and `PINCH` with
  `GAP TOPBOT TOP` or `NOGAP TOPBOT TOP`. NOGAP requires every
  skipped layer to meet the thickness cutoff, including positive-volume
  MINPV removals. The geometric gap must also pass the gap bound.
  A complete `PORV` array overrides geometric pore volumes before MINPV.
  Apply edits to an existing array or specify all active values explicitly.
  Editing an implicit geometric PORV is unsupported.
  Unboxed `MAXVALUE TRANZ` applies to ordinary adjacent K faces only.
  Off-stride connections below 1e−6 in metric
  transmissibility units are dropped. The model requires diagonal
  permeability in grid directions.
- The fluid path requires three phases, `DISGAS`, `PVTO`, dry `PVDG` or wet
  `VAPOIL` with `PVTG`, `PVTW`, `DENSITY`, `ROCK`, `SWOF` and `SGOF`.
  The METRIC `PROPS` keyword `TOLCRIT` sets the dimensionless relative
  permeability cutoff (default 1e−6). Darcy sets tabulated relative
  permeabilities at or below it to zero before finding critical saturations.
  Saturation coordinates, capillary pressure and interpolated mobilities
  retain their values. The CPU, Metal and packed CUDA properties share
  these curves. A deck converter merging family-II curves must apply this
  cutoff at the original knots, then emit `TOLCRIT 0 /` with the merged
  `SWOF` and `SGOF` tables. Otherwise new knots can move the endpoints
  a second time. This path requires nonnegative input permeabilities.
  Wet gas also requires `SWATINIT`.
  Each equilibrium region uses one PVT region. The wet-gas `EQUIL`
  convention places the datum at the gas-oil contact, uses cell-center
  evaluation, one `RSVD` table per region and contact-based Rv.
  [Dry gas](#dry-gas-example) supports an oil or water datum and no
  initial gas cap. Each region needs one depth-dependent `RSVD` table.
  The gas-oil capillary curve must be zero. The supported endpoints have
  SWU = 1, SGL = 0 and SGU = 1 − SWL.
- The initializer retains static metadata for hysteresis, tracers and
  `THPRES`. It does not evaluate displacement, wells, group or history
  controls, or generate a restart file. No CUDA kernels run on this path.

## Dry gas example

The [synthetic four-layer column](../tests/metric_dry.DATA) exercises the
METRIC features used to prepare the Volve history. The original field
deck and its simulation outputs are separate from this example.

~~~sh
cargo run --release --locked --bin darcy-init -- tests/metric_dry.DATA
cargo run --release --locked --bin darcy-history -- tests/metric_dry.DATA --all --completion-history
cargo test --locked --test eclipse metric_dry_gas
~~~

The second layer is 0.2 m thick with 4 m³ of pore space. The 50 m³
minimum removes it. The 0.3 m NOGAP cutoff permits the first and third
layers to communicate. A separate 5 m³ cP/(bar day) cap applies to the
adjacent third and fourth layers. This leaves three cells with 596 m³
of reference pore volume. The water injector adds 0.2 Sm³ over two days.

With `PVDG`, gas pressure, formation volume factor and viscosity are in
bar absolute, reservoir m³/Sm³ and cP. Gas carries no vaporized oil.
Dissolved gas can still leave the oil phase. A datum below the water-oil
contact specifies water pressure. Darcy integrates this pressure to the
contact before starting the oil column. A gas contact above the grid
does not require an extrapolated gas column.

Without `SWATINIT`, capillary pressures must be zero. For a negative
integer ninth `EQUIL` item −n, with 1 ≤ n ≤ 1,000, Darcy takes 2n
equally spaced midpoint samples between the mean top and bottom face
depths. It accumulates pressure and water saturation weighted by slice
thickness before evaluating Rs at cell centre. Face depths use right-handed
corner order for either direction of the J axis. This matters at SWCR,
where a single rounding increment can change the set of mobile upstream
phases used for a default pressure barrier. In this example two of four samples in the third layer
are below the contact, giving Sw = (0.1 + 1)/2 = 0.55. Zero requests
cell-centre evaluation. Darcy rejects positive subdivision counts and
the combination of subdivisions with `SWATINIT`.

Use [native checkpoints](restart.md) with dry gas. Eclipse restart
exchange currently requires wet gas. On macOS, the optional
[Metal backend](metal.md) can run the example. Its hardware regression is

~~~sh
cargo test --release --locked --features metal --test history metal_dry_gas -- --ignored
~~~

<a id="first-history-interval"></a>

## Norne history

The [history solver](../src/corner/history.rs) initializes directly from
the original deck. The default stops after the first `DATES` record on
14 November 1997. Use `--intervals 40` to reproduce the
[winter tracer study](../results/norne/winter/README.md) through 23 March
1999. Use `--all` to simulate the [247 reports through 1 December 2006](../results/norne/full/README.md).
The full schedule spans 3,312 days and declares 36 wells.
The [full-schedule test](../src/corner/wells/tests/full_schedule.rs)
checks the control changes without running the flow solver.

```sh
python3 bench/norne/fetch.py
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 40 --snapshots .data/states
```

Call `darcy::corner::history::simulate(path, &options, &history_options)`
from Rust. `HistoryOptions` selects intervals, backend, snapshots and
optional substep endpoints. `first_interval` remains available for a single
date. The CLI prints JSON for every accepted substep with a `report` flag
on schedule dates. It includes final completions, counters and elapsed
seconds. Use `--cells FILE` for the last state and `--snapshots DIR` for
`day-<days>.csv` at each report. CSV rows contain zero-based global cell
IDs, absolute oil pressure in bar, Sw, Sg, Rs, Rv and the SEA
concentration. Completion coordinates
are one-based. Completion rates use signed standard m³/day with production
positive. Injection rates and totals FGIR, FGIT, FWIR and FWIT are positive.
Component arrays use oil, water, gas order.

### Equations and controls

- The three cell unknowns are oil pressure, Sw and one of Sg, Rs and Rv.
  The [metric properties](../src/corner/properties.rs) differentiate PVT,
  rock compressibility, capillarity and scaled permeability with respect
  to the current variables. Water-filled cells keep Sg as an unknown to
  avoid a singular solution-ratio column. History uses reversible,
  nondirectional three-point scaling (`SCALECRS YES`) and supports Carlson
  relative-permeability hysteresis (`SATOPTS HYSTER`, `EHYSTR` model 0, KR).
  Saturation extrema advance only on accepted steps. The saturated oil
  table requires positive free gas saturation, including when Sg remains
  the primary variable in a water-filled cell.
- When a dry-gas Newton trial crosses below Sg = 0, seed the solution
  ratio with `max(0, Rs_limit + Sg bg / (So bo))`. Here the signed trial
  saturations precede the switch and b denotes inverse formation volume
  factor. This is the trial total gas divided by the trial oil in surface
  units. It gives an incoming oil stream a composition even if the last
  accepted cell held only water. The seed is internal to Newton. Every
  accepted solution must still meet the residual criteria. With wet gas,
  vaporization also enters the oil balance and Darcy retains the cap
  from the last accepted component ratio.
- An omitted `THPRES` value is computed once from equilibrium. Take
  the largest absolute gravity-corrected potential difference on the
  region boundary over phases mobile on the upstream side. Near the
  critical saturation a tiny positive mobility can change this maximum.
  Use explicit values to compare a common set of barriers. An equilibrium
  state is required for the default calculation.
- Each `THPRES` barrier applies to the phase potential difference
  including gravity across its `EQLNUM` pair. Inside the dead band the
  flux and derivative vanish. Outside, subtract the signed threshold.
  Unlisted region pairs have zero threshold. The shared
  [flux assembly](../src/model.rs) uses upstream phase mobility and
  carries solution gas with oil and vaporized oil with gas. At potential
  differences within 1e−10 bar of zero, CPU and GPU select the lower
  active cell index for upwinding to avoid roundoff-dependent Jacobians.
- The [schedule reader](../src/corner/wells/schedule.rs) expands includes
  after `SCHEDULE`. It requires `WELSPECS` and `COMPDAT` records
  with explicit positive connection factors that include direction
  and skin. It does not calculate missing directional factors.
  `COMPORD` accepts `INPUT` to preserve a named well's declaration order
  and `TRACK` to restore the default ordering.
  The deck's `VAPPARS` supersedes the earlier `DRSDT`. An active `DRSDT`
  at the first date is unsupported. The requested prefix defines the union
  of reservoir and well matrix entries once. Controls change at interval
  boundaries and compatible wells retain their accepted pressure and
  segment flows across target changes.
- The default `TRACK` order follows the closest grid column in I and J
  from the wellhead, then from each preceding completion. Vertical distance
  breaks ties. This includes closed connections when determining the path.
  `WELOPEN` selectors retain the input ordinals. A workover can insert a
  new heel before the original toe without changing the pressure datum.
  A repeated `WELSPECS` can explicitly set the reference depth in metres
  with all other specification fields unchanged. It reuses the well and
  restart slot. A datum change invalidates the previous pressure column.
  Review BHP limits when changing depth. The [C-4H experiment](../results/norne/datum/README.md#explicit-pressure-reference-after-recompletion)
  changes that reference only for the stopped interval.
- The [well equations](../src/corner/wells.rs) handle `WCONHIST RESV`
  production and zero-target `ORAT` wells with crossflow. An open history
  producer with all three observed rates zero under `RESV` also has zero
  surface flow. It keeps its RESV control code and all open completions.
  Each segment then uses the adjacent cell's mobility-weighted density
  `sum(rho * kr / mu) / sum(kr / mu)` with signed depth increments.
  A nonzero observed water or gas rate restores voidage control even
  with zero oil production. Observed and
  predicted production convert independently to reservoir volume at
  the previous hydrocarbon-pore-volume-weighted conditions. The solver
  predicts initial hydrostatic heads from inflows, then uses the previous
  accepted segment rates. Zero-rate wells mix inflows and return them
  to lower-pressure cells, conserving each component. A bracketed Newton
  solve eliminates bottom-hole pressure. Differentiating the well constraint
  couples all completed cells in the reservoir matrix.
- `WCONINJE` in `RATE` mode specifies a gas or water target and a positive
  bottom-hole pressure ceiling. When the ceiling binds, the solver holds
  pressure fixed and solves for injection rate. For an active water
  injector, local segment composition sets the phase split but the
  external supply has zero solution ratios for the segment PVT factors.
  This distinction affects hydrostatic heads when the initial predicted
  flows include oil returning through a water injector. With a connected injector
  at zero target the specified phase initially sets the column density.
  Evaluate it at the midpoint of the last accepted pressures bounding each
  segment. With sustained crossflow, flash the signed segment rates from
  the previous accepted step. Above the uppermost connection of a
  stopped water injector, the stagnant column retains the water density.
  For a stopped gas injector with established circulation, use the
  adjacent cell's in-situ density. The common datum
  offset shifts reported BHP without driving flow between completions.
  A change of top completion replaces the adjacent layer. During that
  workover interval the stagnant top column retains the injection phase.
  Subsequent dates use the new path's accepted history. The
  [shut-in study](../results/norne/pressure/README.md) measures the
  remaining sensitivity to reference timestep and well controls.
  The [C-4H reconstruction](../results/norne/datum/README.md#why-the-original-flow-pressure-jumps)
  shows how residual component rates can switch the inferred column
  composition even when opposing completion flows almost cancel.
  After a change of connections, retain the datum pressure and initialize
  each connection pressure from its reservoir cell. C-4H converts to gas
  injection after day 8. B-2H changes from zero ORAT to RESV after day 25.
  D-2H starts producing after day 41 with nine Y-direction connections.
- A pressure limit can preclude any delivery in the specified direction.
  On that Newton iterate the well has zero source and zero Jacobian.
  Re-evaluate the constraint on the next assembly. The change from water
  to gas at C-1H on day 1,883 exercises this case. A pressure-constrained
  well remains distinct from a scheduled shut-in.
- `WCONPROD SHUT` removes a well from the equations while preserving its
  connections. A shut well has zero reported rates, a zero BHP placeholder
  and a `SHUT_<name>` flag. A zero-target `ORAT` well can sustain
  internal crossflow. C-1H opens for water injection after day 252 and
  converts to gas after day 326. Each conversion starts a new well column.
- `WELOPEN` with default selectors changes whole-well status. Explicit
  coordinates and completion number ranges edit individual connections.
  Three explicit zeros select every connection. A repeated `COMPDAT`
  can change the connection factor and reopen just that interval.
  On Norne, `WCONHIST` resumes production on B-4H after day 168 with
  three open connections and on D-4H after day 220 with seven.
  On day 341, C-4H loses every connection. The producers and C-1H
  stay connected with zero targets. Stopped injectors mix and return
  internal flows while reporting zero surface injection. After day 345,
  C-4H reopens through two connections. A zero-to-positive rate change
  starts a new injection column, discarding the prior crossflow heads.
  After day 414, the C-4H workover adds three shallower completions.
  For hydrostatic pressure calculations, columns follow their first
  occurrence and open connections within each column follow increasing
  depth. This fits the vertical legs and short lateral offsets tested here.
  The schedule keeps its original connection numbers for later edits.
  `WRFTPLT` requests are parsed without generating RFT files.

### Group targets and later schedule records

The [METRIC target allocator](../src/corner/wells/schedule/groups.rs)
uses the direct group from `WELSPECS` and the hierarchy from `GRUPTREE`.
Groups without an explicit parent belong to `FIELD`. Cycles are rejected.
Group limits persist through subsequent dates until changed or removed with
`NONE`. These controls are separate from the Cartesian FIELD solver.

* `GCONINJE` in `RATE` mode sets independent water and gas limits in
  standard m³/day. The Norne water limit is 42,000 m³/day from the interval
  ending on day 2,947. The next interval requests 43,809.1 m³/day before
  allocation. The solver applies the cap to the individual water targets.
* `WCONPROD` and `GCONPROD` accept one of `ORAT`, `WRAT`, `GRAT`, `LRAT`
  and `RESV`. Liquid is surface oil plus water. The reservoir target uses
  the predicted stream's voidage in reservoir m³/day. A producer can
  specify a minimum BHP in bar absolute. If that limit binds, the well
  delivers its available rate at fixed pressure. The CPU and CUDA
  assemblies use the corresponding constant-pressure derivative.
* The parser creates provisional targets from the requested rates and
  shares any remaining capacity equally among `GRUP` wells. Before each
  timestep, the solver estimates individual well potentials at the BHP
  limits using the last accepted mobilities and lagged pressure heads.
  For a binding group ceiling, it reserves estimated pressure-limited
  rates first. Other wells receive shares proportional to potential, up
  to their requested rates. Wells under `GRUP` control share the remaining
  capacity by potential. Child groups are evaluated before their parents.
  Local pressure constraints can further reduce rates during Newton.
  The allocation stays fixed during retries, so later BHP shortfalls
  are reconsidered at the next timestep. Explicit guide-rate formulas,
  mixed production bases, reinjection and voidage replacement controls
  remain unsupported. The [six-cell regression](../tests/groups.rs)
  exercises both allocation directions, five production modes and a
  producer pressure limit. CUDA builds also compare the assembled systems.
* `STOP` keeps the well connected with zero surface rate and preserves
  its original target for a later `WELOPEN`. A stopped injector retains
  its phase. A VFP injection table number is checked against the loaded
  tables. Active tubing-head pressure control remains unsupported.
* `WTEST` records for physical or economic closures are retained on the
  well. This solver has no automatic economic or physical closure model.
  Explicit stops and shut-ins stay in force until a schedule change.
  Numeric `RPTRST` modes 0 and 2 set `Interval::restart_requested()`.
  [Native and Eclipse output](restart.md) require explicit output options.

The public Rust function `darcy::corner::read_all_schedule(path, &reservoir)`
returns the dated snapshots. The keyword layouts follow OPM's
[production group](https://github.com/OPM/opm-common/blob/master/opm/input/eclipse/share/keywords/000_Eclipse100/G/GCONPROD),
[injection group](https://github.com/OPM/opm-common/blob/master/opm/input/eclipse/share/keywords/000_Eclipse100/G/GCONINJE),
[production well](https://github.com/OPM/opm-common/blob/master/opm/input/eclipse/share/keywords/000_Eclipse100/W/WCONPROD)
and [well test](https://github.com/OPM/opm-common/blob/master/opm/input/eclipse/share/keywords/000_Eclipse100/W/WTEST)
definitions.

### Passive water tracer

The parser checks `TRACERS`, `TRACER` and zero-valued `TVDPF*` depth
profiles. `WTRACER` sets the surface concentration for a water injector.
The value persists across target changes and applies only to the water
stream. Norne declares seven water tracers. Only SEA is injected through
day 502. C-1H returns to water injection on days 424–439, C-2H starts
after day 441, and C-4H injects water alongside C-2H on days 475–484.
Additional slugs activate HTO, 4FB and S36 on the interval ending on
day 685, S36, 2FB and DFB on the one ending on day 1,025, and TFB on the
one ending on day 1,560. Resetting a source to zero leaves the existing
tracer in the reservoir. Nonzero initial profiles, diffusion, decay and
adsorption are outside this implementation.

The reservoir and tracer use the same gravity correction on each face.
Both backends subtract phase pressures before applying the average-density
head. This avoids rounding two nearly equal heads at full reservoir
pressure, especially on highly conductive gas connections.

On convergence, solve a separate backward Euler transport equation for
the tracer concentration in each cell and the mixed water concentration in
each well. Let `V` be the standard water volume, `c` the concentration,
`q` positive directed water rates, and `s` tracer injected per day.

```text
(V_new[i] + dt Σ_j q[i,j]) c_new[i]
    = V_old[i] c_old[i] + dt (s[i] + Σ_j q[j,i] c_new[j])
```

Water rates use the same gravity, barrier and upwind conventions as
the reservoir. Wells have zero storage. Surface water production contributes
an outgoing rate on the left. Injection uses the realized water rate
after any pressure limit. Mixed tracer can leave a well through several
connections, including during internal crossflow. A rejected black-oil step
never advances the tracer. The [Rust solve](../src/corner/tracer.rs)
uses Gauss-Seidel and the [CUDA solve](../cuda/metric_tracer.cuh) uses
Jacobi. Both iterate on nonnegative residual amounts and check the remaining
mass against the right-hand side. The relative limits are 1e−15 in Rust
and 1e−14 in CUDA.

The JSON includes tracer injection and production rates (`FTIRSEA`,
`FTPRSEA`), totals (`FTITSEA`, `FTPTSEA`), production concentration
(`FTPCSEA`), `sea_in_place`, `sea_max` and `sea_balance_error`. For Norne
the injected concentration is one, so tracer amount represents standard m³
of seawater. Early arrival at producers is sensitive to timestep size.

### Flow tracer comparisons

`--flow-tracers` selects the connection boundary convention in OPM
Flow's [TracerModel](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/TracerModel.hpp#L483-L526).
Every connection injecting water into the reservoir takes its scheduled
concentration, even if the well has zero net water injection. Returning
connections remove tracer. For a producing well only the portion of
that mixture corresponding to net surface water production counts toward
tracer production. Darcy records the remainder in `*_crossflow_loss`.
This convention can remove substantial amounts of tracer at the well.
It leaves the black-oil water balance unchanged.

The check for each species is the absolute value of inventory plus
production plus crossflow loss minus injection minus opening balance,
divided by the greater of one and cumulative injection. An imported
restart may have a nonzero opening balance. For a fresh run it is zero.
The default well treatment recirculates the mixture and has no crossflow
loss. The [study](../results/norne/crossflow/README.md) compares both.

For a diagnostic comparison, add `--audit-tracer HTO` to a fresh CPU
run with `--flow-tracers`. Replace HTO with any declared water tracer.
Darcy solves a second transport equation on the same accepted water
fluxes using the serial Flow 2024.10
[ILU(0) and BiCGSTAB settings](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/GenericTracerModel_impl.hpp#L440-L492).
The default relative residual target for the **concentration increment**
is 0.01. Use `--audit-tolerance 1e-9` for a tighter diagnostic solve.
The value must be finite and strictly between zero and one. If BiCGSTAB
breaks down or reaches 100 iterations, Darcy discards the partial update
and restarts from the original increment equation. It tries at most 256
ILU(0) refinements at the same tolerance, then returns an error with
the simulation day. The audit sets negative concentrations to zero, as in
[Flow's update](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/TracerModel.hpp#L711-L746).
It requires positive water storage in the audited grid. It does not
model phase extinction or dissolved tracers.

The `audit_*` JSON fields record the auxiliary solution separately.
`audit_clipped` is the cumulative increase in cell inventory caused by
clipping. `audit_reduction` is the final relative residual for the step.
`audit_refinements` counts fallback passes on this step.
`audit_linear_defect` sums the signed, pre-clipping mass residual over
all accepted steps. Positive values mean the linear solve created tracer.
`audit_rate_<well>` is the produced tracer rate at a well. Compute the
signed total defect as `audit_inventory + audit_produced + audit_lost
- audit_injected`. This includes linear solution error and clipping.
The audit cannot affect the main tracer balance, completion rates,
timesteps or restart state. Its work is included in transport time.
See the [Norne HTO comparison](../results/norne/transport/README.md).

For an accepted-step audit, `--completion-history` includes the same
completion vectors as the final output at every retained step. Combine
it with `--reports-only` to keep only schedule dates. Each vector uses
one-based IJK and absolute pressure in bar. The [C-4H comparison](../results/norne/datum/README.md)
shows why checking completion pressure in addition to BHP matters.

### Timestep selection

A well constraint can become infeasible during a reservoir Newton
correction. Darcy retries that step from the last accepted state.
The same failure on the initial host assembly is fatal, as are backend
and validation errors.

With CPU or Metal `--endpoints`, the optional `--endpoint-continuation` makes one
extra attempt before halving a failed target. It initializes Newton
using progressively larger implicit timesteps of 1/8, 1/4, 1/2, 3/4 and
finally the full requested step. All five equations use the same
accepted initial inventory and well heads. The intermediate solutions
supply guesses only. They never advance tracer, hysteresis or time.
The entire continuation attempt is bounded by 96 Newton corrections.
The damping factor may decrease to 0.1 during this retry. The ordinary
solve retains its 0.4 floor. The acceptance tolerances stay unchanged.
If it fails, normal cutbacks resume.

The default controller uses the initial step, cap and growth factor in
`TUNING`. It carries its proposal across dates. A short report interval
can clip the actual step without shrinking the next proposal. When the
cap binds, the remaining time is split evenly into the fewest legal steps.
Otherwise, the controller divides the remaining time in half if taking
the proposed step would leave less than half a step.

| Newton corrections in the accepted step | Next step |
|---|---|
| 0–7 | Allow growth up to the deck factor |
| 8–9 | Limit growth to 1.5× |
| 10–12 | Reduce to 80% |
| 13–18 | Halve |

A failed Newton or Krylov solve restores accepted primary variables and
well state, halves the step and suppresses immediate regrowth. Hysteresis
and cumulative production advance only on acceptance. Default CNV, material
balance and relative linear tolerances are 1e-4, 1e-7 and 0.01.
`--max-dt` can reduce the cap. `--legacy-steps` reproduces the former
controller that restarted at the initial step on every date.

When a positive SEA source is scheduled, the independent controller
limits the coupled solve to a quarter day by default. This limit
stays active while the plume moves after injection stops. The global
material balance tolerance tightens to the smaller of 1e−9 and the
user setting. This limits accumulated inventory drift across short steps.

The accepted step supplies two dimensionless changes. The first is
the largest absolute cell concentration change (`sea_max_change`)
divided by 0.06. The second is the largest change in log concentration
across individual producing wells, divided by 0.16. The controller compares
consecutive accepted samples at the same well, adding 1e−12 to concentrations
before taking logs. It drops a sample when water production stops. The first
sample after reopening establishes a fresh baseline. This keeps two opposing
changes at different producers from cancelling each other in the field
average. The controller scales the current step by
the inverse square root of the larger change, limiting the factor to
0.5–1.5. The transport proposal has a 0.125-day floor, subject to the
user cap, Newton restrictions, retries and report boundaries.

`--event-steps` uses the transport cap throughout the first schedule
interval when a previously flowing injector changes to zero target
with open completions. This avoids skipping the transient on a multi-day
step. It uses Newton feedback elsewhere. A closed well, an already
stopped injector or a variable group allocation does not trigger it.
The deck limits, `--max-dt` and retry cuts still apply.

Use `--tracer-max-dt DAYS` to change the transport cap.
`--field-tracer --tracer-max-dt 0.5` reproduces the day-360 controller
with field-average feedback, a retained shutdown sample and 0.04 and
0.12 change targets. `--newton-only` disables tracer feedback.
For the controlled comparison use
`--endpoints results/norne/winter/steps.txt`. These 58 end days come
from the Flow reference. The ordered list must include every requested
date and end at the last one. It replaces the deck's step sizes, including
the cap, while `--max-dt` and convergence failures can still split a step.
The list contains no solution values. It cannot be combined with
`--legacy-steps`, `--newton-only`, `--field-tracer`, `--event-steps` or `--tracer-max-dt`.

### CPU and CUDA options

The CPU block ILU(0) solver can use a pressure AMG stage on wide graphs
via `DARCY_AMG_THREADS`. The paired CPU runs used one thread. Build with
`--features cuda` to enable the following modes. A GPU request fails
explicitly when CUDA is unavailable.

| Flag | Reservoir assembly | Linear solve | Primary updates | Well solves and damping | SEA |
|---|---|---|---|---|---|
| `--gpu-linear` | Rust | CUDA | Rust | Rust | Rust |
| `--gpu-assembly` | CUDA | CUDA | Rust | Rust | Rust |
| `--gpu-host-wells` | CUDA | CUDA | CUDA | Rust | Rust |
| `--gpu-host-tracer` | CUDA | CUDA | CUDA | CUDA | Rust |
| `--gpu` | CUDA | CUDA | CUDA | CUDA | CUDA |
| `--verify-assembly` | Both | CUDA | Both | Both | Both |

Rust prepares the schedule, geometry, field-average conversion conditions,
accepted column heads and saturation history. It supplies controls once per
step attempt. Each CUDA well block solves a scalar pressure or rate equation,
then differentiates the constraint with respect to each completed cell.
The resulting couplings enter the same block matrix as the reservoir fluxes.
BiCGSTAB uses pressure AMG and block DILU.

In `--gpu` mode, the reservoir state, local well solutions, damping history
and linear correction stay on the device between Newton iterations. Rust
checks convergence, controls timesteps, updates accepted history and produces
reports. A retry reloads the accepted state and resets damping and wells.
Verification independently checks the normalized matrix and residual,
BHP limits, heads, completion rates, damping, primaries, phase flags and
tracer concentrations. The JSON exposes execution counts and maximum
scaled errors. The normal timing runs omit the independent CPU evaluation.

The [full-history comparison](../results/norne/full/README.md) includes
unfiltered pressure differences and operating-status mismatches. A scheduled
shut-in, a connected well with a zero target and an automatic stop in a
reference solver have different pressure semantics. The group allocation
described above does not implement a surface network, VFP-based THP controls
or automatic well testing.
