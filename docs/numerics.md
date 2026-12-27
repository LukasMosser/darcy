# Numerical method

Darcy uses cell-centered two-point fluxes, first-order backward Euler time integration, and a fully coupled Newton solve. The simulator, sparse solver and deck reader are Rust code with no external libraries. Each run uses one CPU thread and double precision. All calculations use FIELD units.

## Component conservation

Let lowercase `b` denote the reciprocal formation volume factor and `m` the rock pore-volume multiplier. The stored surface volumes per unit of reference pore volume are

```
oil    = m (So bo + Rv Sg bg)
water  = m Sw bw
gas    = m (Sg bg + Rs So bo)
So     = 1 - Sw - Sg
```

The residual for a component is its change in stored volume divided by the step length, plus outward fluxes and net production. Internal face fluxes enter adjacent cells with opposite signs. The model has closed external boundaries.

The oil and gas equations carry both dissolved gas in the oil flux and vaporized oil in the gas flux. Darcy chooses upstream mobility and composition separately by phase, using the difference of phase pressures minus the gravitational head at arithmetic mean density. Capillary pressures follow the deck tables. The pressure gradient in psi per foot is the density in lb/ft³ divided by 144. The gas density conversion accounts for Mscf versus reservoir barrels.

For Cartesian columns, two half-cell resistances determine each transmissibility. A horizontal connection exists wherever two active cell faces overlap in depth. A sweep over neighboring columns finds the overlaps, including connections across different layer indices. On SPE9 this produces 14,950 cross-layer contacts across I faces. Replacing them with same-layer connections changes the production histories considerably.

## State and constitutive laws

Each cell has oil pressure, water saturation and a third variable that changes with phase presence.

| Hydrocarbon phases | Third variable | Transition |
|---|---|---|
| Oil | Solution gas ratio Rs | Excess gas above the dissolution limit appears as a free phase |
| Oil and gas | Gas saturation Sg | Vanishing gas switches to Rs, vanishing oil in wet gas switches to Rv |
| Gas | Vaporized oil ratio Rv | Oil condenses when Rv exceeds saturation |

Saturated Rs and Rv come from PVTO and PVTG. For DRSDT, the upper bound on Rs is the smaller of saturated Rs and the **last accepted** Rs plus the allowed increase during the trial step. A rejected trial cannot change this history. Dead oil uses PVDO and keeps Sg as the third variable. Water remains an inert equation in oil–gas-only decks.

When unrestricted live oil crosses its bubble point in a dry-gas model,
Darcy uses the excess trial solution ratio to estimate free gas. With
inverse formation volume factors `bo` and `bg` frozen at the old Newton
iterate, `r = (Rs_trial - Rs_sat) * bo / bg` estimates `Sg / So`.
The next guess is `Sg = (1 - Sw) * r / (1 + r)`, bounded to limit both
gas and oil saturation changes to 0.2. Wet gas and rate-limited dissolution
keep the previous phase-switch rule. Only the fully converged component
equations determine accepted mass.

The PVT code interpolates inverse formation volume factor and inverse formation volume factor divided by viscosity. PVTO interpolation follows pressure above bubble point, PVTG follows the fraction of saturated Rv. Short branches inherit relative changes in volume factor and viscosity from the next complete branch. Water and rock compressibility use quadratic pressure corrections. Oil relative permeability blends the two oil curves weighted by mobile water saturation above the connate value and gas saturation. The code clamps the saturation curves at their endpoints and extrapolates PVT lines. Stay within the calibrated pressure range.

EQUIL uses midpoint integration of the hydrostatic pressure gradients. It inverts the oil–water capillary curve at the cell center. The supported wet-gas initialization puts all hydrocarbons in gas, with water below the common contact. See [keyword limits](keywords.md) for the exact input assumptions.

## Wells

Vertical Peaceman connections use a default geometric well index or an explicit connection factor. Completions share a well pressure. Darcy solves the active rate constraint for that pressure and includes its derivatives in the perforation blocks. If the target violates a pressure bound, the bound controls the well. Injectors use total reservoir mobility and gas or water formation volume factors. Producers return all mobile components. `WPIMULT` scales connection productivity. For single-region water `RESV` injection, the surface-rate target is the reservoir-volume target times inverse water formation volume factor at the previous accepted hydrocarbon-weighted field pressure.

Wellbore hydrostatic heads use the lagged segment mixture. Darcy closes connections with reversed drawdown and does not model crossflow, friction or surface networks. A zero injection target produces no flow. Its reported pressure is a productivity-weighted estimate at the datum. These choices can change well pressures, especially around control changes.

## Nonlinear and linear solves

Small forward derivatives propagate through each local property calculation. The face assembly uses the two adjacent derivative blocks and differentiates the upstream weights on the selected branch. Before the linear solve, a local change of rows removes the dissolved and vaporized components and scales the residuals to reservoir volumes. This transformation is held fixed within a linearization.

The matrix uses 3×3 block compressed rows. The code orders short grid directions first and computes the ILU(0) pattern and update locations once. Right-preconditioned BiCGSTAB reuses workspace across Newton updates. For a block half-bandwidth of 1–48, a constrained pressure residual stage sums the volume rows, factors the scalar pressure band without pivoting and applies block ILU to the remaining residual. Wider systems default to block ILU alone. A positive `DARCY_AMG_THREADS` selects a [threaded aggregation AMG pressure correction](../results/spe10/amg.md) on wide systems. Numeric coefficients refresh at each linearization. If pressure setup fails, the solver falls back to block ILU. The [three-phase CUDA solver](blackoil-cuda.md) uses graph-colored block DILU alone or after a GPU CPR stage with reduction or aggregation AMG. The [waterflood specialization](cuda.md) uses a two-equation system and its own pressure hierarchy.

Newton limits saturation changes and pressure decreases, switches phases and damps oscillating updates. An unsuccessful solve rolls back the state and retries at 35% of the trial step. Accepted steps grow or shrink according to Newton work and stop at every report boundary. The default limits can be overridden by the supported TUNING records.

For an initial dry-gas injector in unrestricted live oil, the first
attempt uses two continuation iterations when at least four Newton
corrections are allowed. These iterations increase the accumulation
coefficient by factors of 16 and 4, using the same initial masses and
well controls. They count toward the iteration budget. Neither can
advance time or commit a transfer. The solver then uses the requested
step size and the regular convergence tests. Retries use the ordinary
step equations. See the [sector validation](../results/scale/startup/README.md).

## Diagnostics

- `max_cnv` is the largest accepted local volume residual for any component, multiplied by the step length and divided by cell reference pore volume. The default threshold is 1e-4.
- `max_balance` is the maximum accepted absolute global component residual before the local row change, converted with the pore-volume-weighted mean formation volume factor and scaled by step length over total pore volume. The default is 1e-7.
- `inventory_error` records end inventory minus initial inventory plus production minus injection, divided by the largest of initial inventory plus injection, total production or one surface unit. Array order is oil, water, gas. Cumulative quantities include all accepted substeps.
- `linear_iterations` counts BiCGSTAB iterations, including failed trials. An iteration can end after its first correction. The default relative Euclidean residual tolerance is 0.01.
- `FPR` is weighted by reference pore volume times hydrocarbon saturation. With no hydrocarbons, the fallback is total pore-volume weighting. Rates are instantaneous report-end rates.

The implementation follows the public descriptions and table conventions in [OPM's live oil](https://github.com/OPM/opm-common/blob/master/opm/material/fluidsystems/blackoilpvt/LiveOilPvt.cpp), [wet gas](https://github.com/OPM/opm-common/blob/master/opm/material/fluidsystems/blackoilpvt/WetGasPvt.cpp) and [three-phase material law](https://github.com/OPM/opm-common/blob/master/opm/material/fluidmatrixinteractions/EclDefaultMaterial.hpp) sources. Results are numerical comparisons on the stated decks, with no bitwise equivalence guarantee.
