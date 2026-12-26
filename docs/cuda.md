# GPU waterflood solver

This page covers the SPE10 waterflood specialization. For live oil, gas flow and condensation, see the [three-phase CUDA solver](blackoil-cuda.md).

`darcy-cuda` uses the Rust parser, equilibrium initialization, Peaceman connection indices and well controls. Rust builds the grid and algebraic hierarchy, selects timesteps, checks convergence, rolls back failed trials and accumulates production. CUDA C++ kernels and cuBLAS execute the nonlinear assembly, sparse linear algebra and state updates on one GPU. All physical variables, derivatives and linear solves use double precision.

## Applicability

The [SPE10 model 2 deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10/SPE10-MOD02-01.DATA) specifies GAS but has dead oil, zero initial free gas, no dissolved gas and no gas injection. Gas component mass stays zero. Removing its equation leaves oil pressure and water saturation at each active cell.

The specialization checks for a uniform Cartesian FIELD grid with level layers, PVDO, PVTW, SWOF with zero oil-water capillary pressure, no mobile gas, at most 64 oil and 64 saturation rows, positive initial inventories and fixed controls. It supports up to eight wells with separate perforations, one water RESV injector with a BHP ceiling and BHP-controlled oil producers. The general CPU and GPU solvers handle live oil, gas flow, changing controls and the other [documented cases](keywords.md).

## Discretization

Both phases use cell-centered two-point fluxes with harmonic permeability and flow-direction upwinding of surface mobilities. Each component residual is the change in surface inventory divided by timestep plus net outward surface flux, including wells. Oil PVT interpolates inverse formation volume factor and inverse viscosity-volume product. Rock volume and water properties use quadratic compressibility corrections. Saturation derivatives use the active linear interval of SWOF. The Jacobian differentiates accumulation, density and upwind flux on the selected branch. Flow direction and well active sets are recomputed for every Newton iteration.

The injector converts the reservoir rate to a surface target using water properties at the previous accepted hydrocarbon-volume-weighted pressure. A scalar active-set solve finds the common bottom-hole pressure. One extra pressure unknown in the Jacobian couples all injector perforations through a sparse star. Each producer applies its BHP and the scaled Peaceman index. Connections with reversed drawdown close. Well heads lag one step and use the whole well's flowing mixture with local formation volume factors. The general CPU path uses segment mixtures. Neither solver models wellbore storage.

## Pressure and transport

The two component equations are converted to reservoir volumes. An inverse square root of the local total pressure diagonal scales the linear residual norm to reduce the effect of permeability contrast. Each right-preconditioner application reverses this scaling, adds the oil and water rows and applies a pressure V-cycle. The approximate pressure matrix keeps frozen face mobilities, storage and well pressure coupling. Two damped block Jacobi sweeps then correct the coupled residual.

The CPU builds the sparse graph once. Each coarsening combines two passes of weighted pair aggregation. Edge strength is relative to the strongest edge at either endpoint. The device recomputes coarse coefficients by summing edges between aggregates and restricting storage separately. This preserves compressibility in the presence of large transmissibilities. The model 2 hierarchy has 1,094,422 nodes including the injector, then 273,052, 68,112, 16,993, 4,257, 1,081, 290 and 92. The smoother is damped Jacobi with extra sweeps on the last level. Piecewise constant interpolation uses a 1.42 correction factor.

Right-preconditioned GMRES runs six Krylov iterations on the first two Newton corrections and fourteen thereafter, subject to the deck's linear iteration cap and system size. The Krylov basis stays on device. A small Hessenberg matrix returns to the CPU for Givens rotations and back substitution. CUDA Graphs replay the repeated kernel launches. This fixed-work inexact solve relies on direct nonlinear residual checks for acceptance.

## Acceptance and output

After three accepted steps the solver extrapolates the state change into the next initial guess, limited by the previous step length and local variable bounds. Each Newton correction is limited to 2,000 psi and 0.2 saturation units. A failed step retries from the last accepted state at 40% of the step length. The time controller respects the 0.1-day initial step, five-day maximum and all 33 report dates in the model 2 deck.

Each row includes field rates, cumulative surface volumes, well pressures and producer rates. Cumulative production and injection integrate end-of-step rates over accepted substeps only. FPR weights pressure by pressure-adjusted pore volume times oil saturation. The additional columns use the following definitions.

| Column | Meaning |
|---|---|
| `steps`, `cuts` | Accepted and rejected steps through this date |
| `newton`, `linear` | Nonlinear corrections and Krylov iterations including rejected trials |
| `mb` | Largest accepted absolute global component residual times step length divided by total reference pore volume, at most 5e-9 |
| `cnv` | Largest accepted absolute cell component residual converted to reservoir volume, times step length divided by reference cell pore volume, below 0.01 |
| `bad_pv_fraction` | Maximum accepted fraction of pore volume in cells with local error over 0.001, below 0.0001 |
| `oil_error`, `water_error` | Current inventory minus initial inventory plus production minus injection, divided by the initial component inventory |
| `elapsed_s` | Cumulative elapsed seconds inside the executable, measured before writing each row |

The inventory and convergence columns diagnose the numerical solve. The [benchmark](../results/spe10/README.md) separately compares predictions against two other simulators.
