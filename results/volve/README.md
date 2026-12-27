# Volve METRIC saturation and injection replay

This local comparison covers the first 131 of 3,197 days in a reconstructed
Volve case. It measures agreement between simulators. It does not establish
production readiness or agreement with field measurements. No field deck,
restart or connection export is redistributed here.

## Reproduction

The source has family-II saturation tables. A companion converter in the
Rumbal study (revision `e95e0b7`, `bench/volve/dynamic.py`) prepares METRIC
`SWOF` and `SGOF`. Apply the following steps to the **original tables**.

1. Apply Flow 2024.10's default `TOLCRIT` of 1e−6 to the relative
   permeability columns at the original SOF3, SWFN and SGFN knots. Preserve
   the saturation and capillary pressure columns.
2. Find the last immobile SOF3 oil saturation for each displacement.
   The water and gas pivots on the unscaled displacement axes are 0.798025
   and 0.824. The earlier conversion gave 0.824 and 0.85.
3. At the union of the original displacement and reflected oil knots,
   interpolate the corrected curves. Apply the residual permeability edits
   (KRWR 0.6 and KRGR 0.7), preserving the maximum on each curve.
4. Write `TOLCRIT 0 /` in PROPS on the merged deck. The oil permeability
   at water saturation 0.791 is now about 4.66e−7. This positive interpolant
   must survive. Applying the default again shifts the pivot to 0.791.
   Changing just the keyword in an older merged deck is insufficient.

Build with Rust 1.92.0 and `cargo build --locked --release --features metal`
on macOS. With locally prepared inputs, run the following from a fresh
results directory, with the binaries on PATH.

```sh
printf '%s\n' 1 4 7.5 11 21 31 41 51 57 61 66 68.5 71 81 91 101 111 121 125 131 > days.txt
darcy-init VOLVE.DATA --cells initial.csv > init.json
export DARCY_AMG_THREADS=3
for backend in cpu metal; do
    flag=
    if [ "$backend" = metal ]; then flag=--metal; fi
    darcy-history VOLVE.DATA --intervals 14 --endpoints days.txt \
        --endpoint-continuation --completion-history \
        --endpoint-snapshots "$backend-states" $flag > "$backend.json" || exit 1
done
```

Use the original Flow controls and divide the intervals ending at days 11,
71 and 131 into 1/3/3.5/3.5, 5/2.5/2.5 and 4/6 days, respectively. Keep
the remaining dates. The same saved Flow 2024.10 solution was used both
times. Fixed steps, uniform CNV 0.001, relaxed pore-volume fraction 0,
material balance 1e−7, double precision, linear reduction 0.001 and a
45-iteration limit were used. A separate CNV 0.0001 trial failed at day 1
after 60 iterations and was excluded. Darcy kept its defaults of 1e−4 CNV,
1e−7 material balance and 0.01 linear tolerance.

Run Rumbal's `python3 -m bench.volve.flow_compare` for each backend with
`--flow` (case basename), `--grid`, `--initial`, `--schedule`, `--history`,
`--snapshots` and `--output` (cpu or metal). Verify the resulting folders
with `python3 bench/volve/check.py RESULTS` from the Darcy root. The checker
expects the original comparison CSVs, including efficiency-adjusted
completion exports. Flow's nominal rates use the interval efficiency
factor, 0.96 for I-F-4. Darcy rates already include it.

## Observations

Each backend accepted all 20 prescribed steps and recovered two failed
attempts through continuation. There were 183,545 active cells, 4,040
paired completions including 860 I-F-4 records, and 220 extra Flow-only
zero-rate rows at shut P-F-11B. Metal ran 6,214 matrix products with zero
CPU retries on an Apple M1 Pro. Assembly and updates stayed on CPU.

| Peak absolute difference against Flow | Before CPU | Revised CPU | Revised Metal |
|---|---:|---:|---:|
| I-F-4 water rate per completion, Sm³/day | 11.03559 | 0.002204 | 0.002277 |
| I-F-4 water saturation, percentage points | 1.38082 | 0.002045 | 0.002042 |
| Water saturation at (85,49,38), percentage points | 3.40929 | 0.006477 | 0.004219 |
| Grid water saturation, percentage points | 3.40929 | 0.899670 | 0.899669 |
| Grid gas saturation, percentage points | 0.03463 | 0.016834 | 0.016834 |
| Grid pressure, bar | 0.25067 | 0.043296 | 0.010373 |

The largest component ledger drift relative to day 1 was 6.94e−8 on CPU
and 7.90e−8 on Metal. Direct Metal versus CPU peaks were 0.04465 bar and
0.26191 water saturation percentage points. The latter occurs at
(53,28,38) on day 57. Each comparison uses the same cell at the same time.

The remaining grid maximum against Flow occurs at (59,27,43) on day 41.
As oil enters the water-filled cell on day 21, Flow reports Rs 167.06
and a small negative gas saturation, while Darcy gives Rs 128.81 and zero
gas saturation. This changes the density used in the hydrostatic term.
The available exports do not establish a unique correct solution at this
phase boundary. The full schedule and CUDA hardware remain unverified here.

## Follow-up

[Oil entry in water-filled cells](oil-entry.md) compares the reference
with four controlled CPU and Metal replay pairs. It includes a gravity
regression, the component balance at day 41 and the reason the predictor
remains a benchmark experiment.
