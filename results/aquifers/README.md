# FIELD water aquifers against OPM Flow 2024.10

Darcy and Flow agreed on **48 of 48 values** at the precision of Flow's
binary32 summary. Each solver took six one-day steps per case. The table
shows the largest absolute difference across all six dates before
rounding Darcy's CSV values to binary32.

| Aquifer | Cell pressure BPR (psi) | Tank pressure AAQP (psi) | Influx AAQR (STB/day) | Net volume AAQT (STB) |
|---|---:|---:|---:|---:|
| AQUFETP | 0.00011831 | 0.00011387 | 0.000002823 | 0.000006920 |
| AQUFLUX | 0.00011129 | 0 | 0 | 0 |

Both decks use the same water-filled [test cell](../../tests/aquifer.DATA)
and one exterior X− connection. The [generator](../../bench/aquifers/compare.py)
separates keywords and data, adds start date, defaults for table sizes and
output requests, and uses a strictly decreasing PVDO volume factor as
required by Flow. Oil saturation remains zero. Daily reports replace
the original 1, 2 and 3 day intervals so that timestep differences do
not change the Fetkovich response.

The finite tank supplied 194.02615 STB by day six. For the prescribed
flux, 0.02 STB/(day ft²) across 500 ft² supplied 60 STB. The zero AAQP
for AQUFLUX is a placeholder. These cases cover single-contact influx
on the FIELD CPU path. They do not exercise multiple contacts, reverse
flow, schedule changes or CUDA.

The [Darcy records](darcy.json) came from a Rust 1.92 release build
of [the measured solver](https://github.com/LukasMosser/darcy/commit/b177e7b904bb69143b0c32085322fba587130d65)
with CNV and material balance tolerances of 1e−12. The [Flow records](flow.json)
use Debian package 2024.10+ds-6, one thread, a one-day cap and strict
and relaxed tolerances of 1e−10. The archives retain input hashes and
step counts. This is an accuracy comparison with no runtime ranking.

## Reproduce

From the repository root, verify the archive offline or check a fresh build.

```sh
python3 bench/aquifers/compare.py
python3 -m unittest discover -s bench/aquifers
cargo build --release --locked --bin darcy
python3 bench/aquifers/compare.py --binary target/release/darcy
```

Add `--write` to the last command to replace the Darcy archive after a
successful comparison. To regenerate Flow's reference, `modal run bench/aquifers/flow.py`
uses one paid CPU worker with a 90-second timeout and no retries.
