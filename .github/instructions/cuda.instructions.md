---
applyTo: "cuda/**,src/blackoil/linear/**"
---
Check Rust repr(C) and CUDA layouts together, including field alignment and lifetimes. Check launch error propagation, ownership on early returns and rollback of device state after a rejected timestep. Distinguish compile-only validation from an actual GPU run. A well with a zero target may still exchange fluids internally.
