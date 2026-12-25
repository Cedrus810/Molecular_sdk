# First-batch implementation report

Date: 2026-12-23  
Status: implemented and locally validated; not a v0.1 release acceptance

## Delivered

- Cargo workspace with `mol-core`, `mol-io`, `molecular-sdk`, `mol-cli`, and
  Rust `xtask`.
- MIT license, lockfile, README, CI, fixture manifest, and shared tests.
- Unit-aware scalar types, strong IDs, diagnostics, `Structure`, `Frame`, and
  `Cell` with invariant validation.
- Object-safe trajectory reader/writer traits and bounded format detection.
- XYZ multi-frame reader/writer with explicit units, short-read support,
  truncation diagnostics, metadata preservation, and reusable buffers.
- CLI `inspect`, `validate`, `slice`, and XYZ `convert` with JSON reports,
  stable exit codes, temporary-file commits, and default no-overwrite behavior.
- Pure-Rust HDF5 backend selection and reproducible interoperability probes.

## Validation

Environment: Linux x86_64, Rust 1.100.1, Cargo 1.100.1.

```text
cargo fmt --all -- --check                 passed
cargo build --workspace                   passed
cargo test --workspace                    33 tests passed
cargo clippy --workspace --all-targets
  -- -D warnings                         passed
cargo xtask                              passed
```

The 33 tests comprise 13 core tests, 13 I/O tests, 1 CLI unit test, and 6 CLI
integration tests. The long-stream regression processes 100,000 generated XYZ
frames while keeping the same coordinate allocation.

Manual CLI smoke passed for:

```bash
mol inspect tests/fixtures/tiny.xyz --xyz-unit angstrom --json
mol validate tests/fixtures/tiny.xyz --xyz-unit angstrom --json
mol slice tests/fixtures/tiny.xyz --frames 0:2:1 \
  --xyz-unit angstrom -o /tmp/sample.xyz --report /tmp/slice.json
mol convert /tmp/sample.xyz --xyz-unit angstrom -o /tmp/roundtrip.xyz
```

HDF5 probes passed:

```bash
cargo run -p h5probe --bin h5probe_noc
cargo run -p h5probe --bin h5probe
h5dump tests/fixtures/generated/stream_noc.h5
ldd target/debug/h5probe_noc
```

`ldd` showed no `libhdf5` or native scientific-library dependency.

## Not yet validated or implemented

- PDB, GRO, XTC, and H5MD domain adapters.
- Full H5MD specification compliance and an independent H5MD-aware reader.
- Clean build in an environment where Python is absent; no Python executable is
  invoked by the project, but that absence test remains release work.
- musl static CLI, platform matrix, release packaging, benchmarks, and T10.
- F03 and F04 are registered in the fixture manifest but not generated yet.

## Next step

Proceed with the second batch: PDB/GRO adapters, XTC codec, H5MD domain adapter,
and PBC geometry, then run the full T10 release acceptance.
