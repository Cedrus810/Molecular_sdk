# XTC interoperability

`xtc_reference.c` is an optional development-only helper around the
[chemfiles/xdrfile](https://github.com/chemfiles/xdrfile) implementation. It can:

- regenerate `tests/fixtures/run.xtc` deterministically;
- inspect frame count, step, time, coordinates, and a semantic FNV-1a hash;
- read XTC files written by the Rust SDK.

The helper is not part of the default build and introduces no native dependency
into `mol-io` or `mol-cli`.

## Run

```bash
tests/interop/check_xtc.sh /path/to/chemfiles/xdrfile
```

The script compiles the helper with the reference C sources, verifies that F04
regenerates byte-for-byte, slices 10 frames with the Rust CLI, and checks the
C-reader output for frame 9 and the complete 10-frame hash.

Expected output:

```text
selected=9 step=4500 time=9 x0=0.190000013 y0=0.245000005 z0=0.278000027
frames=10 hash=c2dd5796db297df4
```

The full 100-frame reference fixture has semantic hash
`ff1750f580aabdd3`; the Rust reader asserts the same value in its unit test.

## OpenMM single-point helper

`openmm_single_point.cpp` is an optional development-only helper that loads a
serialized OpenMM `System`, reads fixed coordinates in nm, and writes the
potential energy and forces as JSON. It is compiled by
`cargo xtask validate-engines` only when an OpenMM installation is found through `OPENMM_DIR` or `PATH`.

The helper is not part of the default SDK build and introduces no OpenMM link
dependency into the Rust libraries. Missing OpenMM, GROMACS, or AMBER tools are
reported as skipped cases; `--require-all` makes those skips fail the command.
