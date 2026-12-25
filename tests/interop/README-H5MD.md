# H5MD domain interoperability

`h5md_domain_reference.c` is an optional development-only helper using libhdf5.
It generates the specification-shaped F05 fixture and reads Rust-written H5MD
files without using the SDK's HDF5 backend.

The helper covers the single-particle-group position subset:

- `/h5md/version = [1, 0]`;
- `/particles/all/position/{step,time,value}`;
- `/particles/all/box/{dimension,boundary,edges}`;
- hard-linked box and position step/time datasets;
- `nm` and `ps` unit attributes;
- variable triclinic boxes and cross-chunk position data.

Run the reproducible check with:

```bash
tests/interop/check_h5md.sh
```

The script verifies the F05 semantic hash, slices 10 XTC frames into H5MD with
the Rust CLI, and validates the result with the independent C reader. Expected
hashes are `4cec8b81b0c51064` for F05 and `4376b21fdeb38f2c` for the 10-frame
Rust-written sample.
