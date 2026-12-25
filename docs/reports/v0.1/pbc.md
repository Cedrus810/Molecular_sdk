# PBC geometry implementation report

Date: 2026-12-24  
Status: implemented and locally validated; not a v0.1 release acceptance

## API

`mol_core::Cell` now exposes:

- `fractional_coordinates([f64; 3])`;
- `cartesian_coordinates([f64; 3])`;
- `wrap_position([f64; 3])`;
- `minimum_image([f64; 3])`;
- `minimum_image_between(first, second)`;
- `minimum_image_distance(first, second)`.

Cell vectors remain row vectors in nm. Fractional coordinates follow
`r = f * A`, where `A` is the 3×3 cell matrix.

## Minimum-image guarantee

The algorithm starts from component-wise rounding of the fractional
displacement on periodic axes. For each periodic axis `j`, it uses the
reciprocal vector `b_j` (column `j` of `A^-1`) to bound every lattice offset
that can improve or tie the initial image:

```text
|delta_j - k_j| <= ||initial_residual|| * ||b_j||
```

All integer offsets inside the resulting three-dimensional box are examined.
The search therefore includes the exact shortest image whenever the candidate
count is at most `MAX_MINIMUM_IMAGE_CANDIDATES` (1,000,000). Larger searches are
rejected as unsupported instead of returning an approximate answer.

Non-periodic axes never receive lattice offsets. Unknown periodicity is
rejected. Equal-distance images are resolved deterministically by lexicographic
offset order within floating-point tolerance.

## Validation

```text
cargo test -p mol-core cell::tests    9 tests passed
cargo test --workspace               70 tests passed
cargo clippy --workspace --all-targets -- -D warnings  passed
```

The independent reference test enumerates lattice images over `[-12, 12]^3`
and compares the resulting distance for skewed triclinic cells. Additional
tests cover integer-period invariance, partial periodicity, half-box ties,
non-finite input, degenerate cells, and the candidate-count limit.
