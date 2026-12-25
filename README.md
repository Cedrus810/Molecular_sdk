# Molecular SDK

Molecular SDK is a Rust-native, semantics-preserving data infrastructure for
molecular structures, trajectories, topologies, and force fields. The same Rust
implementation serves the library API and the standalone `mol` CLI. The SDK and
its build tooling do not require Python or native scientific-computing
libraries.

> **Development status — 2026-12-25:** P1 is locally complete, including
> streaming XYZ/PDB/GRO/XTC/H5MD I/O, PBC geometry, CLI workflows, resource
> checks, and release packaging. P2 model and adapter subsets plus the strict
> conversion planner and independent-engine validation harness are implemented.
> GROMACS top/gro/mdp writing and conversion execution across all three system
> formats are also implemented; real-engine acceptance covers all six
> cross-format directions at four configurations each, plus parameter negative
> controls.
> P3 Selection DSL v1 and System Slice are implemented and locally validated.
> This is not a v0.1 or v0.2 release acceptance.

## What is implemented

- **Core model:** typed IDs and units, validated `Structure`, `Frame`, and `Cell`,
  structured diagnostics, fractional coordinates, periodic wrapping, and bounded
  exact minimum-image search for orthogonal and triclinic cells.
- **Trajectory and structure I/O:** streaming readers/writers for XYZ, PDB, GRO,
  XTC, and a pure-Rust H5MD subset.
- **Simulation model:** topology validation, explicit Hamiltonian IR, and
  analytic reference energy/force evaluation for harmonic bonds/angles,
  periodic dihedrals, LJ126, and Coulomb terms.
- **Engine adapters:** declared GROMACS reader subset, OpenMM System XML
  reader/writer subset, and AMBER prmtop/inpcrd reader/writer subset.
- **Conversion planning:** strict GROMACS/OpenMM/AMBER plans with mappings, unit
  changes, explicit loss approvals, alternatives, and stable blocker codes.
- **Conversion execution:** library and `mol convert` support for all six
  cross-format directions, with separate coordinate output and full plan/loss
  reports. AMBER output derives required atom/residue metadata and rejects
  unrepresentable exceptions.
- **Validation tooling:** fixed single-point engine cases, native-tool detection,
  frozen tolerances, and honest skipped reports when engines are unavailable.
- **Selection:** typed `name`, `element`, and `resid` predicates with boolean
  precedence, parentheses, wildcards, missing-field policies, and positioned
  diagnostics.
- **System slicing:** ordered atom remapping across structure, topology,
  Hamiltonian, and frame data, with strict or explicitly lossy boundary handling,
  virtual-site parent protection, and machine-readable mapping/loss reports.

The architecture and staged delivery plan are in
[`molecular_sdk.md`](molecular_sdk.md). Current status and the next work items are
in [`docs/reports/current-progress.md`](docs/reports/current-progress.md).

## Build and test

Rust 1.89 or newer is required.

```bash
cargo build --workspace
cargo test --workspace
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo xtask verify-fixtures
```

Additional checks:

```bash
cargo xtask
cargo xtask validate-engines --output target/engine-validation.json
cargo xtask resource --output target/t10-resource.md
cargo xtask package --output target/package
tests/interop/check_no_python.sh
```

`validate-engines` reports skipped cases when native GROMACS, OpenMM, or AMBER
tools are unavailable. A skipped case is not a numerical-equivalence pass.

## CLI quick start

XYZ has no universal unit convention, so XYZ input and output require an
explicit unit. PDB, GRO, XTC, and H5MD use their format-defined units and do not
take `--xyz-unit`. XTC output is lossy and accepts `--xtc-precision` in
quantization steps per nm.

```bash
cargo run -p mol-cli -- inspect tests/fixtures/tiny.xyz --xyz-unit angstrom --json
cargo run -p mol-cli -- validate tests/fixtures/tiny.xyz --xyz-unit angstrom --json
cargo run -p mol-cli -- slice tests/fixtures/tiny.xyz \
  --frames 0:2:1 --xyz-unit angstrom -o /tmp/sample.xyz --report /tmp/slice.json
cargo run -p mol-cli -- convert /tmp/sample.xyz \
  --xyz-unit angstrom -o /tmp/roundtrip.xyz --json

cargo run -p mol-cli -- inspect tests/fixtures/model.pdb --json
cargo run -p mol-cli -- convert tests/fixtures/model.pdb \
  -o /tmp/model.gro --report /tmp/model-convert.json --json

cargo run -p mol-cli -- validate tests/fixtures/run.xtc \
  --structure tests/fixtures/box.gro --json
cargo run -p mol-cli -- slice tests/fixtures/run.xtc \
  --frames 0:100:10 --xtc-precision 1000 -o /tmp/sample.h5 --report /tmp/sample-h5.json --json
cargo run -p mol-cli -- convert /tmp/sample.h5 \
  -o /tmp/roundtrip.xtc --xtc-precision 1000 --json

cargo run -p mol-cli -- convert tests/fixtures/amber/ala-dipeptide.prmtop \
  --coordinates tests/fixtures/amber/ala-dipeptide.inpcrd \
  -o /tmp/alanine.xml --output-coordinates /tmp/alanine.gro \
  --allow-loss structural-metadata,bond-orders,dihedral-kind \
  --report /tmp/alanine-convert.json --json
```

Exit codes are `0` success, `2` invalid arguments, `3` invalid input or failed
validation, `4` unsupported capability, and `5` file operation failure. Output
files are written transactionally and are not overwritten by default.

## Library quick start

The `molecular-sdk` crate re-exports the workspace domain and operation APIs.
A minimal selection example:

```rust
fn main() -> molecular_sdk::MolResult<()> {
    use molecular_sdk::{NewAtom, Selection, SelectionOptions, Structure};

    let mut structure = Structure::new();
    let atom = structure.add_atom(NewAtom::new("C1").with_element("C"))?;
    let selected = Selection::parse("name == C*")?
        .evaluate(&structure, SelectionOptions::default())?;
    assert_eq!(selected.atoms, vec![atom]);
    Ok(())
}
```

Given an existing structure, topology, Hamiltonian, and frame, a semantic slice
uses the same ordered atom IDs across every component:

```rust
use molecular_sdk::{SliceInput, SliceOptions, SystemSlicer};

let result = SystemSlicer::slice(
    &SliceInput {
        structure: &structure,
        topology: &topology,
        hamiltonian: &hamiltonian,
        cell: frame.cell().copied(),
        frame: Some(&frame),
    },
    &selected.atoms,
    SliceOptions::default(),
)?;
let sliced = result.system;
let mappings = result.report.mappings;
```

`SliceOptions::default()` rejects crossing bonded terms and constraints. Use
`BoundaryPolicy::DropCrossingTerms` only when the resulting losses are
intentional and will be reported.

For topology, Hamiltonian, conversion planning, and engine adapters, start with
these modules and reports:

| Area | Entry point | Evidence |
|---|---|---|
| Core, structures, frames, cells | `mol-core` | [`first-batch.md`](docs/reports/v0.1/first-batch.md) |
| Topology and Hamiltonian IR | `mol-model` | [`p2-model.md`](docs/reports/v0.1/p2-model.md) |
| GROMACS subset | `mol-io::gromacs` | [`gromacs.md`](docs/reports/v0.1/gromacs.md) |
| OpenMM subset | `mol-io::openmm` | [`openmm.md`](docs/reports/v0.1/openmm.md) |
| AMBER subset | `mol-io::amber` | [`amber.md`](docs/reports/v0.1/amber.md) |
| Strict conversion planning | `mol-convert` | [`conversion-planner.md`](docs/reports/v0.1/conversion-planner.md) |
| Independent engine validation | `xtask` | [`independent-validation.md`](docs/reports/v0.1/independent-validation.md) |
| Selection DSL | `mol-ops::Selection` | [`selection.md`](docs/reports/v0.1/selection.md) |
| System slicing | `mol-ops::SystemSlicer` | [`slice.md`](docs/reports/v0.1/slice.md) |

## Current limitations

- H5MD supports one particle group and position/step/time/box only; particle
  names, velocities, forces, and arbitrary metadata are outside the subset.
- XTC is lossy and cannot preserve atom identities, velocities, or forces.
- PDB alternate locations need an explicit choice; GRO
  cannot preserve chains, insertion codes, or bonds.
- Hamiltonian reference evaluation is quadratic in the number of atoms and does
  not apply switching or PME.
- All writers cover only their declared subsets. AMBER output cannot preserve
  constraints, virtual sites, arbitrary 1–4 LJ sigma overrides, or run settings.
- Real-engine comparisons pass for thirty-four cases, covering all six
  conversion directions at four configurations each, plus negative controls for
  1–4 scaling, dihedral phase, and bond force factors. PME, switching, and
  constraints remain untested.
- CMAP, virtual sites, and GROMACS position restraints are rejected. See the
  [gap list](docs/reports/current-progress.md#5-缺口清单2026-12-24-用真实文件和真实引擎核对).
- Selection and System Slice are in-memory APIs only; CLI selection parameters
  and file-export workflows are not implemented.
- The musl static build and macOS/Windows matrix are configured in CI but have
  not been executed locally.

See [`docs/formats/capabilities.md`](docs/formats/capabilities.md) for the exact
declared subsets and [`CHANGELOG.md`](CHANGELOG.md) for delivered changes.

## Repository layout

```text
crates/mol-core        IDs, units, structure, frame, cell, diagnostics
crates/mol-io          streaming interfaces and format adapters
crates/mol-model       topology, Hamiltonian IR, reference evaluation
crates/mol-convert     strict semantic conversion planner
crates/mol-ops         selection and editing operations
crates/molecular-sdk   public re-export entry point
crates/mol-cli         standalone command-line workflows
xtask                  fixture, engine-validation, resource, and package tasks
docs/                  architecture, decisions, capabilities, and reports
tests/                 fixtures, interoperability helpers, and CLI tests
```

## Next steps

1. Complete real-engine comparisons for the remaining four conversion directions.
2. Add CLI selection, E03 Merge, and E04 Geometry.
3. Add the C ABI, C++ wrapper, and DLPack views.

## Acknowledgements

The development of Molecular SDK used large language models made available
through StepThesis (阶跃科研助力计划), the research support program of StepFun
(阶跃星辰).
