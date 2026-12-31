# Molecular SDK

English | [简体中文](README_zh.md)

**Molecular SDK** is a Rust-native, semantics-preserving data infrastructure for molecular structures, trajectories, topologies, and force fields. A single Rust codebase powers the library API (`molecular-sdk`), the standalone CLI (`mol`), and the C/C++ & DLPack native interface—with no Python or external scientific-computing runtime dependencies.

## Why Molecular SDK

- **Semantics-preserving by default:** Cross-engine conversions between AMBER, GROMACS, and OpenMM go through a strict planner (`mol-convert`) that tracks unit conversions, term mappings, and potential information loss. Lossy operations are blocked unless explicitly approved and are always emitted in machine-readable reports.
- **Validated against real engines:** Energy and force equivalence is continuously checked against native `sander`, `gmx`, and OpenMM across 107 single-point test cases (including all six cross-format conversion directions, PME, LJ switching, virtual sites, CMAP, constraints, and negative controls).
- **Streaming & zero-copy ready:** Constant-memory streaming I/O for trajectories, plus a C ABI, header-only C++17 wrapper, and zero-copy DLPack tensor export for downstream Python/GPU workflows.
- **Pure Rust, single binary:** No C/C++ toolchain or Python environment required to build or run the Rust SDK and `mol` CLI.

---

## Supported Formats

| Category | Formats | Read | Write | Notes |
|---|---|:---:|:---:|---|
| **Structures & Trajectories** | XYZ, PDB, GRO | Yes | Yes | Streaming; XYZ requires explicit `--xyz-unit` |
| | mmCIF | Yes | Yes | Coordinate-structure subset (non-streaming) |
| | XTC, TRR, DCD | Yes | Yes | Streaming binary trajectories (XTC is lossy) |
| | H5MD | Yes | Yes | Pure-Rust HDF5 subset; interoperable with GROMACS & MDAnalysis |
| | AMBER NetCDF (`.nc`, `.ncrst`) | Yes | — | Streaming reader |
| **Simulation Systems** | GROMACS (`.top`, `.itp`, `.mdp`) | Yes | Yes | Declared subset with preprocessor & run settings |
| | OpenMM System XML | Yes | Yes | Declared subset; separate coordinate file supported |
| | AMBER (`prmtop`, `inpcrd`) | Yes | Yes | Declared subset (including CHAMBER read support) |
| | CHARMM (`.psf`, `.crd`, `.prm`, `.str`) | Yes | — | Reader with cross-engine conversion support |
| **Small Molecules** | SDF / MOL (V2000, V3000), MOL2 | Yes | Yes | Streaming per molecule with bond orders & chemistry |
| **Force Fields** | OpenMM ForceField XML, OpenFF SMIRNOFF (`.offxml`) | Yes | — | Template/patch matching & SMARTS-based parameterization |

See [Format Capabilities](docs/formats/capabilities.md) for exact declared subsets, streaming guarantees, and known limitations.

---

## Core Capabilities

- **Core Geometry & PBC (`mol-core`):** Typed IDs and units, validated `Structure` / `Frame` / `Cell`, fractional coordinates, periodic wrapping, and bounded exact minimum-image search for orthogonal and triclinic boxes.
- **Simulation IR (`mol-model`):** Validated topology and explicit Hamiltonian IR (harmonic bonds/angles, periodic & Ryckaert-Bellemans dihedrals, CMAP bicubic splines, position restraints, LJ126, Coulomb, virtual sites, constraints) with analytic reference energy/force evaluation.
- **Strict Conversion (`mol-convert`):** Deterministic planning across GROMACS, OpenMM, and AMBER with unit tracking, blocker codes, and explicit loss approval policies.
- **Force-Field Assignment (`mol-forcefield`):** Residue template/patch matching from OpenMM XML and SMARTS rule assignment from OpenFF `.offxml`, with per-parameter provenance reports.
- **Selection, Editing & Geometry (`mol-ops`):** Typed selection DSL (`protein`, `water`, `backbone`, wildcards, ranges, boolean logic), semantic system slicing with boundary policies, collision-free system merging, whole-molecule reconstruction, trajectory unwrapping, centering, and Kabsch superposition / RMSD.
- **Native Bindings (`mol-capi`, `bindings/`):** C ABI, header-only C++17 wrapper, and read-only zero-copy DLPack export (`float64 [N, 3]`, nm). See [Native Bindings Guide](docs/bindings.md).

---

## Quick Start

### Build

Requires Rust **1.89** or newer:

```bash
cargo build --workspace
cargo test --workspace
```

### CLI (`mol`)

```bash
# Inspect and validate trajectories or structures
mol inspect trajectory.xtc --json
mol validate trajectory.xtc --structure system.gro --json

# Convert between simulation engines with explicit loss approval and report
mol convert system.prmtop --coordinates system.inpcrd \
  -o system.xml --output-coordinates system.gro \
  --allow-loss structural-metadata,bond-orders,dihedral-kind \
  --report convert-report.json

# Slice trajectories or engine systems by frame range and atom selection
mol slice run.xtc --structure system.gro --frames 0:100:10 \
  --select "protein and not name H*" -o protein.xtc

# Merge two engine systems
mol merge solute.prmtop water.prmtop \
  --coordinates solute.inpcrd --coordinates water.inpcrd \
  -o combined.prmtop --output-coordinates combined.inpcrd

# Repair PBC, center, align trajectories, and compute RMSD
mol transform run.xtc --structure system.prmtop --whole --center protein --wrap -o clean.xtc
mol rmsd run.xtc --structure system.prmtop --whole --fit backbone --select "resname LIG"

# Parameterize structures from OpenMM XML or OpenFF SMIRNOFF
mol parameterize input.pdb --forcefield amber14-all.xml -o system.xml
```

Exit codes: `0` success, `2` invalid arguments, `3` invalid input / validation failure, `4` unsupported capability, `5` I/O failure. Output files are written transactionally and are not overwritten by default.

### Rust Library (`molecular-sdk`)

```rust
use molecular_sdk::{
    NewAtom, Selection, SelectionOptions, SliceInput, SliceOptions, Structure, SystemSlicer,
};

fn main() -> molecular_sdk::MolResult<()> {
    let mut structure = Structure::new();
    let atom = structure.add_atom(NewAtom::new("C1").with_element("C"))?;

    let selected = Selection::parse("name == C*")?
        .evaluate(&structure, SelectionOptions::default())?;
    assert_eq!(selected.atoms, vec![atom]);
    Ok(())
}
```

To semantically slice a full simulation system (structure, topology, Hamiltonian, and frame) with consistent atom remapping:

```rust
let result = SystemSlicer::slice(
    &SliceInput {
        structure: &structure,
        topology: &topology,
        hamiltonian: &hamiltonian,
        cell: frame.cell().copied(),
        frame: Some(&frame),
    },
    &selected.atoms,
    SliceOptions::default(), // rejects crossing terms unless BoundaryPolicy::DropCrossingTerms is set
)?;
```

---

## Validation & Quality

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo xtask verify-fixtures
cargo xtask validate-native
cargo xtask validate-engines --output target/engine-validation.json
cargo run --profile fuzz -p xtask -- fuzz --seconds 60
cargo bench -p mol-benches
```

`validate-engines` detects locally installed `gmx`, `sander`/`pmemd`, and OpenMM, reporting unavailable engines honestly as skipped rather than passed.

---

## Workspace Layout

```text
crates/mol-core        IDs, units, elements, structure, frame, cell, PBC, diagnostics
crates/mol-model       Topology, Hamiltonian IR, CMAP, PME metadata, reference evaluator
crates/mol-io          Streaming I/O and format adapters (trajectories, engines, chem, FF)
crates/mol-forcefield  Force-field template/patch and SMIRNOFF SMARTS assignment
crates/mol-convert     Strict cross-engine conversion planner and loss reporting
crates/mol-ops         Selection DSL, system slicing, merging, and PBC/fit geometry
crates/molecular-sdk   Unified public Rust API re-export crate
crates/mol-capi        C ABI and zero-copy DLPack export
crates/mol-cli         Standalone `mol` CLI binary
bindings/              C header (`molecular_sdk.h`) and C++17 wrapper (`molecular_sdk.hpp`)
benches/               Performance benchmarks
xtask/                 Fixture verification, engine validation, fuzzing, and packaging
docs/                  User guides, format capabilities, ADRs, and validation reports
tests/                 Fixtures, C/C++ interoperability tests, and CLI integration tests
```

---

## Documentation

Browse the full documentation index in **[docs/README.md](docs/README.md)** ([中文文档索引](docs/README_zh.md)):

- [Format Capabilities & Subsets](docs/formats/capabilities.md)
- [C/C++ & DLPack Bindings Guide](docs/bindings.md)
- [Architecture & Design Specification](molecular_sdk.md)
- [Architecture Decision Records (ADR 001–020)](docs/README.md#architecture-decision-records)
- [Validation Reports](docs/README.md#validation-reports)
- [Changelog](CHANGELOG.md)

## Acknowledgements

The development of Molecular SDK used large language models made available through StepThesis (阶跃科研助力计划), the research support program of StepFun (阶跃星辰).
