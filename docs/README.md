# Molecular SDK Documentation

English | [简体中文](README_zh.md)

This index organizes the user guides, format specifications, Architecture Decision Records (ADRs), and validation evidence for Molecular SDK.

## User Guides & References

- [Project Overview & Quick Start](../README.md)
- [Format Capabilities & Declared Subsets](formats/capabilities.md) — exact read/write support, streaming guarantees, and known limitations for every format.
- [C/C++ & DLPack Native Bindings](bindings.md) — C ABI, header-only C++17 wrapper, and zero-copy DLPack integration.
- [Architecture & Design Specification](../molecular_sdk.md) — system architecture, domain model principles, and design invariants.
- [Changelog](../CHANGELOG.md) — release and feature history.

## Architecture Decision Records

| ADR | Topic |
|---|---|
| [001](decisions/001-hdf5.md) | Pure-Rust HDF5 / H5MD subset |
| [002](decisions/002-gromacs-subset.md) | GROMACS topology & MDP subset |
| [003](decisions/003-openmm-system-subset.md) | OpenMM System XML subset |
| [004](decisions/004-amber-subset.md) | AMBER `prmtop`/`inpcrd` subset |
| [005](decisions/005-conversion-planner.md) | Strict cross-engine conversion planner |
| [006](decisions/006-independent-validation.md) | Independent real-engine validation harness |
| [007](decisions/007-selection-dsl.md) | Typed atom selection DSL |
| [008](decisions/008-system-slicing.md) | Semantic system slicing & boundary policies |
| [009](decisions/009-pairwise-nonbonded.md) | Pairwise nonbonded representation |
| [010](decisions/010-merge-and-geometry.md) | System merging & PBC/trajectory geometry |
| [011](decisions/011-native-interface.md) | C ABI, C++17 wrapper & DLPack |
| [012](decisions/012-mmcif-coordinate-subset.md) | mmCIF coordinate-structure subset |
| [013](decisions/013-amber-netcdf.md) | AMBER NetCDF trajectory reader |
| [014](decisions/014-charmm.md) | CHARMM PSF/CRD/prm/str support |
| [015](decisions/015-force-field-assignment.md) | Force-field template/patch assignment |
| [016](decisions/016-mol2-and-sdf.md) | MOL2 & SDF small-molecule formats |
| [017](decisions/017-environment-matching.md) | SMARTS environment matching |
| [018](decisions/018-rb-and-position-restraints.md) | Ryckaert-Bellemans dihedrals & position restraints |
| [019](decisions/019-h5md-fields.md) | H5MD extended fields |
| [020](decisions/020-local-frame-sites.md) | Local-frame virtual sites |

## Validation Reports

Evidence from unit, property, fuzz, interoperability, and independent-engine tests (under `docs/reports/v0.1/`):

- **Core & Geometry:** [first-batch.md](reports/v0.1/first-batch.md), [pbc.md](reports/v0.1/pbc.md), [selection.md](reports/v0.1/selection.md), [slice.md](reports/v0.1/slice.md), [editing.md](reports/v0.1/editing.md)
- **Simulation Model & Physics:** [p2-model.md](reports/v0.1/p2-model.md), [constraints.md](reports/v0.1/constraints.md), [pme.md](reports/v0.1/pme.md), [improper-reordering.md](reports/v0.1/improper-reordering.md)
- **Engine & Format Adapters:** [amber.md](reports/v0.1/amber.md), [gromacs.md](reports/v0.1/gromacs.md), [openmm.md](reports/v0.1/openmm.md), [charmm.md](reports/v0.1/charmm.md), [h5md.md](reports/v0.1/h5md.md), [mmcif.md](reports/v0.1/mmcif.md), [netcdf.md](reports/v0.1/netcdf.md), [mol2-sdf.md](reports/v0.1/mol2-sdf.md)
- **Force Fields & Conversion:** [forcefield.md](reports/v0.1/forcefield.md), [smirnoff.md](reports/v0.1/smirnoff.md), [conversion-planner.md](reports/v0.1/conversion-planner.md), [conversion-execution.md](reports/v0.1/conversion-execution.md), [independent-validation.md](reports/v0.1/independent-validation.md)
- **Native Interface, Fuzzing & Resources:** [native.md](reports/v0.1/native.md), [fuzzing.md](reports/v0.1/fuzzing.md), [t10.md](reports/v0.1/t10.md)

## Development Notes & Plans

Internal engineering progress logs and planning documents:

- [Current Progress](reports/current-progress.md)
- [Plans Directory](plans/)
