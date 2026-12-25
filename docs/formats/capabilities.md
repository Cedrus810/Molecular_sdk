# Format capabilities

Status date: 2026-12-25

This table lists only capabilities with implementation or direct probe evidence.
An absent adapter is not the same as an unsupported format in the final product.

> **Known gaps (2026-12-25):** CMAP, virtual sites, and GROMACS position restraints
> are rejected; GROMACS files cannot yet be written. See section 5 of
> [`current-progress.md`](../reports/current-progress.md).

| Format | Read | Write | Streaming | Random access | Partial read | Append | Compression | Evidence |
|---|---|---|---|---|---|---|---|---|
| XYZ | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API and CLI tests |
| PDB | Yes | Yes | Yes, fixed particle metadata | No | No | No | No | Rust API and CLI tests; declared subset below |
| GRO | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API and CLI tests; fixed-column subset below |
| XTC | Yes | Yes | Yes, fixed particle count | No | No | No | Yes, lossy | Rust API/CLI tests and chemfiles/xdrfile interoperability |
| H5MD | Yes | Yes | Yes, fixed particle count | No | No | No | Yes | Rust API/CLI tests and libhdf5 H5MD-domain interoperability |
| GROMACS top/itp | Yes | No | No | No | No | No | No | Rust API tests; declared M03 subset below |
| GROMACS MDP | Yes | No | No | No | No | No | No | Rust API tests; declared settings subset below |
| OpenMM System XML | Yes | Yes | No | No | No | No | No | Rust API tests and real OpenMM writer readback; declared M04 subset below |
| AMBER prmtop | Yes | Yes | No | No | No | No | No | Rust API tests; declared M05 subset below |
| AMBER inpcrd | Yes | Yes | No | No | No | No | No | Rust API tests; declared M05 subset below |

## P2 domain model

The `mol-model` crate is a domain IR rather than a file-format adapter.

- Topology represents bonds, angles, proper/improper dihedrals, exclusions,
  exception pairs, constraints, and virtual-site parent lists.
- Validation checks IDs, atom references, duplicate terms, exclusion/exception
  conflicts, constraint parameters, and virtual-site dependency cycles.
- Hamiltonian stores explicit harmonic bond/angle, periodic dihedral, LJ126,
  and Coulomb terms with atom order, units, and source strings.
- Ordinary nonbonded interactions are stored as per-atom charges and types with a
  type-pair LJ table; only exceptions are explicit terms.
- Reference evaluation computes analytic energies and forces, optionally with a
  periodic cell and a plain or reaction-field cutoff. Switching and PME are not
  evaluated.
- GROMACS has a declared reader subset; OpenMM and AMBER have declared
  reader/writer subsets. CHARMM and LAMMPS adapters are not implemented yet.

See [`reports/v0.1/p2-model.md`](../reports/v0.1/p2-model.md) for formulas,
test evidence, and limitations.

## P3 Selection DSL v1 and System Slice

- `mol-ops::Selection` parses and evaluates `name`, `element`, and `resid`
  predicates with `==`/`!=`, `not`/`and`/`or`, and parentheses.
- `name` and `element` support `*`/`?` wildcards; element matching is ASCII
  case-insensitive. `resid` matches residue source numbers as `i32`.
- Missing fields error by default with atom/field line-column diagnostics;
  `MissingFieldPolicy::Skip` treats them as non-matches.
- Unknown vocabulary such as `protein`, wrong value types, malformed strings,
  and trailing tokens are rejected. Results preserve structure atom order.
- Selection is an in-memory API only; CLI selection parameters are not implemented.
- E02 `SystemSlicer` remaps an ordered atom selection through structure,
  topology, Hamiltonian, optional cell, and optional frame data. It exposes
  dense atom/residue/chain mappings and classified dropped-term counts.
- `BoundaryPolicy::RequireComplete` is the default and rejects crossing bonded
  terms or constraints. `DropCrossingTerms` explicitly permits and reports those
  losses. Exclusions, exceptions, and nonbonded terms involving removed atoms are
  always dropped; selected virtual sites always require all parents.
- The operation is an in-memory API only. CLI selection parameters and file
  export workflows are not implemented.
- See [`reports/v0.1/slice.md`](../reports/v0.1/slice.md) and
  [`decisions/008-system-slicing.md`](../decisions/008-system-slicing.md).
- See [`reports/v0.1/selection.md`](../reports/v0.1/selection.md) and
  [`decisions/007-selection-dsl.md`](../decisions/007-selection-dsl.md).

## P2 conversion planner

- `mol-convert::ConversionPlanner` assesses GROMACS, OpenMM System XML, and
  AMBER prmtop/inpcrd targets without reading or writing files.
- Plans report atom/term mappings, unit conversions, field losses, alternatives,
  stable warning/blocker codes, and deterministic summary counts.
- The default policy approves no losses. Unknown boundary/electrostatics,
  unapproved losses, invalid masses, missing periodic cells/cutoffs, and
  inconsistent settings block the plan.
- Approved losses produce `ReadyWithApprovedLosses` and `Approximate`
  equivalence. Semantic readiness is separate from writer availability:
  OpenMM and AMBER have writers, while GROMACS does not.
- `ConversionRequest.coordinates_preserved_separately` suppresses the OpenMM
  coordinate loss when a separate coordinate file is written.
- See [`reports/v0.1/conversion-planner.md`](../reports/v0.1/conversion-planner.md)
  and [`decisions/005-conversion-planner.md`](../decisions/005-conversion-planner.md).

## M07 independent engine validation

- `cargo xtask validate-engines` computes SDK reference energies/forces for
  fixed AMBER, GROMACS, and OpenMM fixtures and compares them with native tools
  when `sander`/`pmemd`, `gmx`, or an OpenMM installation is available.
- Reports are written as JSON and Markdown with tool paths/versions, commands,
  fixture hashes, reference/external values, errors, skipped reasons, and
  untested ranges.
- Energy and force tolerances are frozen at `1e-3 + 1e-5 * abs(reference)` and
  `1e-3 + 1e-4 * abs(reference)`, respectively. Non-finite values and force
  length mismatches fail comparison.
- Missing tools produce skipped cases and a successful report unless
  `--require-all` is set. Eight cases pass against real engines, including two
  OpenMM writer readback cases and one AMBER → OpenMM conversion case; remaining
  conversion directions, PME, switching, and constraints are untested.
- See [`reports/v0.1/independent-validation.md`](../reports/v0.1/independent-validation.md)
  and [`decisions/006-independent-validation.md`](../decisions/006-independent-validation.md).

## GROMACS topology declared subset

- Reads controlled `.top`/`.itp` include graphs with object-like macros,
  `#ifdef`/`#ifndef` conditionals, comments, and line continuations.
- Include paths must remain under caller-approved roots; depth, file count,
  expanded size, atom count, and exception plus type-pair count are bounded.
- Looks up omitted parameters in the bond, angle, dihedral, and constraint type
  tables with the `grompp` rules, and reads SETTLE waters as constraints.
- Supports defaults, atom types, molecule types, atoms, harmonic bonds/angles,
  proper/improper periodic dihedrals, constraints, exclusions, 1-4 pairs,
  pair types, nonbonded overrides, and system molecule instantiation.
- Combination rules 1/2/3 are mapped to C6/C12 geometric,
  Lorentz–Berthelot, and geometric sigma/epsilon behavior.
- Expands local molecule indexes into global `Structure`, `Topology`, and
  explicit `Hamiltonian` terms. Multiple dihedral potentials on one geometric
  quadruple remain separate Hamiltonian terms.
- Unknown sections/functions, free-energy B-state columns, and
  unsupported virtual-site construction semantics are rejected.
- This is a non-streaming reader; no GROMACS writer or CLI trajectory path is
  implemented.

## GROMACS MDP declared subset

- Maps unambiguous `pbc`, `coulombtype`, `rvdw`/`rcoulomb`,
  `vdw-modifier`, `coulomb-modifier`, `rvdw-switch`, `epsilon-r`, and
  `epsilon-rf` values into `SimulationSettings`. Omitted modifiers use the
  GROMACS default `Potential-shift`; zero dielectric values mean infinity.
- Conflicting LJ/electrostatic cutoffs produce a warning and no inferred
  single cutoff. Invalid switch distances and unsupported values are rejected.
- PME, long-range dispersion corrections, and constraint algorithms are not
  evaluated; they remain metadata or warnings.

See [`reports/v0.1/gromacs.md`](../reports/v0.1/gromacs.md) and
[`decisions/002-gromacs-subset.md`](../decisions/002-gromacs-subset.md).

## OpenMM System XML declared subset

- Reads serialized `System` XML with `roxmltree`; `ForceField` template XML is
  rejected explicitly.
- Maps particles, constraints, harmonic bonds/angles, periodic torsions, and
  standard NonbondedForce methods 0/1/2/4 into the P2 IR.
- Ordinary nonbonded pairs use Lorentz–Berthelot mixing; exceptions preserve
  explicit charge product and LJ sigma/epsilon overrides.
- Accepts `CMMotionRemover` as a known non-potential force with a warning;
  unknown Force types, virtual sites, parameter offsets, unknown elements, and
  duplicate sections are rejected.
- Input, atom, force, term, and exception plus type-pair counts are bounded.
- `OpenMMSystemWriter::write_path` writes the same declared subset with complete
  Force attributes, deterministic shortest-roundtrip floats, explicit exceptions,
  and strict rejection of NBFIX/plain-cutoff/force-switch/potential-shift/virtual-site
  systems.
- This is non-streaming I/O; custom-force support, PME evaluation, and constraint
  solving are not implemented.

See [`reports/v0.1/openmm.md`](../reports/v0.1/openmm.md) and
[`decisions/003-openmm-system-subset.md`](../decisions/003-openmm-system-subset.md).

## System conversion execution

- `molecular_sdk::load_system` loads AMBER, OpenMM, and GROMACS system inputs into
  the common structure/topology/Hamiltonian/cell/frame representation.
- `molecular_sdk::prepare_conversion` applies the strict planner and only returns
  an executable plan when all losses are approved and the target writer exists.
- `molecular_sdk::write_prepared_system` currently executes OpenMM System XML
  output, with optional GRO coordinates.
- `mol convert` routes `.prmtop`/`.parm7`, `.xml`, and `.top`/`.itp` system inputs,
  supports `--coordinates`, `--output-coordinates`, `--mdp`, `--include-dir`,
  `--allow-loss`, and OpenMM method/cutoff options, and writes full plan reports.
- Blocked plans create no output files. Multi-file outputs are staged before
  commit. Non-periodic AMBER coordinates written to GRO use a reported 2 nm
  non-periodic placeholder box because GRO requires a box record.

## AMBER prmtop/inpcrd declared subset

- Reads modern `%VERSION`/`%FLAG`/`%FORMAT` prmtop topology and ASCII inpcrd
  coordinates; old-style topologies, CMAP, AMOEBA, perturbation, and extra-point
  files are rejected.
- Maps atoms, residues, chains, harmonic bonds/angles, periodic proper/improper
  dihedrals, exclusions, 1–4 exceptions, and LJ126/Coulomb terms into the P2 IR.
- Decodes packed atom indexes; SCEE/SCNB are divisors and become charge/LJ scales
  `1/SCEE` and `1/SCNB`. Multiple dihedral terms remain separate without
  duplicating equivalent 1–4 interactions.
- Converts prmtop energy/length units, charges (`18.2223`), and LJ A/B to
  sigma/epsilon. inpcrd coordinates, velocities, time, and box are mapped to
  internal units.
- `AmberSystemReader` checks particle counts and box agreement. General triclinic
  prmtop boxes require an inpcrd box; input, atom, term, and pair counts are
  bounded.
- `AmberTopologyWriter` writes harmonic bonds/angles, periodic proper/improper
  dihedrals, exclusions, 1–4 exceptions, and LJ A/B coefficients after validating
  the explicit IR. `AmberInpcrdWriter` writes coordinates, optional velocities
  and time, and orthogonal/lower-triangular triclinic boxes.
- The prmtop writer emits orthogonal boxes; triclinic systems use a boxless
  prmtop plus a boxed inpcrd. Names and type labels are limited to four ASCII
  characters. Source strings and provenance lists are regenerated.
- This is a non-streaming reader/writer; no CLI AMBER path, constraint solver,
  CMAP, AMOEBA, 10–12, or PME evaluation is implemented. M07 separately checks
  one small non-periodic system against sander; broader external validation is
  still pending.

See [`reports/v0.1/amber.md`](../reports/v0.1/amber.md) and
[`decisions/004-amber-subset.md`](../decisions/004-amber-subset.md).

## PDB declared subset

- Reads and writes `ATOM`/`HETATM`, `MODEL`/`ENDMDL`, file-level or model-level
  `CRYST1`, and `CONECT` with unspecified bond order.
- Preserves atom serial, name, element when present, residue name/number,
  insertion code, chain identifier, coordinates, and a representable cell.
- A file-level `CRYST1` is inherited by later models that do not repeat it.
- Alternate locations are rejected unless the caller picks a conformer with
  `AltLocPolicy` (CLI `--altloc highest` or a label); every choice is reported.
- Unknown record types, ambiguous `CONECT` serials, velocities, and
  rotated cell orientations that CRYST1 cannot represent are rejected.
- Multi-model output uses explicit `MODEL`/`ENDMDL` records.

## GRO declared subset

- Reads and writes fixed-column residue/atom identifiers, names, coordinates,
  optional velocities, and three- or nine-component boxes.
- Coordinates and box vectors are stored in nm; velocity columns
  are in nm/ps.
- Residue and atom numbers wrap into their five-column fields on write.
- Coordinate, velocity, and box fields that overflow their fixed width are
  rejected. Chain identifiers, insertion codes, and bonds are not representable.

## XTC declared subset

- Reads and writes the classic XTC magic 1995 XDR frame layout: particle count,
  step, physical time, 3×3 box, and coordinates.
- Supports the uncompressed branch for up to nine atoms and the compressed
  coordinate branch for larger systems, including external run-length streams.
- Coordinates use nm and are quantized at the requested precision in steps per
  nm. The CLI default is 1000; the half-step error budget is `0.5 / precision`.
- Writing requires explicit step and physical time. Velocities and forces are
  rejected because XTC cannot represent them.
- XTC stores no particle names or structured metadata. Atom identity is not
  verified from particle count alone.
- The writer emits a valid conservative compressed stream; the reader supports
  the full classic run-length decoding path used by GROMACS/xdrfile.
- The F04 fixture is generated by the independent C helper in
  [`tests/interop/xtc_reference.c`](../../tests/interop/xtc_reference.c). The
  Rust reader matches the C semantic hash for all 100 frames, and the C reader
  validates Rust-written 10-frame slices.

## H5MD declared subset

- Reads and writes H5MD 1.0 files with exactly one particle group and a
  time-dependent `position` element containing `step`, optional `time`, and
  `value[frames, particles, 3]`.
- Supports fixed cuboid/triclinic boxes and time-dependent cuboid/triclinic
  boxes. Box `step`/`time` must match the position time axis.
- Maps `nm`, `um`, `mm`, `m`, and `angstrom` length units to internal nm, and
  `ps`, `ns`, `us`, `ms`, and `s` time units to internal ps. Missing or unknown
  units are rejected rather than guessed.
- Streaming writes append one frame at a time to chunked datasets and use
  Shuffle + Deflate for positions. The writer creates hard links from box
  `edges` to the position `step`/`time` datasets.
- Writing requires an explicit step. Time and cell are optional, but their
  presence and box boundary must remain consistent across frames.
- Multiple particle groups, unknown boundary values, inconsistent time axes,
  malformed shapes, and truncated files are rejected with dataset-path
  diagnostics.
- Particle names, residue/chain metadata, velocities, and forces are outside
  this subset. Velocities and forces are rejected on write to avoid silent
  loss.
- F05 is generated by the independent libhdf5 helper
  [`tests/interop/h5md_domain_reference.c`](../../tests/interop/h5md_domain_reference.c).
  The Rust reader matches the C semantic hash for all four frames, and the C
  reader validates Rust-written 10-frame H5MD slices.

## HDF5 backend probe

`hdf5-no-c` 0.1.3 passed two- and three-dimensional chunk growth, Shuffle +
Deflate, reopen, partial reads, truncated-input rejection, libhdf5 fixture
reading, and `h5dump` interoperability. `hdf5-pure` 0.49.0-rc.1 rejected rank-2
append and is retained only as a negative probe.

See [`decisions/001-hdf5.md`](../decisions/001-hdf5.md).
