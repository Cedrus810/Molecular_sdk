# Changelog

## Unreleased

### Added

- Rust workspace and public `molecular-sdk` entry point.
- Core IDs, units, diagnostics, structure, frame, and cell models.
- Cell fractional/Cartesian conversion, periodic wrapping, and bounded exact
  minimum-image displacement/distance for orthogonal and triclinic cells.
- Streaming XYZ reader/writer and format detection.
- Streaming PDB and GRO readers/writers with structured text metadata.
- Pure-Rust XTC reader/writer with classic XDR compression and quantization.
- H5MD single-particle-group position adapter with streaming chunked writes,
  unit conversion, fixed/variable boxes, and structured diagnostics.
- CLI `inspect`, `validate`, `slice`, and `convert` across XYZ, PDB, GRO, XTC,
  and H5MD.
- T10 automation for fixture checksums, streaming resource measurement,
  release packaging, and no-Python build/test verification.
- Pure-Rust HDF5 backend probes and ADR selecting `hdf5-no-c`.
- `mol-model` crate with topology validation, Hamiltonian IR, nonbonded rules,
  simulation settings, and analytic reference energy/force evaluation for
  explicit harmonic bond/angle, periodic dihedral, LJ126, and Coulomb terms.
- GROMACS `.top`/`.itp` reader with controlled includes and macros, molecule
  template expansion, exclusions/exceptions, explicit nonbonded materialization,
  combination rules 1/2/3, and a declared MDP settings subset.
- OpenMM serialized `System` XML reader for harmonic bonds/angles, periodic
  torsions, constraints, NonbondedForce methods 0/1/2/4, explicit exceptions,
  and CMMotionRemover warnings.
- `OpenMMSystemWriter` for the declared System XML subset, including complete
  Force attributes, deterministic floats, strict nonbonded/settings validation,
  and real OpenMM readback tests.
- AMBER prmtop/inpcrd readers with packed-index decoding, harmonic bonds/angles,
  periodic proper/improper dihedrals, exclusions, 1–4 SCEE/SCNB scaling,
  LJ A/B conversion, box consistency checks, and velocity/time metadata.
- AMBER prmtop/inpcrd writers with inverse unit conversion, packed indexes,
  explicit 1–4 exceptions, LJ A/B generation, orthogonal/triclinic box handling,
  and rejection of IR settings that cannot be represented.
- `mol-convert` crate with a strict GROMACS/OpenMM/AMBER semantic conversion
  planner, explicit loss approvals, mapping/unit reports, stable blocker codes,
  unknown-setting equivalence rules, and Serde JSON output.
- `molecular-sdk` system conversion execution and `mol convert` routing for AMBER
  prmtop/inpcrd to OpenMM System XML, including optional GRO coordinates, strict
  loss approval, staged multi-file output, and full conversion-plan reports.
- GROMACS top/gro/mdp writing and conversion execution for all six cross-format
  directions, including AMBER target metadata derivation and explicit rejection
  of unrepresentable 1–4 overrides.
- `validate-engines` now covers all six conversion directions with four
  configurations each and thirty-four real-engine cases, including direct
  source-engine/target-engine comparisons and parameter negative controls.
- `cargo xtask validate-engines` with fixed AMBER/GROMACS/OpenMM single-point
  cases, native tool detection, frozen energy/force tolerances, negative
  controls, JSON/Markdown reports, and `--require-all` enforcement.
- `mol-ops` crate with Selection DSL v1: typed AST, lexer/parser, `name`/
  `element`/`resid` predicates, boolean precedence, parentheses, wildcards,
  missing-field policies, versioned vocabulary, and source-positioned errors.
- `mol-ops::SystemSlicer` with ordered atom/residue/chain mappings, semantic
  structure/topology/Hamiltonian/frame rebuilding, strict and explicitly lossy
  boundary policies, virtual-site parent protection, dropped-term reports, and
  JSON-serializable slice reports.

### Changed

- **Breaking:** residue source numbers are `i32`, so negative numbers work in PDB,
  GRO, GROMACS, AMBER, and `resid` selections.
- `StructureBuilder` and `TopologyBuilder` check duplicates in constant time.
  Reading a 48,000-atom OpenMM system takes 0.17 s instead of 5.3 s. The default
  input limits for OpenMM and AMBER files are now 256 MiB.
- PDB alternate locations can be resolved with `AltLocPolicy` or `--altloc`; the
  kept conformer of each residue is reported.
- The GROMACS reader looks up bonded types, including wildcards and function 9
  dihedrals, and reads `[ settles ]`, so expanded `pdb2gmx` topologies load.
- **Breaking:** `Hamiltonian` has a new `pairwise` field holding per-atom charges,
  atom types, and a type-pair LJ table. Readers no longer expand ordinary pairs
  into `terms`, which removes the limit of about 1400 atoms.
- `evaluate_reference_in_cell` evaluates periodic plain-cutoff and reaction-field
  systems. The planner reports type-pair overrides that OpenMM cannot store.
- **Breaking:** `SimulationSettings` now separates `ForceSwitch` from
  `PotentialSwitch`, records LJ and Coulomb potential modifiers independently,
  and stores both inner and reaction-field dielectric constants.
- **Breaking:** `ConversionRequest` adds `coordinates_preserved_separately` so
  callers can preserve coordinates in a separate file without approving an OpenMM
  coordinate loss.
- GROMACS MDP defaults to `Potential-shift` for omitted modifiers, reads
  `epsilon-r` / `epsilon-rf`, and the reference evaluator includes the Verlet
  Coulomb shift constant for exclusions and self interactions.
- GROMACS output lists 1–4 exception pairs in both `[pairs]` and `[exclusions]`
  when using `nrexcl 0`, preventing double counting. F23 SETTLE geometric
  constraints no longer cause a false structure/topology bond mismatch.
- GROMACS GRO output substitutes deterministic atom/residue placeholders when
  the source format (such as OpenMM System XML) has no usable names.
- `validate-engines` locates OpenMM through `OPENMM_DIR` or `PATH`, reads sander
  forces from `forcedump.dat`, and uses valid GROMACS options. F13–F15 were
  corrected so real engines load them; F17/F18 add a tleap-generated system.

### Fixed

- Periodic dihedral angles were offset by 180 degrees.
- AMBER: packed atom indexes were off by one, bond and angle constants lacked the
  factor of two, and 1–4 pairs in the exclusion list were lost. Written prmtop
  files double-counted 1–4 pairs and could not be loaded by sander.
- GROMACS `gen-pairs` no longer adds 1–4 pairs missing from `[ pairs ]`; `*`
  banner lines are skipped, and default options allow the topology's directory.
- GROMACS force switching and OpenMM potential switching are no longer
  conflated. The AMBER planner accepts exception pairs that are a subset of
  proper dihedral 1-4 pairs.
- GRO velocities were scaled by ten on read and write.
- PDB accepts all standard wwPDB records and repeated `CONECT` entries.
- **Migration:** regenerate prmtop files and GRO files with velocities written by
  earlier builds.

### Validation

- 176 workspace tests pass, including 14 Topology/Hamiltonian, 12 GROMACS, 11
  OpenMM, 14 AMBER, 15 conversion-planner, 4 molecular-sdk conversion, 24 CLI,
  3 xtask validation, 9 Selection, and 10 System Slice integration tests.
- Workspace formatting, build, and strict Clippy pass.
- Eight real-engine validation cases pass. OpenMM writer readback matches
  `-55.794249` kJ/mol for alanine dipeptide and `-15427.530149` kJ/mol for the
  solvated system; AMBER → OpenMM conversion execution also matches
  `-55.794249` kJ/mol with maximum force error `3.0e-7`. The GROMACS default
  Coulomb potential-shift regression matches `-5.144051` versus `-2.365339`
  kJ/mol for `None`.
- 100,000-frame XYZ stream retains a constant coordinate allocation.
- libhdf5/HDF5 probe interoperability passes without a native HDF5 runtime
  dependency in the Rust probe binary.
- XTC matches the chemfiles/xdrfile semantic hash for all 100 F04 frames;
  independent C readers validate Rust-written XTC slices.
- H5MD matches the libhdf5 semantic hash for all four F05 frames; an independent
  C H5MD reader validates Rust-written 10-frame slices and XTC round trips.
- Triclinic minimum-image results match independent lattice-image enumeration,
  including skewed cells where component-wise fractional rounding fails.
- The no-Python restricted-PATH build, 143-test suite, strict Clippy, and fixture
  verification pass.
- A 100,000-frame XYZ stream increases peak RSS by about 248 KiB relative to a
  10,000-frame stream, below the 32 MiB budget.
- Release packaging produces a checksummed tar.gz whose binary passes XYZ,
  PDB, GRO, XTC, and H5MD smoke tests.
- Dihedral analytic forces match central finite differences for positive,
  negative, and wrapped-angle configurations; bond, angle, LJ, and Coulomb
  forces also match hand calculations or finite differences.
- GROMACS fixtures F06–F09 pass checksum verification; include escapes, include
  cycles, unsupported functions, pair caps, and MDP conflicts are covered.
- Release packaging includes the GROMACS ADR/report and nested fixtures; all
  packaged checksums and the CLI smoke test pass.
- OpenMM fixture F10 passes checksum verification; ForceField templates, unknown
  forces, Ewald/LJPME, virtual sites, offsets, malformed XML, and safety caps are
  covered by rejection tests.
- Release packaging includes the OpenMM ADR/report and fixture; all packaged
  checksums and the CLI smoke test pass.
- AMBER fixtures F11/F12 pass checksum verification; packed indexes, unit
  conversion, exclusions, 1–4 scaling, malformed input, and safety caps are
  covered by rejection and numerical tests. Writer round trips preserve
  structure, topology, charges, coordinates, velocities, energy, and forces;
  multiple torsions and improper flags are also covered.
- Conversion-planner tests cover strict defaults, explicit approvals,
  unknown-setting blockers, target-specific losses, unit formulas,
  topology classification, deterministic summaries, and JSON round trips.
- Engine-validation fixtures F13–F18 pass checksum verification; comparator
  negative controls and report generation pass.
- Selection tests cover precedence, parentheses, wildcards, case rules,
  quoting/escapes, missing fields, residue source numbers, diagnostics, and
  typed AST spans.
- System Slice tests cover ordered remapping, metadata/topology/Hamiltonian/frame
  preservation, strict and lossy boundary handling, virtual-site safety, empty
  selections, invalid inputs, JSON reports, and exact inverse-permutation
  restoration.

### Known limitations

- H5MD currently supports exactly one particle group and position/step/time/box;
  particle names, structured metadata, velocities, and forces are outside the
  implemented subset.
- XTC is lossy, stores no atom identities, and cannot preserve velocities or
  forces; writing requires explicit step and physical time.
- PDB alternate locations need an explicit choice; non-declared records are rejected;
  GRO cannot preserve chain identifiers, insertion codes, or bonds.
- Hamiltonian reference evaluation is quadratic and does not apply switching or
  PME. The GROMACS reader does not provide a writer or constraint solver; M07 validates one small source case.
- The OpenMM reader/writer covers only the declared System XML subset and does
  not solve constraints; M07 validates source cases and writer readback through
  OpenMM deserialization and numerical comparison.
- The AMBER reader/writer covers only the declared prmtop/inpcrd subset and
  has M07 numerical validation for one small non-periodic system, but lacks
  ParmEd parameter readback and broader external validation.
- Conversion execution currently supports AMBER → OpenMM only; the GROMACS writer
  and remaining conversion directions are pending.
- Independent engine comparisons pass for eight cases, including two OpenMM
  writer readback cases and one AMBER → OpenMM conversion case; remaining
  directions, PME, switching, and constraints are untested.
- Selection v1 and System Slice are in-memory APIs only; CLI selection, spatial/
  range predicates, classification vocabularies, and E03 Merge remain pending.
- The musl static build and macOS/Windows matrix are configured in CI but were
  not executed in the local Linux environment.
- This is not a v0.1 release acceptance.
