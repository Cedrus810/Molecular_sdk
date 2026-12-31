# Changelog

## Unreleased

### Added

- Rust workspace and public `molecular-sdk` entry point.
- Core IDs, units, diagnostics, structure, frame, and cell models.
- Cell fractional/Cartesian conversion, periodic wrapping, and bounded exact
  minimum-image displacement/distance for orthogonal and triclinic cells.
- Streaming XYZ reader/writer and format detection.
- Streaming PDB and GRO readers/writers with structured text metadata.
- Non-streaming mmCIF coordinate reader/writer with CIF syntax diagnostics,
  author/canonical identifiers, multi-model support, alternate locations, cells,
  and `_struct_conn` covalent/disulfide bonds.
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

- TRR reader/writer in single and double precision with velocities and forces, and
  DCD reader/writer covering CHARMM, NAMD, OpenMM, and X-PLOR headers, both byte
  orders, fixed atoms, and triclinic cells.
- `SystemMerger` with explicit cross-interaction rules, collision-free
  renumbering, provenance reports, and per-pair LJ overrides.
- Geometry: connectivity, whole-molecule reconstruction, molecule wrapping,
  trajectory unwrapping, centers, RMSD, and proper-rotation superposition.
- `mol slice`/`mol convert` accept `--select`, `--structure`, and `--drop`, slice
  engine systems, and `mol merge` combines them.
- C ABI (`mol-capi`), header-only C++17 wrapper, and zero-copy DLPack export with
  frames that stay valid after later reads; `cargo xtask validate-native`.

- `evaluate_reference_in_cell` supports LJ potential switching and GROMACS force
  switching, checked against GROMACS and OpenMM.
- PME run settings now preserve the Ewald coefficient, reciprocal grid,
  GROMACS `fourierspacing`, and interpolation order in the IR. GROMACS and
  OpenMM readers/writers round-trip the representable subset, and the conversion
  planner reports unsupported PME fields instead of silently dropping them.
- GROMACS `h-bonds`/`all-bonds` are materialized into explicit constraints,
- Virtual-site geometry (2-parent/3-parent linear and 3-parent out-of-plane),
  coordinate reconstruction, force propagation, and zero-mass validation across
  `mol-model`, `mol-ops` (slice/merge), `mol-convert` strict planner, and
  GROMACS/OpenMM/AMBER readers and writers. Validated against real AMBER,
  GROMACS, and OpenMM engines on OPC (6 directions), TIP4P-Ew (6 directions),
  TIP5P (OpenMM ↔ GROMACS), and a 1% weight perturbation negative control
  (`validate-engines --require-all`: 62/62).
  SETTLE waters are restored on write, constrained OpenMM bonds may omit harmonic
  terms, and AMBER constraints are approximated as bonds with explicit
  `ntc`/`ntf` warnings.
- CMAP torsions: shared periodic grids (`Hamiltonian::cmap_grids`) and
  `PotentialTerm::Cmap` with bicubic-spline energies and analytic forces, read
  and written as AMBER `CMAP_*` sections, GROMACS `[cmaptypes]`/`[cmap]`, and
  OpenMM `CMAPTorsionForce`, and carried through slicing, merging, and conversion
  planning. An ff19SB alanine dipeptide matches AMBER, GROMACS, and OpenMM in all
  six directions; transposed and half-period-shifted grids are detected
  (`validate-engines --require-all`: 94/94).
- GROMACS `_FF_AMBER_LEAP_ATOM_REORDERING` is applied during default dihedral
  type lookup, including per-line define/undef state, matched-type orientation,
  first-occurrence improper tracking, and fixed-center noncentral-atom sorting.
  Real ff14SB 1UBQ topologies now load and match GROMACS/AMBER improper energies.
- System conversion accepts `--constraints none|h-bonds`; hydrogen-containing
  bonds become explicit constraints, AMBER sources warn when no mode is chosen,
  and AMBER extra-point warnings are aggregated by count.
- Full solvated ff19SB + OPC protein acceptance generates 1UBQ with 23 Na+/Cl-
  pairs at run time, projects OPC water to rigid geometry, and compares all six
  conversion directions plus constrained, slice/merge, and negative-control cases
  (`validate-engines --require-all`: 107/107).
- CHARMM reader for PSF, CRD, and parameter or stream files, with Urey-Bradley
  terms, harmonic impropers, CMAP, separate 1-4 parameters, and NBFIX; CHAMBER
  prmtop reading and writing. Energy terms match OpenMM and sander, and
  `validate-engines` adds 41 cases (`--require-all`: 148/148).
- C ABI and C++ access to engine systems: `mol_system_open` reads AMBER, GROMACS,
  OpenMM, and CHARMM topologies, with AMBER coordinates and GROMACS run settings
  optional, and exports charges, type-pair LJ tables, bonds, constraints,
  exclusions, 1-4 exceptions, virtual sites, and run settings including PME.
  Checked against ParmEd and OpenMM on seven systems.
- `mol_minimum_image` and `MinimumImage` compute exact minimum images for many
  displacements while inverting the cell once.
- `load_parameters` loads a system without the inputs only conversion needs.
- AMBER NetCDF reader for trajectories and restart files in pure Rust, without new
  dependencies; restart files also work as AMBER coordinates. Values match
  netCDF4-python and MDTraj on sander, cpptraj, and MDTraj output.
- `TrajectoryReader::skip_frames` and `mol_reader_skip` pass over frames; AMBER
  NetCDF jumps and XTC skips decompression.
- SDF/MOL (V2000 and V3000) and MOL2 readers and writers for molecule libraries,
  with bond orders, charges, isotopes, radicals, stereo marks, atom types, and
  data items. `mol convert` and `mol inspect` accept them; losses need
  `--drop chemistry`. Checked against RDKit, antechamber, and ParmEd.
- `mol-forcefield` crate and `mol parameterize`: force-field libraries read from
  OpenMM `ForceField` XML, residue templates and patches matched by elements and
  bonds, fixed rule priorities, and a report of every template, type, rule,
  conflict, and missing parameter with file and line. Checked against OpenMM and
  tleap for ff14SB, ff19SB, CHARMM36, TIP3P, and OPC.
- `perceive_bonds` finds covalent bonds from distances, with periodic cells.
- `SmirnoffForceField` and `SmirnoffReader`: OpenFF `.offxml` force fields for small
  molecules without residue templates, also through `mol parameterize`, with
  `--charges` for partial charges from MOL2 or SDF. Every rule agrees with the
  OpenFF toolkit for 5067 molecules, and energies with OpenFF Interchange.
- `Pattern` parses the SMARTS subset of these rules and finds matches.
- `atomic_number`, `element_symbol`, and `atomic_weight` cover all elements.
- Ryckaert-Bellemans and Fourier dihedrals (GROMACS functions 3 and 5, OpenMM
  `RBTorsionForce`), so OPLS-AA systems load and convert. AMBER output uses the
  equivalent periodic terms.
- GROMACS position restraints with `--restraint-coordinates` and
  `--output-restraint-coordinates`; OpenMM output uses `CustomExternalForce`.
- H5MD velocities, forces, particle names, residues, chains, and bonds; H5MD 1.1 and
  GROMACS and MDAnalysis files; units with prefixes and powers; fixed-step storage;
  particles whose order changes. `--h5md-precision single` for GROMACS.
- Virtual sites at a fixed distance from their parent: OpenMM `LocalCoordinatesSite`,
  GROMACS `2fd`, `3fd`, and `3fad`, and all SMIRNOFF `VirtualSites`, which match OpenFF
  Interchange. In rigid molecules they convert to plain weights for every engine. C and
  C++ get `mol_system_virtual_site_frame`.
- Periodic CHARMM systems: `--box-nm`, or coordinates from PDB, GRO, and other formats
  with a cell.
- Atoms of split molecules are joined for AMBER and GROMACS output, with the source
  order in the report.
- Flat-bottom GROMACS position restraints in all eight geometries, also inverted, and
  as `CustomExternalForce` in OpenMM.
- GROMACS tabulated dihedrals (function 8) with `--table` and `--output-tables`; OpenMM
  output evaluates the same cubic polynomials. C and C++ options take the tables too.
- `mol transform` (`--whole`, `--unwrap`, `--center`, `--wrap`, `--fit`) and `mol rmsd`,
  checked against `gmx trjconv` and `gmx rms`. `--structure` accepts prmtop, top, psf,
  and System XML files for names, bonds, and masses.
- `mol_convert_system` and C++ `convert_system` convert engine systems from file to
  file; `mol_system_options` takes restraint references and a cell for CHARMM.
- `cargo xtask fuzz` reads damaged variants of every fixture, `tests/properties.rs`
  checks random frames and selections, and `cargo bench -p mol-benches` measures speed.

### Changed

- **Breaking:** H5MD output names its particle group `system` instead of `all`.
- **Breaking:** `TrajectoryWriteOptions` has `h5md_precision`, `SystemLoadOptions` has
  `cell`, and `PreparedConversion` has `atom_order`.

- **Breaking:** selection vocabulary v2 adds `resname`, `chain`, `index`,
  `serial`, classes such as `protein` and `water`, ranges, ordering, and value
  lists. `SelectionValue::Residue` became `Integer`; v1 expressions keep their
  meaning.
- **Breaking:** `Format` has the new variants `Trr` and `Dcd`.
- An inpcrd box that differs from the prmtop box now replaces it with a warning
  instead of stopping, because constant-pressure runs leave the prmtop box behind.
- Type pairs that override Lorentz-Berthelot mixing no longer count as a loss for
  OpenMM; they are written as a `CustomNonbondedForce`.
- **Breaking:** `Format` has the new variant `Netcdf`, which can only be read.
- **Breaking:** `Format` adds `Mmcif`; `ParticleMetadata` adds
  `canonical: Option<CanonicalParticleIds>` for mmCIF label atom/asym/sequence/entity
  identifiers. Existing struct literals need `canonical: None`.
- CLI conversion reports list forces as a field and name the format that caused a
  dropped field. Frames with forces are refused, instead of silently losing them,
  when the output format cannot store forces.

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
- GROMACS output preserves interleaved molecule-instance order instead of
  merging non-adjacent identical molecules; non-contiguous molecules are rejected.
- Cell comparisons across topology and coordinate files share the `1e-4` nm
  file-precision tolerance and keep the topology cell with a warning.
- GROMACS writing builds molecule/term indexes once instead of cloning the full
  Hamiltonian for every molecule; the 25,911-atom probe writes in about 1.26 s.
- AMBER `RESIDUE_CHAINID` is omitted entirely when any chain label exceeds four
  ASCII characters, with a `StructuralMetadata` loss instead of truncation.
- `validate-engines` compiles its OpenMM helper once and runs four cases at a time.
- `validate-engines` locates OpenMM through `OPENMM_DIR` or `PATH`, reads sander
  forces from `forcedump.dat`, and uses valid GROMACS options. F13–F15 were
  corrected so real engines load them; F17/F18 add a tleap-generated system.

### Fixed

- PDB trajectories whose cell changes from model to model, as `mol` itself writes them
  for constant-pressure runs, were refused.
- GRO files with a box of zeros, the GROMACS sign for no box, are read, and frames
  without a cell are written that way.
- Damaged or extreme input crashed the process instead of giving an error: `[ pairs ]`
  lines with two fields, huge CHARMM CRD atom counts, deeply nested XML and selections,
  selections with very long lists, and H5MD text that is not UTF-8.
- `AmberSystemWriter` left out Ryckaert-Bellemans dihedrals without a word when it was
  called directly; it now refuses them. `mol convert` always expanded them.
- AMBER output lost the box section in prmtop for every periodic system that was not
  cubic, without a message. Such files need to be written again.
- prmtop files mark water as solvent.
- GROMACS topologies whose `[ pairs ]` are not excluded are refused; the ordinary
  interaction was dropped although GROMACS adds both. Pairs at any distance are accepted.
- PDB `CRYST1`: the last two decimals of the c length were not read, so 52.766 A
  became 52.7 A. Boxes converted from PDB files need to be regenerated.
- AMBER output of four-point water without an H-H bond assumed the TIP4P angle and
  misplaced the OPC virtual site; the angle or constraint of the model is used.
- AMBER output keeps H-H constraints of rigid water as bonds instead of dropping
  them, and accepts approved loss of bond orders.
- `define` in GROMACS MDP files takes effect. It was ignored without notice, so
  `-DPOSRES` lost the restraints and `-DFLEXIBLE` left water rigid.
- Geometric Lennard-Jones mixing converts to OpenMM and AMBER; the planner called it
  a loss and the writers refused it even when approved.
- Flexible water of the GROMACS force fields loads; its B state repeats the A state.
- AMBER output accepts approved loss of formal charges, so molecules from SDF files
  can be written.
- GROMACS and AMBER files keep the element of every atom; five partial element
  tables knew 16 or 21 elements.
- OpenMM switching functions apply to Lennard-Jones only; the reader also marked
  Coulomb interactions as switched and the writer required it. OpenMM systems
  with switching now convert to GROMACS `Potential-switch`, and back.
- Periodic dihedral angles were offset by 180 degrees.
- AMBER: packed atom indexes were off by one, bond and angle constants lacked the
  factor of two, and 1–4 pairs in the exclusion list were lost. Written prmtop
  files double-counted 1–4 pairs and could not be loaded by sander.
- GROMACS `gen-pairs` no longer adds 1–4 pairs missing from `[ pairs ]`; `*`
  banner lines are skipped, and default options allow the topology's directory.
- GROMACS force switching and OpenMM potential switching are no longer
  conflated. The AMBER planner accepts exception pairs that are a subset of
  proper dihedral 1-4 pairs.
- PME parameters are no longer discarded by GROMACS/OpenMM I/O. OpenMM rejects
  non-fifth-order interpolation, partial explicit grids, and GROMACS
  `fourierspacing`; the planner reports the corresponding `RunSettings` losses.
- The Cephes `p1evl` implementation used for `erf`/`erfc` had the wrong iteration
  start, producing an incorrect GROMACS `ewald-rtol` and alpha. Standard-value
  regressions now cover the error functions.
- AMBER PME validation uses `skinnb=0` so its LJ direct sum matches the common
  0.9 nm cutoff instead of the default 1.1 nm `cut + skinnb` range.
- OpenMM no longer requires a harmonic term for a topology bond that is already
  constrained, and GROMACS output omits the corresponding bond potential.
- GRO velocities were scaled by ten on read and write.
- PDB accepts all standard wwPDB records and repeated `CONECT` entries.
- **Migration:** regenerate prmtop files and GRO files with velocities written by
  earlier builds.

### Validation

- 2026-12-27 mmCIF: 307 workspace tests, formatting, strict Clippy, F01–F45 fixture
  checks, C/C++ ASan+UBSan, and two real-RCSB ignored tests pass. Six entries match
  their PDB atom metadata and coordinates; 1CBN/2PTC disulfides are counted; the
  author/label residue-column swap is detected. Seven SDK-written files are read
  back by Biopython 1.88 and OpenMM 8.5.2 with identical metadata and zero
  coordinate difference, including the 100011-atom 8PHS entry.
- 2026-12-26 constraints: 256 workspace tests, formatting, strict Clippy,
  F01–F31 fixture checks, native C/C++ sanitizer checks, and all 47 real-engine
  validation cases pass. GROMACS `h-bonds` differs by 0.015923 kJ/mol and
  0.007419 kJ/(mol nm); GROMACS → OpenMM constrained conversion differs by
  0.124527 and 0.156955. The retained-bond negative control is rejected.
- 2026-12-26 PME: 249 workspace tests, formatting, strict Clippy, F01–F29 fixture
  checks, native C/C++ sanitizer checks, and all 44 real-engine validation cases
  pass. The AMBER PME path uses `skinnb=0` to match the common 0.9 nm LJ cutoff;
  the Cephes `p1evl`/`erfc` implementation is corrected; PME cross-engine
  tolerances are frozen from an order/grid/alpha sweep.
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
- mmCIF is non-streaming and limited to coordinates, cells, author/canonical IDs,
  alternate-location selection, and covalent/disulfide `_struct_conn` records.
  Chemical component dictionaries, symmetry expansion, occupancy/B factors,
  velocities, forces, and physical time are outside the subset.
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
