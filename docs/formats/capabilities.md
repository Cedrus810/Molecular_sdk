# Format capabilities

Status date: 2026-12-30

This table lists only capabilities with implementation or direct probe evidence.
An absent adapter is not the same as an unsupported format in the final product.

> **Known gaps (2026-12-30):** some virtual sites have no equivalent in other engines: GROMACS cannot hold
> sites at a fixed distance outside the plane of flexible parents, AMBER only those of rigid water. See section 5 of
> [`current-progress.md`](../reports/current-progress.md).

| Format | Read | Write | Streaming | Random access | Partial read | Append | Compression | Evidence |
|---|---|---|---|---|---|---|---|---|
| XYZ | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API and CLI tests |
| PDB | Yes | Yes | Yes, fixed particle metadata | No | No | No | No | Rust API and CLI tests; declared subset below |
| mmCIF | Yes | Yes | No | No | No | No | No | Rust API/CLI tests; RCSB PDB comparison and Biopython/OpenMM readback; declared subset below |
| GRO | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API and CLI tests; fixed-column subset below |
| XTC | Yes | Yes | Yes, fixed particle count | No | No | No | Yes, lossy | Rust API/CLI tests and chemfiles/xdrfile interoperability |
| TRR | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API/CLI tests; GROMACS output read and MDAnalysis readback |
| DCD | Yes | Yes | Yes, fixed particle count | No | No | No | No | Rust API/CLI tests; mdtraj, MDAnalysis, and OpenMM interoperability |
| AMBER NetCDF | Yes | No | Yes, fixed particle count | No | No | No | No | sander, cpptraj, and MDTraj files compared with netCDF4-python and MDTraj; declared subset below |
| H5MD | Yes | Yes | Yes, fixed particle count | No | No | No | Yes | Rust API/CLI tests; GROMACS, MDAnalysis, and libhdf5 files read and output read back |
| GROMACS top/itp | Yes | Yes | No | No | No | No | No | Rust API tests; declared M03 subset below |
| GROMACS MDP | Yes | Yes | No | No | No | No | No | Rust API tests; declared settings subset below |
| OpenMM System XML | Yes | Yes | No | No | No | No | No | Rust API tests and real OpenMM writer readback; declared M04 subset below |
| AMBER prmtop | Yes | Yes | No | No | No | No | No | Rust API tests; declared M05 subset below |
| CHARMM PSF, CRD, prm/str | Yes | No | No | No | No | No | No | OpenMM and sander energy terms; real-engine conversions; declared subset below |
| SDF, MOL (V2000, V3000) | Yes | Yes | Yes, per molecule | No | No | No | No | RDKit values and readback; declared subset below |
| MOL2 | Yes | Yes | Yes, per molecule | No | No | No | No | antechamber files; RDKit, ParmEd, and antechamber readback; declared subset below |
| OpenMM ForceField XML | Yes | No | No | No | No | No | No | Parameter assignment compared with OpenMM and tleap; declared subset below |
| OpenFF SMIRNOFF (`.offxml`) | Yes | No | No | No | No | No | No | Small-molecule SMARTS parameterization compared with OpenFF Toolkit |
| AMBER inpcrd | Yes | Yes | No | No | No | No | No | Rust API tests; declared subset below |

## Simulation domain model (`mol-model`)

The `mol-model` crate is a domain IR rather than a file-format adapter.

- Topology represents bonds, angles, proper/improper dihedrals, exclusions,
  exception pairs, constraints, and virtual-site parent lists.
- Validation checks IDs, atom references, duplicate terms, exclusion/exception
  conflicts, constraint parameters, and virtual-site dependency cycles.
- Hamiltonian stores explicit harmonic bond/angle, periodic dihedral, LJ126,
  and Coulomb terms with atom order, units, and source strings.
- CMAP terms name five atoms and a shared periodic grid stored phi-major from
  -180 degrees. Evaluation uses a periodic bicubic spline with analytic forces.
  OpenMM output needs an even grid size because its grids start at 0 degrees; the
  planner blocks odd sizes for that target.
- Ordinary nonbonded interactions are stored as per-atom charges and types with a
  type-pair LJ table; only exceptions are explicit terms.
- Reference evaluation computes analytic energies and forces, optionally with a
  periodic cell, a plain or reaction-field cutoff, and LJ shifting or switching.
  Coulomb switching and PME are not evaluated. `SimulationSettings.pme` stores
  the Ewald coefficient, reciprocal grid, GROMACS Fourier spacing, and
  interpolation order as run metadata.
- GROMACS, OpenMM, and AMBER have declared reader/writer subsets, and CHARMM has a
  reader. A LAMMPS adapter is not implemented yet.

See [`reports/v0.1/p2-model.md`](../reports/v0.1/p2-model.md) for formulas,
test evidence, and limitations.

## Selection, editing, geometry, and native interfaces (`mol-ops`, `mol-capi`)

- `mol-ops::Selection` (vocabulary v2) tests `name`, `element`, `resname`, `chain`,
  `resid`, `index`, and `serial`, and the classes `all`, `none`, `protein`,
  `nucleic`, `water`, `ion`, and `backbone`. Text fields support `*`/`?`; integer
  fields support ordering and inclusive ranges such as `5:20`. Missing fields are
  errors unless `MissingFieldPolicy::Skip` is chosen.
- `SystemSlicer` remaps an ordered selection through structure, topology,
  Hamiltonian, cell, and frame. Cutting bonded terms or constraints requires
  `BoundaryPolicy::DropCrossingTerms`.
- `SystemMerger` concatenates systems. Interactions between inputs come from the
  shared combination rule or explicit overrides and are reported.
- Geometry covers whole-molecule reconstruction, wrapping, trajectory unwrapping,
  centers, RMSD, and superposition.
- CLI: `mol slice`/`mol convert --select` for trajectories and engine systems,
  `mol merge` for engine systems, `mol transform` to make molecules whole, unwrap,
  center, wrap, and fit frames, and `mol rmsd`.
- The C ABI and C++ wrapper also read engine systems (charges, LJ tables, bonds,
  constraints, exclusions, 1-4 exceptions, virtual sites, run settings) and
  compute minimum images in batches; see `docs/bindings.md`.
- C ABI, C++17 wrapper, and DLPack cover trajectories, frames, atom selection,
  whole-molecule reconstruction, superposition, and file-to-file system conversion.
- See ADRs [007](../decisions/007-selection-dsl.md),
  [008](../decisions/008-system-slicing.md),
  [010](../decisions/010-merge-and-geometry.md), and
  [011](../decisions/011-native-interface.md), and the reports
  [editing](../reports/v0.1/editing.md) and [native](../reports/v0.1/native.md).

## Conversion planner (`mol-convert`)

- `mol-convert::ConversionPlanner` assesses GROMACS, OpenMM System XML, and
  AMBER prmtop/inpcrd targets without reading or writing files.
- Plans report atom/term mappings, unit conversions, field losses, alternatives,
  stable warning/blocker codes, and deterministic summary counts.
- The default policy approves no losses. Unknown boundary/electrostatics,
  unapproved losses, invalid masses, missing periodic cells/cutoffs, and
  inconsistent settings block the plan.
- Approved losses produce `ReadyWithApprovedLosses` and `Approximate`
  equivalence. Semantic readiness is separate from writer availability:
  all three targets have writers.
- `ConversionRequest.coordinates_preserved_separately` suppresses the OpenMM
  coordinate loss when a separate coordinate file is written.
- Topology and coordinate cells use the shared `1e-4` nm file-precision
  tolerance. Within-tolerance differences keep the topology cell and emit a
  warning; larger differences remain errors.
- See [`reports/v0.1/conversion-planner.md`](../reports/v0.1/conversion-planner.md)
  and [`decisions/005-conversion-planner.md`](../decisions/005-conversion-planner.md).

## Independent engine validation (`xtask`)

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
  `--require-all` is set. 107 cases pass against real engines, covering
  all six conversion directions, Lennard-Jones switching, PME, constraints,
  CMAP (ff19SB alanine dipeptide, six directions at four configurations, the
  isolated CMAP term in each engine, and two grid negative controls), and
  virtual sites (OPC and TIP4P-Ew across all six directions, TIP5P across
  OpenMM ↔ GROMACS, and a 1% virtual-site weight negative control). PME uses an
  implementation-level tolerance of `0.25` kJ/mol and `0.20` kJ/(mol nm), frozen
  from an order/grid/alpha sweep. A solvated ff19SB+OPC protein
  (1UBQ, 0.15 M NaCl, 25,893 atoms) passes in all six directions, with
  hydrogen-bond constraints, and after slice and merge; its tolerances are
  measured on each run.
- See [`reports/v0.1/independent-validation.md`](../reports/v0.1/independent-validation.md)
  and [`decisions/006-independent-validation.md`](../decisions/006-independent-validation.md).

## GROMACS topology declared subset

- Reads controlled `.top`/`.itp` include graphs with object-like macros,
  `#ifdef`/`#ifndef` conditionals, comments, and line continuations.
- Include paths must remain under caller-approved roots; depth, file count,
  expanded size, atom count, and exception plus type-pair count are bounded.
- Looks up omitted parameters in the bond, angle, dihedral, and constraint type
  tables with the `grompp` rules, and reads SETTLE waters as constraints.
- Applies `_FF_AMBER_LEAP_ATOM_REORDERING` with per-line macro state and the
  `grompp` matched-type/first-occurrence improper ordering rules. Explicitly
  parameterized dihedrals use default type metadata for reordering when present.
- Supports defaults, atom types, molecule types, atoms, harmonic bonds/angles,
  proper/improper periodic dihedrals, Ryckaert-Bellemans and Fourier dihedrals
  (functions 3 and 5), tabulated dihedrals (function 8, with the tables from separate
  files), harmonic and flat-bottom position restraints (functions 1 and
  2, all eight geometries, with reference positions from a separate GRO file), constraints, exclusions, 1-4 pairs,
  pair types, nonbonded overrides, and system molecule instantiation.
- Combination rules 1/2/3 are mapped to C6/C12 geometric,
  Lorentz–Berthelot, and geometric sigma/epsilon behavior.
- Expands local molecule indexes into global `Structure`, `Topology`, and
  explicit `Hamiltonian` terms. Multiple dihedral potentials on one geometric
  quadruple remain separate Hamiltonian terms.
- B states of bonds and angles are accepted when they repeat the A state.
- Unknown sections/functions, other free-energy B-state columns, and
  unsupported virtual-site construction semantics are rejected.
- This is a non-streaming reader/writer; GROMACS system writing is available,
  while a dedicated CLI trajectory path is not implemented.

## GROMACS MDP declared subset

- Macros in `define`, such as `-DPOSRES`, take effect before the topology is read.
- Maps unambiguous `pbc`, `coulombtype`, `rvdw`/`rcoulomb`,
  `vdw-modifier`, `coulomb-modifier`, `rvdw-switch`, `epsilon-r`, and
  `epsilon-rf` values into `SimulationSettings`. Omitted modifiers use the
  GROMACS default `Potential-shift`; zero dielectric values mean infinity.
- PME metadata preserves `ewald-rtol`, `fourierspacing`, `fourier-nx/ny/nz`, and
  `pme-order`; beta and relative tolerance are converted with
  `erfc(beta * cutoff) = rtol`.
- `constraints = h-bonds` and `all-bonds` are materialized into explicit
  constraints with the corresponding harmonic bond terms removed. Angle
  constraints are rejected.
- The writer emits `constraints = h-bonds` when every hydrogen-containing
  topology bond is explicitly constrained; otherwise it preserves the explicit
  constraint set with `constraints = none`.
- Conflicting LJ/electrostatic cutoffs produce a warning and no inferred
  single cutoff. Invalid switch distances and unsupported values are rejected.
- PME, long-range dispersion corrections, and constraint algorithms are not
  evaluated by the SDK.

See [`reports/v0.1/gromacs.md`](../reports/v0.1/gromacs.md),
[`reports/v0.1/improper-reordering.md`](../reports/v0.1/improper-reordering.md),
and [`decisions/002-gromacs-subset.md`](../decisions/002-gromacs-subset.md).

## OpenMM System XML declared subset

- Reads serialized `System` XML with `roxmltree`; `ForceField` template XML is
  rejected explicitly.
- Reads and writes `RBTorsionForce`, and position restraints as `CustomExternalForce`
  with one of four fixed expressions for harmonic and four for flat-bottom ones.
- Reads and writes tabulated torsions as `CustomCompoundBondForce` with one fixed
  expression and a discrete table of polynomial coefficients.
- Maps particles, constraints, harmonic bonds/angles, periodic torsions, and
  standard NonbondedForce methods 0/1/2/4 into the P2 IR.
- PME metadata preserves `alpha` or derives it from `ewaldTolerance`, and stores
  explicit `nx/ny/nz` when `alpha` is nonzero. OpenMM's fixed fifth-order
  interpolation is recorded explicitly.
- Ordinary nonbonded pairs use Lorentz–Berthelot mixing; exceptions preserve
  explicit charge product and LJ sigma/epsilon overrides.
- Accepts `CMMotionRemover` as a known non-potential force with a warning;
  unknown Force types, parameter offsets, unknown elements, and
  duplicate sections are rejected.
- Input, atom, force, term, and exception plus type-pair counts are bounded.
- `OpenMMSystemWriter::write_path` writes the same declared subset with complete
  Force attributes, deterministic shortest-roundtrip floats, explicit exceptions,
  and strict rejection of NBFIX/plain-cutoff/force-switch/potential-shift/virtual-site
  systems. PME output preserves representable alpha/grid settings and rejects
  partial grids, non-fifth-order interpolation, and GROMACS `fourierspacing`.
  Constrained topology bonds may omit harmonic terms; retaining both is rejected.
- This is non-streaming I/O; custom-force support, PME evaluation, and constraint
  solving are not implemented.

See [`reports/v0.1/openmm.md`](../reports/v0.1/openmm.md) and
[`decisions/003-openmm-system-subset.md`](../decisions/003-openmm-system-subset.md).

## System conversion execution

- Geometric Lennard-Jones mixing converts without loss; the target stores every
  atom-type pair. AMBER receives Ryckaert-Bellemans torsions as periodic terms and
  loses position restraints (`--allow-loss position-restraints`).
- `write_prepared_files` also writes the reference positions of restraints.
- `molecular_sdk::load_system` loads AMBER, OpenMM, and GROMACS system inputs into
  the common structure/topology/Hamiltonian/cell/frame representation.
- `molecular_sdk::prepare_conversion` applies the strict planner and only returns
  an executable plan when all losses are approved and the target writer exists.
- `molecular_sdk::write_prepared_system` executes OpenMM System XML, GROMACS
  top/gro/mdp, and AMBER prmtop/inpcrd output for their declared subsets.
- `mol convert` routes `.prmtop`/`.parm7`, `.xml`, and `.top`/`.itp` system inputs,
  supports `--coordinates`, `--output-coordinates`, `--mdp`, `--include-dir`,
  `--allow-loss`, `--constraints none|h-bonds`, and OpenMM/GROMACS method/cutoff
  options, and writes full plan reports.
- Blocked plans create no output files. Multi-file outputs are staged before
  commit. Non-periodic AMBER coordinates written to GRO use a reported 2 nm
  non-periodic placeholder box because GRO requires a box record.

## AMBER prmtop/inpcrd declared subset

- Reads modern `%VERSION`/`%FLAG`/`%FORMAT` prmtop topology and ASCII inpcrd
  coordinates, including `CMAP_*` sections; old-style topologies, AMOEBA, perturbation, and extra-point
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
- Constraints are approximated as bonds with equilibrium lengths. Missing force
  constants use zero placeholders, and `AmberWriteSummary` reports that mdin
  `ntc`/`ntf` are required.
- The prmtop writer states every box; a general triclinic one (`IFBOX=3`) also
  needs the inpcrd for its angles. Waters and what follows count as solvent.
  Atoms are reordered when a molecule is split up, also for GROMACS output; the
  report lists the source index of every atom as `atom_order`. Names and type labels are limited to four ASCII
  characters. If any chain label exceeds four ASCII characters, the entire
  optional `RESIDUE_CHAINID` section is omitted and reported as structural
  metadata loss rather than truncating distinct names. Source strings and
  provenance lists are regenerated.
- This is a non-streaming reader/writer; no CLI AMBER path, constraint solver,
  AMOEBA, 10–12, or PME evaluation is implemented. M07 separately checks
  one small non-periodic system against sander; broader external validation is
  still pending.

See [`reports/v0.1/amber.md`](../reports/v0.1/amber.md) and
[`decisions/004-amber-subset.md`](../decisions/004-amber-subset.md).

## PDB declared subset

- Reads and writes `ATOM`/`HETATM`, `MODEL`/`ENDMDL`, file-level or model-level
  `CRYST1`, and `CONECT` with unspecified bond order.
- Preserves atom serial, name, element when present, residue name/number,
  insertion code, chain identifier, coordinates, and a representable cell.
- A `CRYST1` is inherited by later models that do not repeat it, and every model may
  have its own.
- Alternate locations are rejected unless the caller picks a conformer with
  `AltLocPolicy` (CLI `--altloc highest` or a label); every choice is reported.
- Unknown record types, ambiguous `CONECT` serials, velocities, and
  rotated cell orientations that CRYST1 cannot represent are rejected.
- Multi-model output uses explicit `MODEL`/`ENDMDL` records.

## mmCIF declared subset

- Reads one CIF `data_` block and the `_atom_site`, `_cell`, and `_struct_conn`
  categories. CIF keywords and tags are case-insensitive; columns are selected by
  tag name, not position.
- Supports single/double-quoted values, semicolon text fields, comments, `?`/`.`,
  arbitrary column order, and line/column diagnostics. Multiple data blocks,
  truncated loops/strings, duplicate tags, and unsupported save frames are rejected.
- Author identifiers take precedence; missing author fields fall back to `label_*`.
  Canonical atom/asym/sequence/entity identifiers are retained separately, including
  `label_seq_id = .` for non-polymer entities.
- Multiple `pdbx_PDB_model_num` values become frames. Particle identity must remain
  stable, while atom source IDs may be renumbered between models.
- Alternate locations use the shared `AltLocPolicy`; the default rejects them and
  `--altloc highest|LABEL` records the selected conformer.
- `_struct_conn` converts `covale` and `disulf` only. Other connection types and
  bonds between different symmetry images are skipped with counted warnings.
- The writer preserves author/canonical identifiers, insertion codes, cell, and
  `_struct_conn` bonds; coordinates use shortest-roundtrip decimals. It rejects
  velocities and forces and does not store physical time.
- This is non-streaming I/O with a 256 MiB input limit and 1,000,000 atoms per model.
  Chemical component dictionaries, symmetry expansion, occupancy/B-factor retention,
  random access, and partial reads are outside the subset.

See [`reports/v0.1/mmcif.md`](../reports/v0.1/mmcif.md) and
[`decisions/012-mmcif-coordinate-subset.md`](../decisions/012-mmcif-coordinate-subset.md).

## GRO declared subset

- Reads and writes fixed-column residue/atom identifiers, names, coordinates,
  optional velocities, and three- or nine-component boxes. Three zeros mean no box.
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

## TRR declared subset

- Reads and writes positions, velocities, forces, box, step, and time in single or
  double precision. Writing requires an explicit step that fits 32 bits and a time.
- Frames that store only velocities or forces are skipped and counted in the
  reader warnings, because `Frame` always holds positions.
- Virial, pressure, and lambda are not preserved.

## DCD declared subset

- Reads CHARMM, NAMD, OpenMM, and X-PLOR headers in either byte order with 32-bit
  record markers, fixed atoms, and cells stored as degrees, cosines, or CHARMM
  shape matrices. Velocity files (`VELD`) are rejected.
- Step and time follow from the header; without a step interval or time step they
  are missing rather than guessed.
- Writes little-endian CHARMM-style files. Steps must be evenly spaced, time must
  equal step times a constant, and cells need `a` along x and `b` in the xy plane.
  Velocities and forces are refused.

## CHARMM declared subset

- Reads XPLOR-style PSF files (`EXT`, `CMAP`), CRD coordinates in both column
  widths, and any number of `.prm` and `.str` files. Later parameters replace
  earlier ones. Script statements in stream files are skipped, not interpreted.
- Covers harmonic bonds and angles, Urey-Bradley terms, periodic dihedrals,
  harmonic impropers, CMAP, separate 1-4 LJ parameters, and NBFIX without
  wildcards.
- A PSF has no cell. It comes from coordinates in a format that has one (PDB, GRO,
  mmCIF, and others) or from `--box-nm`; without either the system is non-periodic.
- Converts to GROMACS, OpenMM, and AMBER. AMBER output uses the CHAMBER variant
  of prmtop, which is also read. OpenMM output stores harmonic impropers in a
  `CustomTorsionForce` and pair overrides in a `CustomNonbondedForce`; other
  custom expressions are rejected.
- Only a `HarmonicBondForce` named `urey_bradley` is read as Urey-Bradley terms.
- PSF output, Drude, CHEQ, lone pairs, and numeric atom types are not supported.

## SDF and MOL2 declared subset

- Files are read and written as streams of `MoleculeRecord`, not as trajectories:
  each record has its own atoms, bonds with orders, coordinates, and chemistry.
- SDF keeps formal charges, isotopes, radicals, valences, parities, drawn bond
  stereo, atom map numbers, dative bonds, and data items. V3000 is written when
  V2000 has no room.
- MOL2 keeps atom types, partial charges, residues, chains, cells, and `am` and
  `du` bonds. Formal charges are unknown unless `UNITY_ATOM_ATTR` states them.
- S-groups, collections, aliases, and other MOL2 sections are kept as text.
- Queries, R groups, reactions, and hydrogen bonds are rejected.
- Nothing is perceived: no aromaticity, kekulization, hydrogens, SYBYL types, or
  charges. What the target cannot store needs `--drop chemistry`.
- The two formats convert only into each other.

## Force-field assignment declared subset

- `mol parameterize` and `ForceField::assign` turn a structure with hydrogens into
  a system that can be written for GROMACS, OpenMM, or AMBER.
- Reads OpenMM `ForceField` XML: atom types and classes, residue templates with
  override levels, one- and two-residue patches, includes, harmonic bonds and
  angles, Urey-Bradley terms, periodic torsions with all four improper orderings,
  `k*(theta-theta0)^2` impropers, CMAP, `NonbondedForce`, `LennardJonesForce` with
  `NBFixPair`, and `average2`, `average3`, and `outOfPlane` virtual sites.
- Files with `<Script>` or any other force are rejected.
- Templates match by elements and bonds. Bonds missing from the input are found
  from distances and must then fit a template.
- Every choice is reported with its file and line, as are rules of equal priority
  that disagree. Missing bond and angle parameters are errors unless allowed.
- Hydrogens, missing atoms, solvent, and extra particles are not added.

## SMIRNOFF declared subset

- `mol parameterize` with `.offxml` files, or `SmirnoffForceField::assign`, finds
  parameters by chemical environment. Several files combine; later rules win.
- Input needs every hydrogen, formal charges, and single, double, and triple bonds,
  as SDF states them. Aromatic bond types are refused, not kekulized.
- Partial charges come from the SDF item `atom.dprop.PartialCharge`, the MOL2
  charge column, `--charges FILE`, or `LibraryCharges`. The SDK computes none.
- Reads `Constraints`, `Bonds`, `Angles`, `ProperTorsions`, `ImproperTorsions`, `vdW`,
  `Electrostatics`, and `LibraryCharges`, with the `OEAroModel_MDL` aromaticity model.
- `VirtualSites` of all four types with the `parents` exclusion policy; see ADR 020.
- `GBSA`, `ChargeIncrementModel`, and parameters interpolated by bond
  order are rejected.
- SMARTS: elements, `*`, `a`, `A`, `X`, `D`, `H`, `v`, `r`, `x`, `R`, `R0`, charges,
  `$()`, all logic operators, branches, and ring closures. Chirality, bond
  directions, isotopes, `R<n>`, and disconnected patterns are rejected.
- A constrained bond carries no harmonic term, as in OpenFF Interchange.

## AMBER NetCDF declared subset

- Reads trajectories (`.nc`) and restart files (`.ncrst`, also as AMBER
  coordinates) in the classic, 64-bit offset, and 64-bit data variants, with
  positions, velocities, forces, time, and cell. `scale_factor` is applied.
- The convention stores no step, so the step is missing. Formats that need a step
  cannot be written from these files.
- NetCDF-4 (HDF5) files are rejected with the `nccopy` command that converts them.
- Writing is not supported.
- Frames can be skipped without reading them.

## H5MD declared subset

- Reads H5MD 1.x files with exactly one particle group, whatever its name, and
  writes 1.1 with the group `system`. `position` sets the frames; `velocity` and
  `force` join the frame with the same step. Steps and times may be listed or
  given as a fixed increment. Particles are put back in order when `id` changes.
- Supports fixed cuboid/triclinic boxes and time-dependent cuboid/triclinic
  boxes. Box `step`/`time` must match the position time axis.
- Parses unit strings of the H5MD units module with SI prefixes, such as
  `Angstrom fs-1` or `kcal mol-1 Angstrom-1`. Missing or unknown units are rejected
  rather than guessed.
- Reads particle names and bonds from the GROMACS topology module and from the
  SDK's own `h5md/modules/molecular_sdk`; see ADR 019.
- Writes double precision, or single with `--h5md-precision single` for GROMACS.
- Streaming writes append one frame at a time to chunked datasets and use
  Shuffle + Deflate for positions. The writer creates hard links from box
  `edges` to the position `step`/`time` datasets.
- Writing requires an explicit step. Time and cell are optional, but their
  presence and box boundary must remain consistent across frames.
- Multiple particle groups, unknown boundary values, inconsistent time axes,
  malformed shapes, and truncated files are rejected with dataset-path
  diagnostics.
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
