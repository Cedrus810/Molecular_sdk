# ADR 005: Strict P2 conversion planner

Date: 2026-12-25  
Status: accepted; implemented and locally validated

## Context

M06 must decide whether a `Structure` + `Topology` + `Hamiltonian` system can
be expressed by a target engine format before any writer runs. A planner must
report atom/term mappings, unit changes, losses, alternatives, and unresolved
settings. It must not claim equivalence when critical run settings are unknown
or when a lossy approximation has not been explicitly approved.

The planner is separate from file I/O. OpenMM and AMBER have declared
reader/writer subsets; GROMACS currently has only a reader. Semantic
expressibility and implementation availability are therefore reported
separately.

## Decision

Add a `mol-convert` crate depending only on `mol-core` and `mol-model`. Its
public entry point is `ConversionPlanner::plan`, which consumes a
`ConversionRequest` and returns a `ConversionPlan`; invalid IR returns an
error, while semantic blockers are data in the plan.

### Request and policy

- `SystemFormat` identifies GROMACS top/itp + GRO/MDP, OpenMM System XML, and
  AMBER prmtop/inpcrd.
- The request carries source/target formats, structure, topology, Hamiltonian,
  optional cell, optional coordinate frame, whether coordinates are preserved
  separately, and a `ConversionPolicy`.
- `ConversionPolicy` defaults to no approved losses. Each `LossKind` must be
  selected explicitly; approvals are copied into the report.
- `PlanStatus` is `Ready`, `ReadyWithApprovedLosses`, or `Blocked`.
  `Equivalence` is `Exact`, `Approximate`, or `NotEstablished`.

### Report

- `Mapping` records source/target fields and affected counts for atoms,
  residues, chains, bonds, angles, dihedrals, exclusions, exceptions,
  constraints, virtual sites, nonbonded terms, cells, and coordinates.
- `UnitChange` records internal-to-target formulas. AMBER requires nm→Å,
  kJ/mol→kcal/mol, kJ mol⁻¹ nm⁻²→kcal mol⁻¹ Å⁻², charge→AMBER charge units,
  nm/ps→AMBER velocity units, and rad→degrees for box angles.
- `FieldLoss` records the field, reason, affected count, approval state, and a
  concrete alternative where one exists.
- `PlanIssue` uses stable codes for warnings and blockers. Missing target
  writers are warnings with `execution_ready = false`; they do not change the
  semantic plan.
- `ConversionSummary` provides deterministic counts for reports and tests.

### Target rules

- GROMACS supports harmonic bonds/angles, proper/improper periodic dihedrals,
  constraints, exclusions, exceptions, all three declared combination rules,
  and the declared MDP settings. Formal charges, bond orders, virtual sites,
  and coordinate time/step/forces are not representable in the target subset.
- OpenMM System XML supports particles/masses, constraints, harmonic
  bonds/angles, periodic torsions, exceptions, and NonbondedForce methods
  0/1/2/4. It does not preserve atom names, elements, residues, chains, bond
  orders, formal charges, improper-kind metadata, virtual sites, coordinates,
  plain `Cutoff` electrostatics, potential shifting, or non-Lorentz–Berthelot
  mixing in the declared subset. When coordinates are written to a separate
  file, `coordinates_preserved_separately` suppresses the coordinate loss.
- AMBER supports the M05 reader/writer subset. It requires Lorentz–Berthelot
  mixing, positive masses, known elements, sequential atom source numbers,
  four-character ASCII names/type/residue/chain labels, and no formal charges,
  constraints, or virtual sites. prmtop cannot preserve cutoff, switching,
  dielectric, or long-range electrostatic settings; triclinic boxes are stored
  in inpcrd and must be lower triangular or explicitly canonicalized.
- Unknown boundary or electrostatic settings block exact equivalence. They
  may be approved only as `UnknownRunSettings`, producing an approximate plan.
- A periodic system without a cell, invalid setting combinations, missing
  cutoffs for cutoff-based methods, and inconsistent switch distances are
  blockers.
- Nonbonded combination-rule mismatches require `NonbondedCombinationRule`
  approval. The reported alternative is to materialize every ordinary pair as
  an explicit exception, with O(N²) storage and changed pair classification.
- AMBER topology classification must agree on chemical bonds, 1–2/1–3
  exclusions, active dihedral 1–4 exceptions, and ordered/contiguous residues.
  Mismatches require `TopologyClassification` approval and a reconciliation
  step before writing.

## Consequences

The planner can assess all three target formats before writers exist. It does
not read or write files, transform IR, invoke engines, or prove numerical
equivalence. Approved losses always produce an approximate plan, and unknown
critical settings prevent an exact claim. M07 remains responsible for
independent single-point energy/force validation.
