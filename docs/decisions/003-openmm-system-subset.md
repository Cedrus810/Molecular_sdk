# ADR 003: OpenMM System XML declared subset

Date: 2026-12-24  
Status: accepted for M04 reader/writer implementation

> Superseded in part by [ADR 009](009-pairwise-nonbonded.md): ordinary nonbonded
> pairs are no longer expanded into explicit terms.

## Context

M04 needs to read OpenMM's serialized `System` XML into the P2 `Structure`,
`Topology`, and `Hamiltonian` IR. This is distinct from OpenMM `ForceField`
template XML: a serialized System contains concrete particle parameters,
forces, constraints, and default periodic box vectors.

The reader must preserve the concrete potential subset, reject unknown forces
rather than silently dropping them, and materialize ordinary nonbonded pairs
only when the serialized parameters are sufficient.

## Decision

Implement a non-streaming `OpenMMSystemReader` in `mol-io` using a pure-Rust XML
DOM parser and this declared subset:

- Root element `System` with `type="System"` and `version="1"`; `ForceField` and
  other roots are rejected explicitly.
- `PeriodicBoxVectors/A|B|C` map to `Cell`; `Particles/Particle/@mass` maps to
  `Structure` atoms in serialized order.
- `Constraints/Constraint/@p1,@p2,@d` map to topology constraints. Constraints
  are not assumed to be chemical bonds.
- `HarmonicBondForce` versions 1–2: `Bonds/Bond/@p1,@p2,@d,@k`.
- `HarmonicAngleForce` versions 1–2: `Angles/Angle/@p1,@p2,@p3,@a,@k`.
- `PeriodicTorsionForce` versions 1–2:
  `Torsions/Torsion/@p1,@p2,@p3,@p4,@periodicity,@phase,@k`.
- `NonbondedForce` versions 1–4 for methods `NoCutoff` (0),
  `CutoffNonPeriodic` (1), `CutoffPeriodic` (2), and `PME` (4). Ewald (3) and
  LJPME (5) are rejected because the current IR cannot represent them.
- Nonbonded particle parameters `q`, `sig`, and `eps` use OpenMM internal units
  (elementary charge, nm, kJ/mol). Ordinary pairs use Lorentz–Berthelot mixing.
- Nonbonded exceptions store explicit `q`, `sig`, and `eps` overrides. An
  exception with zero charge product and zero epsilon becomes an exclusion;
  other exceptions become exception pairs with explicit overrides.
- `CMMotionRemover` is accepted as a known non-potential force and recorded as
  a warning. All other Force types are rejected.
- Nonbonded global parameters, particle/exception parameter offsets,
  `includeDirectSpace=false`, virtual sites, and unsupported switching or
  dispersion settings are rejected or reported explicitly rather than guessed.
- Input byte size, atom count, force count, term count, and materialized
  nonbonded pair count are bounded.

Implement the inverse mapping as `OpenMMSystemWriter::write_path` for the same
declared subset. The writer emits all required System/Force attributes, uses
shortest round-trip decimal floats, writes explicit exclusions/exceptions, and
rejects non-Lorentz-Berthelot type-pair overrides, plain-cutoff electrostatics,
force switching, potential shifting, virtual sites, unknown forces, and
inconsistent IR before creating the output file.

OpenMM stores concrete particle charges and LJ parameters but no atom names,
elements, residues, or chains. The reader creates generic atom names and leaves
those metadata fields absent; callers may attach separately verified structure
identifiers.

## Consequences

The OpenMM path covers small serialized systems with harmonic bonds,
harmonic angles, periodic torsions, constraints, and standard NonbondedForce.
It does not claim ForceField template parsing, custom forces, CMAP, RB torsions,
virtual-site force propagation, PME evaluation, or constraint solving. External
OpenMM deserialization and numerical comparison are recorded separately in M07
and cover source files plus writer readback for alanine dipeptide and a solvated
system rather than the full subset.
