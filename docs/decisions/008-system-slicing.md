# ADR 008: P3 system slicing and index remapping

Date: 2026-12-24  
Status: accepted; implemented and locally validated

## Context

E02 must rebuild a `Structure`, `Topology`, `Hamiltonian`, optional cell, and
optional `Frame` after selecting or reordering atoms. The operation must expose
old-to-new and new-to-old mappings, preserve source metadata, and avoid silently
turning a partial selection into an apparently complete simulation system.

## Decision

Add `mol-ops::SystemSlicer` with a borrowed `SliceInput`, an explicit ordered
list of old `AtomId`s, and `SliceOptions`.

### Output and mappings

- `SlicedSystem` contains the rebuilt structure, topology, Hamiltonian, optional
  cell, and optional frame.
- `SliceMappings` exposes `old_to_new: Vec<Option<AtomId>>`,
  `new_to_old: Vec<AtomId>`, and equivalent residue/chain maps.
- Atom order is exactly the requested order. Duplicate or out-of-range atom IDs
  are rejected.
- Chains and residues are retained only when used, in their original relative
  order. Atom, residue, chain, bond, and topology-term IDs are renumbered densely.
- Atom names, elements, source numbers, formal charges, masses, residue/chain
  metadata, bond orders, term parameters, and source strings are preserved.
- Frame positions, velocities, and forces follow the same atom mapping; time,
  step, and cell are preserved. A frame count mismatch is rejected.

### Boundary policy

`BoundaryPolicy::RequireComplete` is the default. It rejects any structure bond,
topology bond, angle, dihedral, or constraint with an atom outside the selection.

`BoundaryPolicy::DropCrossingTerms` explicitly permits dropping those crossing
terms and records their counts in `SliceReport`. Nonbonded LJ/Coulomb terms,
exclusions, and exceptions that cross the boundary are always dropped because
interactions with removed atoms cannot remain in the sliced system.

Virtual sites are handled separately: a selected virtual site with any missing
parent is always rejected. An unselected virtual site is dropped. This prevents
silent force-propagation corruption even when crossing bonded terms are allowed.

### Validation and reporting

- Input structure, topology, Hamiltonian, and frame are validated before slicing.
- Output structure, topology, Hamiltonian, and frame are validated before return.
- `SliceReport` records dropped term counts and mappings for conversion reports.
- The operation does not mutate its input and does not infer new nonbonded pairs.
- A pure permutation followed by the inverse permutation must restore the
  original system exactly, including term order and frame data.

## Consequences

The slicer supports both safe subsystem extraction and explicit lossy boundary
truncation. It does not decide chemical validity of broken molecules, rebuild
force-field parameters, or generate interactions with removed atoms. Callers
must report approved losses and use M07 for numerical validation.
