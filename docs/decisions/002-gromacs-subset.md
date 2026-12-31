# ADR 002: GROMACS topology declared subset

Date: 2026-12-24  
Status: accepted for M03 implementation

> Superseded in part by [ADR 009](009-pairwise-nonbonded.md): ordinary nonbonded
> pairs are no longer expanded into explicit terms.

## Context

M03 needs a semantics-preserving GROMACS `.top`/`.itp` reader that expands
molecule templates into the P2 `Structure`, `Topology`, and `Hamiltonian` IR.
GROMACS topologies are preprocessed text with includes, macros, conditionals,
parameter sections, molecule templates, and system-level instantiation. The
reader must not silently ignore unsupported physics or resolve includes
outside caller-approved roots.

## Decision

Implement a non-streaming `GromacsTopologyReader` in `mol-io` with this declared
subset:

- Preprocessor: object-like `#define`, `#undef`, `#ifdef`, `#ifndef`, `#else`,
  `#endif`, quoted/angle includes, semicolon comments, and backslash line
  continuation. Function-like macros and `#if` expressions are rejected.
- Includes resolve only under explicit include roots (the topology directory
  by default). Canonical paths, depth, file count, and expanded size are
  bounded; absolute paths and root escapes are rejected.
- `[ defaults ]`: nonbonded function 1 and combination rules 1, 2, and 3.
  Rule 1 stores C6/C12 and combines them geometrically before conversion to
  LJ126; rule 2 is Lorentz–Berthelot; rule 3 is geometric sigma/epsilon.
- `[ atomtypes ]`: mandatory mass, charge, particle type, V, and W; optional
  bonded type and atomic number columns.
- `[ moleculetype ]`, `[ atoms ]`, `[ bonds ]`, `[ angles ]`,
  `[ dihedrals ]`, `[ constraints ]`, `[ exclusions ]`, `[ pairs ]`,
  `[ pairtypes ]`, `[ nonbond_params ]`, `[ system ]`, and `[ molecules ]`.
- Bond function 1, angle function 1, proper dihedral function 1, periodic
  improper dihedral function 4, and constraint function 1.
- Molecule instances expand local atom indexes to global indexes. Exclusions
  are generated from shortest chemical-bond/constraint distance up to
  `nrexcl`; 1–4 pairs listed in `[ pairs ]` replace the corresponding
  exclusion and become exception pairs.
- Ordinary nonbonded pairs and 1–4 exceptions materialize explicit LJ126 and
  Coulomb terms. Pair counts are capped and reported rather than allowing
  unbounded O(N²) expansion.
- A small MDP reader maps unambiguous `pbc`, `coulombtype`, and cutoff fields
  into `SimulationSettings`; unsupported or conflicting settings remain
  explicit metadata/warnings instead of being guessed.

Unknown sections, function types, free-energy B-state columns, virtual-site
construction parameters, SETTLE, and long-range correction algorithms outside
the IR are rejected with source locations. Virtual-site parent lists may be
represented only when construction semantics are not required for evaluation;
otherwise the section is rejected.

## Consequences

The first GROMACS path covers small, non-periodic or periodic systems with
explicit LJ126/Coulomb evaluation. It does not claim full GROMACS topology
coverage, PME evaluation, constraint solving, or virtual-site force propagation.
Larger systems can still be parsed for metadata, but Hamiltonian
materialization fails closed when the configured pair cap is exceeded.

## Update 2026-12-24: typed parameters

- `[bondtypes]`, `[angletypes]`, `[dihedraltypes]`, `[constrainttypes]`, and
  `[settles]` are read, and `[atoms]` may omit charge and mass. Omitted bonded
  parameters are looked up by bonded type, as in `grompp` 2026.3: the first entry
  with the most exact matches wins, `X` is a wildcard, and consecutive function 9
  lines add up. Functions 1 and 9 share one table; function 4 has its own.
- A SETTLE water becomes three constraints; only the O-H pairs count as bonds.
- Repeated `[molecules]` names and virtual-site atom types are accepted, but using
  a virtual-site type in a molecule is rejected.
- Topologies that define `_FF_AMBER_LEAP_ATOM_REORDERING` apply the same
  matched-type reversal and first-occurrence improper reordering as `grompp`.
  The preprocessor records the macro state per data line so local `#undef` is
  honored. See [`../reports/v0.1/improper-reordering.md`](../reports/v0.1/improper-reordering.md).
