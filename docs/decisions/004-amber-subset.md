# ADR 004: AMBER prmtop/inpcrd declared subset

Date: 2026-12-24  
Status: accepted; reader/writer subset implemented and locally validated

> Superseded in part by [ADR 009](009-pairwise-nonbonded.md): ordinary nonbonded
> pairs are no longer expanded into explicit terms.

## Context

M05 needs to read AMBER parameter/topology (`prmtop`) and ASCII coordinate
(`inpcrd`) files into the P2 IR. AMBER topology uses `%FLAG`/`%FORMAT` sections,
fixed-width numeric arrays, packed interaction indexes, explicit exclusion
lists, and a nonbonded parameter matrix. It also stores energy/length units that
must be converted at the format boundary.

The reader must preserve the concrete potential subset, reject unsupported
AMBER extensions rather than silently dropping them, and keep 1–4 scaling
separate from ordinary nonbonded interactions.

## Decision

Implement non-streaming `AmberTopologyReader`/`AmberTopologyWriter` and
`AmberInpcrdReader`/`AmberInpcrdWriter` pairs in `mol-io`, plus convenience
`AmberSystemReader`/`AmberSystemWriter` types that validate particle-count and
box consistency.

### prmtop subset

- Accept modern `%VERSION`/`%FLAG`/`%FORMAT` prmtop text; reject old-style
  topologies, AMOEBA, perturbation, and extra-point files. (CHAMBER files are
  supported since 2026-12-28; see ADR 014.)
- Require standard POINTERS, atom, residue, bond, angle, dihedral, exclusion,
  and Lennard-Jones flags. Optional atomic numbers, chain IDs, residue numbers,
  SCEE/SCNB, solvent pointers, and box dimensions are supported.
- Decode packed bond/angle/dihedral atom indexes (`3 × (atom_number − 1)`) and
  one-based parameter-type indexes. Negative dihedral fields preserve AMBER
  `ignore_end` and improper semantics.
- Convert bond constants from kcal mol⁻¹ Å⁻² to kJ mol⁻¹ nm⁻², bond lengths
  from Å to nm, angle constants from kcal mol⁻¹ rad⁻² to kJ mol⁻¹ rad⁻²
  (both doubled, because AMBER omits the ½ of the IR convention),
  dihedral constants from kcal/mol to kJ/mol, and charges by AMBER's
  `18.2223` scale.
- Convert LJ A/B coefficients to sigma/epsilon with
  `sigma = (A/B)^(1/6)` and `epsilon = B²/(4A)`, then convert Å to nm and
  kcal/mol to kJ/mol. Negative NONBONDED_PARM_INDEX entries (10–12 or special
  water pairs) are rejected.
- Build exclusions from bond/angle connectivity and the explicit exclusion
  list. Active dihedrals create 1–4 exception pairs; SCEE/SCNB are divisors,
  so charge and LJ scales are `1/SCEE` and `1/SCNB` (defaults 1.2 and 2.0).
  The explicit list also contains the 1–4 pairs; those become exceptions, not
  exclusions. Impropers never create 1–4 pairs. On write, one dihedral record per
  1–4 pair is active, and LJ coefficients follow sander's fixed triangular order.
  Duplicate 1–4 pairs are deduplicated only when their scales agree.
- Materialize ordinary and 1–4 nonbonded interactions as explicit LJ126 and
  Coulomb terms. Atom, term, and nonbonded-pair counts are bounded.

### inpcrd subset

- Read the title line, atom count, optional time, fixed-width coordinates,
  optional velocity block, and optional six-value box line.
- Coordinates are converted from Å to nm. Velocities use AMBER's `20.455`
  scale to Å/ps and are then converted to nm/ps.
- Box lengths are converted from Å to nm and angles from degrees to radians;
  orthogonal and general triclinic boxes are constructed with the standard
  length/angle-to-vector formula.
- Missing, truncated, non-finite, or count-mismatched data are rejected.

### IR mapping

- `Structure` receives atom names, optional elements, masses, residues, chains,
  and source numbers.
- `Topology` receives bonds, angles, proper/improper dihedrals, exclusions, and
  explicit 1–4 exceptions. Multiple dihedral potentials on one geometric
  quadruple remain separate Hamiltonian terms.
- `Hamiltonian` receives harmonic bonds/angles, periodic dihedrals, and
  explicit nonbonded terms. Boundary is periodic when a box is present and
  non-periodic otherwise; cutoff and long-range electrostatics remain unknown
  because prmtop does not define them.
- Constraints are not inferred from prmtop; constraint algorithms and
  distances require separate run-control input.

### writer subset

- Write modern `%FLAG`/`%FORMAT` prmtop with `10I8`, `5E16.8`, and `20a4`
  records, reversing the reader's unit conversions and packed-index encoding.
- Require explicit harmonic bond/angle terms, periodic dihedral terms,
  exclusions, and matching 1–4 exceptions. Multiple dihedral potentials on one
  geometry remain separate records without duplicating the exception pair.
- Validate ordinary and 1–4 Coulomb products against atomic charges and SCEE,
  and validate LJ sigma/epsilon against atom-type parameters and SCNB before
  generating A/B coefficients.
- Write every box in prmtop: `IFBOX` 1 for rectangular boxes, 2 for truncated
  octahedra, 3 for others, whose remaining angles only inpcrd states. Until
  2026-12-30 only cubic boxes were written and other systems lost the section
  without a message; such prmtop files need to be written again.
- `SOLVENT_POINTERS` counts everything from the first water on as solvent, like
  tleap and ParmEd.
- Reject constraints, virtual sites, CMAP, AMOEBA, perturbation, extra points,
  10–12 pairs, unsupported run settings, arbitrary formal charges, non-single
  bond orders, and names/type labels that do not fit four ASCII characters.
- Source strings, warnings, and source-file lists are provenance rather than
  AMBER physical data and are regenerated on readback.

## Consequences

The first AMBER path covers standard small systems with harmonic bonds,
harmonic angles, periodic proper/improper dihedrals, exclusions, 1–4 scaling,
and explicit LJ126/Coulomb interactions. It does not claim CMAP, AMOEBA,
10–12, perturbation, extra-point force propagation, constraint solving, or PME.
External AMBER numerical validation is recorded separately in M07 and covers
one small, non-periodic alanine-dipeptide system rather than the full subset.
