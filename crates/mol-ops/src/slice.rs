//! Semantic system slicing with explicit index mappings and boundary losses.

use std::collections::HashSet;

use mol_core::{
    AtomId, Cell, ChainId, Frame, MolError, MolResult, NewAtom, ResidueId, Structure,
    StructureBuilder,
};
use mol_model::{Hamiltonian, PairwiseNonbonded, PotentialTerm, Topology, TopologyBuilder};
use serde::{Deserialize, Serialize};

/// Controls how terms crossing the selected atom boundary are handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryPolicy {
    /// Reject a slice that would cut a bonded term or constraint.
    #[default]
    RequireComplete,
    /// Drop crossing bonded terms and constraints, recording each loss.
    DropCrossingTerms,
}

/// Options for [`SystemSlicer`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SliceOptions {
    pub boundary: BoundaryPolicy,
}

/// Borrowed inputs for a semantic system slice.
#[derive(Debug)]
pub struct SliceInput<'a> {
    pub structure: &'a Structure,
    pub topology: &'a Topology,
    pub hamiltonian: &'a Hamiltonian,
    pub cell: Option<Cell>,
    pub frame: Option<&'a Frame>,
}

/// Dense old/new index mappings for atoms, residues, and chains.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SliceMappings {
    pub old_to_new_atoms: Vec<Option<AtomId>>,
    pub new_to_old_atoms: Vec<AtomId>,
    pub old_to_new_residues: Vec<Option<ResidueId>>,
    pub new_to_old_residues: Vec<ResidueId>,
    pub old_to_new_chains: Vec<Option<ChainId>>,
    pub new_to_old_chains: Vec<ChainId>,
}

/// Counts of terms removed because they were outside or crossed the slice.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct DroppedTerms {
    pub structure_bonds: usize,
    pub bonds: usize,
    pub angles: usize,
    pub dihedrals: usize,
    pub exclusions: usize,
    pub exceptions: usize,
    pub constraints: usize,
    pub virtual_sites: usize,
    pub bond_terms: usize,
    pub angle_terms: usize,
    #[serde(default)]
    pub urey_bradley_terms: usize,
    #[serde(default)]
    pub improper_harmonic_terms: usize,
    pub dihedral_terms: usize,
    pub lj_terms: usize,
    pub coulomb_terms: usize,
    #[serde(default)]
    pub cmap_terms: usize,
    #[serde(default)]
    pub position_restraint_terms: usize,
    /// Atoms removed from the pairwise nonbonded parameters.
    #[serde(default)]
    pub pairwise_atoms: usize,
}

/// A rebuilt system whose atom indexes are consistent across all components.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SlicedSystem {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub frame: Option<Frame>,
}

/// Machine-readable mappings and loss counts for a slice operation.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SliceReport {
    pub mappings: SliceMappings,
    pub dropped: DroppedTerms,
}

/// The sliced system together with its mapping and loss report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SliceResult {
    pub system: SlicedSystem,
    pub report: SliceReport,
}

/// Stateless semantic slicer for structures, topologies, Hamiltonians, and frames.
#[derive(Debug, Clone, Copy, Default)]
pub struct SystemSlicer;

impl SystemSlicer {
    pub fn slice(
        input: &SliceInput<'_>,
        atoms: &[AtomId],
        options: SliceOptions,
    ) -> MolResult<SliceResult> {
        input.structure.validate()?;
        input.topology.validate(input.structure)?;
        input.hamiltonian.validate(input.structure)?;
        if let Some(cell) = input.cell {
            cell.validate()?;
        }
        if let Some(frame) = input.frame {
            frame.validate()?;
            if frame.particle_count() != input.structure.atoms.len() {
                return Err(MolError::invalid(
                    "slice frame and structure atom counts disagree",
                ));
            }
        }
        let mappings = build_atom_mappings(input.structure, atoms)?;
        let mut dropped = DroppedTerms::default();
        let (structure, residue_map, chain_map) =
            slice_structure(input.structure, atoms, &mappings, options, &mut dropped)?;
        let topology = slice_topology(input, &mappings, options, &mut dropped)?;
        let hamiltonian = slice_hamiltonian(input, &mappings, options, &mut dropped)?;
        let frame = input
            .frame
            .map(|frame| select_frame_atoms(frame, atoms))
            .transpose()?;
        let system = SlicedSystem {
            structure,
            topology,
            hamiltonian,
            cell: input.cell,
            frame,
        };
        system.structure.validate()?;
        system.topology.validate(&system.structure)?;
        system.hamiltonian.validate(&system.structure)?;
        if let Some(frame) = &system.frame {
            frame.validate()?;
        }
        Ok(SliceResult {
            system,
            report: SliceReport {
                mappings: SliceMappings {
                    old_to_new_atoms: mappings.old_to_new_atoms,
                    new_to_old_atoms: mappings.new_to_old_atoms,
                    old_to_new_residues: residue_map.old_to_new,
                    new_to_old_residues: residue_map.new_to_old,
                    old_to_new_chains: chain_map.old_to_new,
                    new_to_old_chains: chain_map.new_to_old,
                },
                dropped,
            },
        })
    }
}

#[derive(Debug, Clone)]
struct AtomMappings {
    old_to_new_atoms: Vec<Option<AtomId>>,
    new_to_old_atoms: Vec<AtomId>,
}

#[derive(Debug, Clone)]
struct IdMapping<T> {
    old_to_new: Vec<Option<T>>,
    new_to_old: Vec<T>,
}

fn build_atom_mappings(structure: &Structure, atoms: &[AtomId]) -> MolResult<AtomMappings> {
    let mut old_to_new_atoms = vec![None; structure.atoms.len()];
    let mut new_to_old_atoms = Vec::with_capacity(atoms.len());
    let mut seen = HashSet::with_capacity(atoms.len());
    for (new_index, old_atom) in atoms.iter().copied().enumerate() {
        if old_atom.index() >= structure.atoms.len() {
            return Err(MolError::invalid("slice atom index is out of bounds"));
        }
        if !seen.insert(old_atom) {
            return Err(MolError::invalid(
                "slice atom selection contains duplicates",
            ));
        }
        let new_atom = AtomId::from_index(new_index)
            .ok_or_else(|| MolError::invalid("too many sliced atoms"))?;
        old_to_new_atoms[old_atom.index()] = Some(new_atom);
        new_to_old_atoms.push(old_atom);
    }
    Ok(AtomMappings {
        old_to_new_atoms,
        new_to_old_atoms,
    })
}

fn slice_structure(
    source: &Structure,
    atoms: &[AtomId],
    atom_map: &AtomMappings,
    options: SliceOptions,
    dropped: &mut DroppedTerms,
) -> MolResult<(Structure, IdMapping<ResidueId>, IdMapping<ChainId>)> {
    let used_residues = atoms
        .iter()
        .filter_map(|atom| source.atoms[atom.index()].residue)
        .collect::<HashSet<_>>();
    let mut used_chains = atoms
        .iter()
        .filter_map(|atom| source.atoms[atom.index()].chain)
        .collect::<HashSet<_>>();
    for residue_id in &used_residues {
        if let Some(chain) = source.residues[residue_id.index()].chain {
            used_chains.insert(chain);
        }
    }

    let mut structure = StructureBuilder::new();
    let mut chain_map = IdMapping {
        old_to_new: vec![None; source.chains.len()],
        new_to_old: Vec::new(),
    };
    for (old_index, chain) in source.chains.iter().enumerate() {
        let old_id = ChainId::from_index(old_index)
            .ok_or_else(|| MolError::invalid("too many source chains"))?;
        if used_chains.contains(&old_id) {
            let new_id = structure.add_chain(chain.name.clone(), chain.source_id.clone())?;
            chain_map.old_to_new[old_index] = Some(new_id);
            chain_map.new_to_old.push(old_id);
        }
    }

    let mut residue_map = IdMapping {
        old_to_new: vec![None; source.residues.len()],
        new_to_old: Vec::new(),
    };
    for (old_index, residue) in source.residues.iter().enumerate() {
        let old_id = ResidueId::from_index(old_index)
            .ok_or_else(|| MolError::invalid("too many source residues"))?;
        if used_residues.contains(&old_id) {
            let chain = residue
                .chain
                .map(|chain| {
                    chain_map.old_to_new[chain.index()]
                        .ok_or_else(|| MolError::invalid("slice chain mapping is missing"))
                })
                .transpose()?;
            let new_id =
                structure.add_residue(residue.name.clone(), residue.source_number, chain)?;
            residue_map.old_to_new[old_index] = Some(new_id);
            residue_map.new_to_old.push(old_id);
        }
    }

    for old_atom_id in atoms {
        let atom = &source.atoms[old_atom_id.index()];
        let residue = atom
            .residue
            .map(|residue| {
                residue_map.old_to_new[residue.index()]
                    .ok_or_else(|| MolError::invalid("slice residue mapping is missing"))
            })
            .transpose()?;
        let chain = atom
            .chain
            .map(|chain| {
                chain_map.old_to_new[chain.index()]
                    .ok_or_else(|| MolError::invalid("slice chain mapping is missing"))
            })
            .transpose()?;
        structure.add_atom(NewAtom {
            name: atom.name.clone(),
            element: atom.element.clone(),
            residue,
            chain,
            source_number: atom.source_number,
            formal_charge: atom.formal_charge,
            mass: atom.mass,
        })?;
    }

    for bond in &source.bonds {
        match remap_pair_status(bond.first, bond.second, atom_map) {
            RemapStatus::Kept((first, second)) => {
                structure.add_bond(first, second, bond.order)?;
            }
            RemapStatus::Outside => dropped.structure_bonds += 1,
            RemapStatus::Crossing => {
                allow_crossing(options, "structure bond", &mut dropped.structure_bonds)?;
            }
        }
    }
    Ok((structure.build(), residue_map, chain_map))
}

fn slice_topology(
    input: &SliceInput<'_>,
    atom_map: &AtomMappings,
    options: SliceOptions,
    dropped: &mut DroppedTerms,
) -> MolResult<Topology> {
    let mut topology = TopologyBuilder::new();
    for term in &input.topology.bonds {
        match remap_pair_status(term.atoms[0], term.atoms[1], atom_map) {
            RemapStatus::Kept((first, second)) => {
                topology.add_bond(first, second)?;
            }
            RemapStatus::Outside => dropped.bonds += 1,
            RemapStatus::Crossing => {
                allow_crossing(options, "topology bond", &mut dropped.bonds)?;
            }
        }
    }
    for term in &input.topology.angles {
        match remap_atoms_status(term.atoms, atom_map) {
            RemapStatus::Kept(atoms) => {
                topology.add_angle(atoms)?;
            }
            RemapStatus::Outside => dropped.angles += 1,
            RemapStatus::Crossing => {
                allow_crossing(options, "angle", &mut dropped.angles)?;
            }
        }
    }
    for term in &input.topology.dihedrals {
        match remap_atoms_status(term.atoms, atom_map) {
            RemapStatus::Kept(atoms) => {
                topology.add_dihedral(atoms, term.kind)?;
            }
            RemapStatus::Outside => dropped.dihedrals += 1,
            RemapStatus::Crossing => {
                allow_crossing(options, "dihedral", &mut dropped.dihedrals)?;
            }
        }
    }
    for term in &input.topology.exclusions {
        if let Some((first, second)) = remap_pair(term.first, term.second, atom_map) {
            topology.add_exclusion(first, second)?;
        } else {
            dropped.exclusions += 1;
        }
    }
    for term in &input.topology.exceptions {
        if let Some((first, second)) = remap_pair(term.first, term.second, atom_map) {
            topology.add_exception_with_parameters(
                first,
                second,
                term.charge_scale,
                term.lj_scale,
                term.charge_product_e2,
                term.lj_sigma,
                term.lj_epsilon_kj_per_mol,
            )?;
        } else {
            dropped.exceptions += 1;
        }
    }
    for term in &input.topology.constraints {
        match remap_pair_status(term.atoms[0], term.atoms[1], atom_map) {
            RemapStatus::Kept((first, second)) => {
                topology.add_constraint(first, second, term.distance)?;
            }
            RemapStatus::Outside => dropped.constraints += 1,
            RemapStatus::Crossing => {
                allow_crossing(options, "constraint", &mut dropped.constraints)?;
            }
        }
    }
    for site in &input.topology.virtual_sites {
        if atom_map.old_to_new_atoms[site.atom.index()].is_none() {
            dropped.virtual_sites += 1;
            continue;
        }
        if site
            .parents
            .iter()
            .any(|parent| atom_map.old_to_new_atoms[parent.index()].is_none())
        {
            return Err(MolError::invalid(
                "slice cannot keep a virtual site without all of its parents",
            ));
        }
        let atom = atom_map.old_to_new_atoms[site.atom.index()]
            .ok_or_else(|| MolError::invalid("slice virtual-site atom mapping is missing"))?;
        let parents = site
            .parents
            .iter()
            .map(|parent| {
                atom_map.old_to_new_atoms[parent.index()].ok_or_else(|| {
                    MolError::invalid("slice virtual-site parent mapping is missing")
                })
            })
            .collect::<MolResult<Vec<_>>>()?;
        topology.add_virtual_site_with_geometry(atom, parents, site.geometry.clone())?;
    }
    Ok(topology.build())
}

fn slice_hamiltonian(
    input: &SliceInput<'_>,
    atom_map: &AtomMappings,
    options: SliceOptions,
    dropped: &mut DroppedTerms,
) -> MolResult<Hamiltonian> {
    let mut terms = Vec::new();
    for term in &input.hamiltonian.terms {
        match term {
            PotentialTerm::BondHarmonic {
                atoms,
                force_constant_kj_per_mol_nm2,
                equilibrium,
                source,
            } => match remap_pair_status(atoms[0], atoms[1], atom_map) {
                RemapStatus::Kept((first, second)) => {
                    terms.push(PotentialTerm::BondHarmonic {
                        atoms: [first, second],
                        force_constant_kj_per_mol_nm2: *force_constant_kj_per_mol_nm2,
                        equilibrium: *equilibrium,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.bond_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "bond potential", &mut dropped.bond_terms)?;
                }
            },
            PotentialTerm::AngleHarmonic {
                atoms,
                force_constant_kj_per_mol_rad2,
                equilibrium,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::AngleHarmonic {
                        atoms,
                        force_constant_kj_per_mol_rad2: *force_constant_kj_per_mol_rad2,
                        equilibrium: *equilibrium,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.angle_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "angle potential", &mut dropped.angle_terms)?;
                }
            },
            PotentialTerm::UreyBradley {
                atoms,
                force_constant_kj_per_mol_nm2,
                equilibrium,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::UreyBradley {
                        atoms,
                        force_constant_kj_per_mol_nm2: *force_constant_kj_per_mol_nm2,
                        equilibrium: *equilibrium,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.urey_bradley_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(
                        options,
                        "Urey-Bradley potential",
                        &mut dropped.urey_bradley_terms,
                    )?;
                }
            },
            PotentialTerm::ImproperHarmonic {
                atoms,
                force_constant_kj_per_mol_rad2,
                equilibrium,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::ImproperHarmonic {
                        atoms,
                        force_constant_kj_per_mol_rad2: *force_constant_kj_per_mol_rad2,
                        equilibrium: *equilibrium,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.improper_harmonic_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(
                        options,
                        "harmonic improper potential",
                        &mut dropped.improper_harmonic_terms,
                    )?;
                }
            },
            PotentialTerm::DihedralPeriodic {
                atoms,
                kind,
                force_constant_kj_per_mol,
                periodicity,
                phase,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::DihedralPeriodic {
                        atoms,
                        kind: *kind,
                        force_constant_kj_per_mol: *force_constant_kj_per_mol,
                        periodicity: *periodicity,
                        phase: *phase,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.dihedral_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "dihedral potential", &mut dropped.dihedral_terms)?;
                }
            },
            PotentialTerm::DihedralRyckaertBellemans {
                atoms,
                coefficients_kj_per_mol,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::DihedralRyckaertBellemans {
                        atoms,
                        coefficients_kj_per_mol: *coefficients_kj_per_mol,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.dihedral_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "dihedral potential", &mut dropped.dihedral_terms)?;
                }
            },
            PotentialTerm::DihedralTabulated {
                atoms,
                table,
                scale,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::DihedralTabulated {
                        atoms,
                        table: *table,
                        scale: *scale,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.dihedral_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "dihedral potential", &mut dropped.dihedral_terms)?;
                }
            },
            PotentialTerm::PositionRestraint {
                atoms,
                force_constants_kj_per_mol_nm2,
                reference_nm,
                source,
            } => {
                if let RemapStatus::Kept(atoms) = remap_atoms_status(*atoms, atom_map) {
                    terms.push(PotentialTerm::PositionRestraint {
                        atoms,
                        force_constants_kj_per_mol_nm2: *force_constants_kj_per_mol_nm2,
                        reference_nm: *reference_nm,
                        source: source.clone(),
                    });
                } else {
                    dropped.position_restraint_terms += 1;
                }
            }
            PotentialTerm::FlatBottomRestraint { atoms, .. } => {
                if let RemapStatus::Kept(kept) = remap_atoms_status(*atoms, atom_map) {
                    let mut term = term.clone();
                    if let PotentialTerm::FlatBottomRestraint { atoms, .. } = &mut term {
                        *atoms = kept;
                    }
                    terms.push(term);
                } else {
                    dropped.position_restraint_terms += 1;
                }
            }
            PotentialTerm::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                source,
            } => {
                if let Some((first, second)) = remap_pair(atoms[0], atoms[1], atom_map) {
                    terms.push(PotentialTerm::NonbondedLj126 {
                        atoms: [first, second],
                        sigma: *sigma,
                        epsilon_kj_per_mol: *epsilon_kj_per_mol,
                        source: source.clone(),
                    });
                } else {
                    dropped.lj_terms += 1;
                }
            }
            PotentialTerm::NonbondedCoulomb {
                atoms,
                charge_product_e2,
                source,
            } => {
                if let Some((first, second)) = remap_pair(atoms[0], atoms[1], atom_map) {
                    terms.push(PotentialTerm::NonbondedCoulomb {
                        atoms: [first, second],
                        charge_product_e2: *charge_product_e2,
                        source: source.clone(),
                    });
                } else {
                    dropped.coulomb_terms += 1;
                }
            }
            PotentialTerm::Cmap {
                atoms,
                grid,
                source,
            } => match remap_atoms_status(*atoms, atom_map) {
                RemapStatus::Kept(atoms) => {
                    terms.push(PotentialTerm::Cmap {
                        atoms,
                        grid: *grid,
                        source: source.clone(),
                    });
                }
                RemapStatus::Outside => dropped.cmap_terms += 1,
                RemapStatus::Crossing => {
                    allow_crossing(options, "CMAP potential", &mut dropped.cmap_terms)?;
                }
            },
        }
    }
    // Compact CMAP grids to only those referenced by kept CMAP terms, preserving
    // original grid index order so full-system permutations round-trip identically.
    let mut used_grids = vec![false; input.hamiltonian.cmap_grids.len()];
    for term in &terms {
        if let PotentialTerm::Cmap { grid, .. } = term {
            if let Some(slot) = used_grids.get_mut(*grid) {
                *slot = true;
            }
        }
    }
    let mut grid_remap = vec![0_usize; input.hamiltonian.cmap_grids.len()];
    let mut cmap_grids = Vec::new();
    for (old_index, used) in used_grids.into_iter().enumerate() {
        if used {
            grid_remap[old_index] = cmap_grids.len();
            cmap_grids.push(input.hamiltonian.cmap_grids[old_index].clone());
        }
    }
    for term in &mut terms {
        if let PotentialTerm::Cmap { grid, .. } = term {
            *grid = grid_remap[*grid];
        }
    }
    // Tables likewise.
    let mut used_tables = terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralTabulated { table, .. } => Some(*table),
            _ => None,
        })
        .collect::<Vec<_>>();
    used_tables.sort_unstable();
    used_tables.dedup();
    for term in &mut terms {
        if let PotentialTerm::DihedralTabulated { table, .. } = term {
            *table = used_tables.partition_point(|used| *used < *table);
        }
    }
    let torsion_tables = used_tables
        .into_iter()
        .map(|table| input.hamiltonian.torsion_tables[table].clone())
        .collect();
    let pairwise = input
        .hamiltonian
        .pairwise
        .as_ref()
        .map(|pairwise| slice_pairwise(pairwise, atom_map, dropped));
    Ok(Hamiltonian {
        terms,
        cmap_grids,
        torsion_tables,
        pairwise,
        nonbonded: input.hamiltonian.nonbonded.clone(),
        settings: input.hamiltonian.settings.clone(),
    })
}

/// Keeps the full atom-type table so type indexes stay valid.
fn slice_pairwise(
    source: &PairwiseNonbonded,
    atom_map: &AtomMappings,
    dropped: &mut DroppedTerms,
) -> PairwiseNonbonded {
    let kept = &atom_map.new_to_old_atoms;
    dropped.pairwise_atoms += source.charges_e.len() - kept.len();
    let mut excluded = source
        .excluded
        .iter()
        .filter_map(|pair| remap_pair(pair[0], pair[1], atom_map))
        .map(|(first, second)| [first.min(second), first.max(second)])
        .collect::<Vec<_>>();
    excluded.sort_unstable();
    PairwiseNonbonded {
        charges_e: kept
            .iter()
            .map(|atom| source.charges_e[atom.index()])
            .collect(),
        type_indexes: kept
            .iter()
            .map(|atom| source.type_indexes[atom.index()])
            .collect(),
        type_count: source.type_count,
        lj: source.lj.clone(),
        excluded,
        source: source.source.clone(),
    }
}

/// Copies the listed atoms of a frame in the given order.
///
/// Step, time, and cell are kept; velocities and forces are kept when present.
pub fn select_frame_atoms(frame: &Frame, atoms: &[AtomId]) -> MolResult<Frame> {
    if atoms
        .iter()
        .any(|atom| atom.index() >= frame.particle_count())
    {
        return Err(MolError::invalid("selected atom is outside the frame"));
    }
    let positions = select_components(frame.positions(), atoms)?;
    let mut sliced = Frame::new(positions)?;
    if let Some(velocities) = frame.velocities() {
        sliced.set_velocities(Some(select_components(velocities, atoms)?))?;
    }
    if let Some(forces) = frame.forces() {
        sliced.set_forces(Some(select_components(forces, atoms)?))?;
    }
    sliced.set_step(frame.step());
    sliced.set_time(frame.time())?;
    sliced.set_cell(frame.cell().copied())?;
    Ok(sliced)
}

fn select_components(values: &[f64], atoms: &[AtomId]) -> MolResult<Vec<f64>> {
    let value_count = atoms
        .len()
        .checked_mul(3)
        .ok_or_else(|| MolError::invalid("slice coordinate array size overflows"))?;
    let mut selected = Vec::with_capacity(value_count);
    for atom in atoms {
        let offset = atom.index() * 3;
        selected.extend_from_slice(&values[offset..offset + 3]);
    }
    Ok(selected)
}

fn remap_pair(first: AtomId, second: AtomId, mappings: &AtomMappings) -> Option<(AtomId, AtomId)> {
    Some((
        mappings.old_to_new_atoms[first.index()]?,
        mappings.old_to_new_atoms[second.index()]?,
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RemapStatus<T> {
    Kept(T),
    Outside,
    Crossing,
}

fn remap_pair_status(
    first: AtomId,
    second: AtomId,
    mappings: &AtomMappings,
) -> RemapStatus<(AtomId, AtomId)> {
    match (
        mappings.old_to_new_atoms[first.index()],
        mappings.old_to_new_atoms[second.index()],
    ) {
        (Some(first), Some(second)) => RemapStatus::Kept((first, second)),
        (None, None) => RemapStatus::Outside,
        _ => RemapStatus::Crossing,
    }
}

fn remap_atoms_status<const N: usize>(
    atoms: [AtomId; N],
    mappings: &AtomMappings,
) -> RemapStatus<[AtomId; N]> {
    let mut kept = 0;
    let mut remapped = [AtomId::from_raw(0); N];
    for (index, atom) in atoms.into_iter().enumerate() {
        if let Some(new_atom) = mappings.old_to_new_atoms[atom.index()] {
            kept += 1;
            remapped[index] = new_atom;
        }
    }
    if kept == 0 {
        RemapStatus::Outside
    } else if kept == N {
        RemapStatus::Kept(remapped)
    } else {
        RemapStatus::Crossing
    }
}

fn allow_crossing(options: SliceOptions, description: &str, dropped: &mut usize) -> MolResult<()> {
    match options.boundary {
        BoundaryPolicy::RequireComplete => Err(MolError::invalid(format!(
            "slice would cut a {description}; use DropCrossingTerms to allow it"
        ))),
        BoundaryPolicy::DropCrossingTerms => {
            *dropped += 1;
            Ok(())
        }
    }
}
