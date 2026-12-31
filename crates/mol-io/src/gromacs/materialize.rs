use std::collections::{HashMap, HashSet, VecDeque};

use mol_core::{
    Angle, AtomId, BondOrder, Length, Mass, MolError, MolResult, NewAtom, ResidueId,
    StructureBuilder,
};
use mol_model::{
    BoundaryCondition, CmapGrid, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian,
    LjParameters, LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch,
    PotentialTerm, SimulationSettings, TopologyBuilder,
};

use super::parse::{RawAtomType, RawLj, RawMolecule, RawTopology};
use super::{
    GromacsAtomType, GromacsDefaults, GromacsMoleculeInstance, GromacsPositionRestraint,
    GromacsTabulatedDihedral, GromacsTopology,
};

pub(crate) fn expand(
    raw: RawTopology,
    max_nonbonded_pairs: usize,
    max_atoms: usize,
) -> MolResult<GromacsTopology> {
    let defaults = raw
        .defaults
        .as_ref()
        .ok_or_else(|| MolError::invalid("GROMACS topology has no defaults"))?;
    let combination_rule = match defaults.combination_rule {
        1 => CombinationRule::C6C12Geometric,
        2 => CombinationRule::LorentzBerthelot,
        3 => CombinationRule::Geometric,
        _ => return Err(MolError::invalid("unsupported GROMACS combination rule")),
    };
    let atom_type_map = raw
        .atom_types
        .iter()
        .enumerate()
        .map(|(index, atom_type)| (atom_type.name.as_str(), index))
        .collect::<HashMap<_, _>>();
    let molecule_map = raw
        .molecules
        .iter()
        .map(|molecule| (molecule.name.as_str(), molecule))
        .collect::<HashMap<_, _>>();
    let total_atoms = raw
        .molecule_counts
        .iter()
        .try_fold(0_usize, |total, (name, count)| {
            let molecule = molecule_map
                .get(name.as_str())
                .ok_or_else(|| MolError::invalid(format!("unknown molecule type {name}")))?;
            total
                .checked_add(
                    molecule
                        .atoms
                        .len()
                        .checked_mul(*count)
                        .ok_or_else(|| MolError::invalid("molecule atom count overflow"))?,
                )
                .ok_or_else(|| MolError::invalid("molecule atom count overflow"))
        })?;
    if total_atoms == 0 {
        return Err(MolError::invalid("GROMACS system contains no atoms"));
    }
    if total_atoms > max_atoms {
        return Err(MolError::invalid(format!(
            "GROMACS atom count {total_atoms} exceeds the configured cap {max_atoms}"
        )));
    }

    let mut structure = StructureBuilder::new();
    let mut topology = TopologyBuilder::new();
    let mut terms = Vec::new();
    let mut cmap_remap = HashMap::<usize, usize>::new();
    let mut cmap_grids = Vec::new();
    let mut position_restraints = Vec::new();
    let mut tabulated_dihedrals = Vec::new();
    let mut structure_bonds = HashSet::new();
    let mut global_exclusions = HashSet::new();
    let mut global_exceptions = HashSet::new();
    let mut topology_dihedrals = HashSet::new();
    let mut global_atom_types = Vec::with_capacity(total_atoms);
    let mut global_charges = Vec::with_capacity(total_atoms);
    let mut molecule_instances = Vec::new();
    let mut nonbonded_pair_count = 0_usize;

    for (instance_index, (molecule_name, count)) in raw.molecule_counts.iter().enumerate() {
        let molecule = molecule_map
            .get(molecule_name.as_str())
            .ok_or_else(|| MolError::invalid(format!("unknown molecule type {molecule_name}")))?;
        let adjacency = molecule_adjacency(molecule);
        // Bond distances up to the exclusion range, for pairs with first < second.
        let mut distances = HashMap::new();
        for start in 0..molecule.atoms.len() {
            for (atom, distance) in bond_distances(&adjacency, start, molecule.nrexcl.max(3)) {
                if start < atom {
                    distances.insert((start, atom), distance);
                }
            }
        }
        for copy in 0..*count {
            let atom_offset = structure.atoms.len();
            let chain = structure.add_chain(
                molecule_name.clone(),
                Some(format!("gromacs-{instance_index}-{copy}")),
            )?;
            let mut residues = HashMap::<(i32, String), ResidueId>::new();
            let mut local_to_global = Vec::with_capacity(molecule.atoms.len());
            for atom in &molecule.atoms {
                let residue_key = (atom.residue_number, atom.residue_name.clone());
                let residue = if let Some(residue) = residues.get(&residue_key) {
                    *residue
                } else {
                    let residue = structure.add_residue(
                        atom.residue_name.clone(),
                        Some(atom.residue_number),
                        Some(chain),
                    )?;
                    residues.insert(residue_key, residue);
                    residue
                };
                let atom_type_index = atom_type_map
                    .get(atom.atom_type.as_str())
                    .copied()
                    .ok_or_else(|| {
                        MolError::invalid(format!("unknown atom type {}", atom.atom_type))
                    })?;
                let element = raw.atom_types[atom_type_index]
                    .atomic_number
                    .and_then(element_from_atomic_number)
                    .or_else(|| infer_element(&atom.name));
                let mut new_atom = NewAtom::new(atom.name.clone())
                    .with_residue(residue, Some(chain))
                    .with_source_number(
                        u32::try_from(structure.atoms.len() + 1)
                            .map_err(|_| MolError::invalid("too many GROMACS atoms"))?,
                    )
                    .with_mass(Mass::new(atom.mass));
                if let Some(element) = element {
                    new_atom = new_atom.with_element(element);
                }
                let global = structure.add_atom(new_atom)?;
                local_to_global.push(global);
                global_atom_types.push(atom_type_index);
                global_charges.push(atom.charge);
            }

            for bond in &molecule.bonds {
                let first = local_to_global[bond.first];
                let second = local_to_global[bond.second];
                add_structure_bond(&mut structure, &mut structure_bonds, first, second)?;
                topology.add_bond(first, second)?;
                terms.push(PotentialTerm::BondHarmonic {
                    atoms: [first, second],
                    force_constant_kj_per_mol_nm2: bond.force_constant,
                    equilibrium: Length::new(bond.equilibrium),
                    source: bond.source.clone(),
                });
            }
            for angle in &molecule.angles {
                let atoms = [
                    local_to_global[angle.atoms[0]],
                    local_to_global[angle.atoms[1]],
                    local_to_global[angle.atoms[2]],
                ];
                topology.add_angle(atoms)?;
                terms.push(PotentialTerm::AngleHarmonic {
                    atoms,
                    force_constant_kj_per_mol_rad2: angle.force_constant,
                    equilibrium: Angle::new(angle.equilibrium_degrees.to_radians()),
                    source: angle.source.clone(),
                });
                if let Some((distance, force_constant)) = angle.urey_bradley {
                    terms.push(PotentialTerm::UreyBradley {
                        atoms,
                        force_constant_kj_per_mol_nm2: force_constant,
                        equilibrium: Length::new(distance),
                        source: format!("{} Urey-Bradley", angle.source),
                    });
                }
            }
            for cmap in &molecule.cmaps {
                let atoms = std::array::from_fn(|index| local_to_global[cmap.atoms[index]]);
                let grid = match cmap_remap.get(&cmap.grid) {
                    Some(grid) => *grid,
                    None => {
                        let raw_grid = &raw.cmap_types[cmap.grid];
                        cmap_grids.push(CmapGrid::new(
                            raw_grid.size,
                            raw_grid.energies_kj_per_mol.clone(),
                        )?);
                        cmap_remap.insert(cmap.grid, cmap_grids.len() - 1);
                        cmap_grids.len() - 1
                    }
                };
                terms.push(PotentialTerm::Cmap {
                    atoms,
                    grid,
                    source: cmap.source.clone(),
                });
            }
            for dihedral in &molecule.dihedrals {
                let atoms = [
                    local_to_global[dihedral.atoms[0]],
                    local_to_global[dihedral.atoms[1]],
                    local_to_global[dihedral.atoms[2]],
                    local_to_global[dihedral.atoms[3]],
                ];
                let kind = match dihedral.kind {
                    super::parse::RawDihedralKind::Proper => DihedralKind::Proper,
                    super::parse::RawDihedralKind::Improper => DihedralKind::Improper,
                    super::parse::RawDihedralKind::ImproperHarmonic => DihedralKind::Improper,
                };
                let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
                let canonical = match kind {
                    DihedralKind::Proper => atoms.min(reversed),
                    DihedralKind::Improper => atoms,
                };
                if topology_dihedrals.insert((canonical, kind)) {
                    topology.add_dihedral(atoms, kind)?;
                }
                if dihedral.kind == super::parse::RawDihedralKind::ImproperHarmonic {
                    terms.push(PotentialTerm::ImproperHarmonic {
                        atoms,
                        force_constant_kj_per_mol_rad2: dihedral.force_constant,
                        equilibrium: Angle::new(dihedral.phase_degrees.to_radians()),
                        source: dihedral.source.clone(),
                    });
                } else {
                    terms.push(PotentialTerm::DihedralPeriodic {
                        atoms,
                        kind,
                        force_constant_kj_per_mol: dihedral.force_constant,
                        periodicity: dihedral.multiplicity,
                        phase: Angle::new(dihedral.phase_degrees.to_radians()),
                        source: dihedral.source.clone(),
                    });
                }
            }
            for dihedral in &molecule.ryckaert_bellemans {
                let atoms = dihedral.atoms.map(|atom| local_to_global[atom]);
                let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
                if topology_dihedrals.insert((atoms.min(reversed), DihedralKind::Proper)) {
                    topology.add_dihedral(atoms, DihedralKind::Proper)?;
                }
                terms.push(PotentialTerm::DihedralRyckaertBellemans {
                    atoms,
                    coefficients_kj_per_mol: dihedral.coefficients,
                    source: dihedral.source.clone(),
                });
            }
            for dihedral in &molecule.tabulated {
                let atoms = dihedral.atoms.map(|atom| local_to_global[atom]);
                let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
                if topology_dihedrals.insert((atoms.min(reversed), DihedralKind::Proper)) {
                    topology.add_dihedral(atoms, DihedralKind::Proper)?;
                }
                tabulated_dihedrals.push(GromacsTabulatedDihedral {
                    atoms,
                    table: dihedral.table,
                    scale: dihedral.scale,
                    source: dihedral.source.clone(),
                });
            }
            position_restraints.extend(molecule.position_restraints.iter().map(|restraint| {
                GromacsPositionRestraint {
                    atom: local_to_global[restraint.atom],
                    potential: restraint.potential,
                    source: restraint.source.clone(),
                }
            }));
            for constraint in &molecule.constraints {
                let first = local_to_global[constraint.first];
                let second = local_to_global[constraint.second];
                if constraint.is_bond {
                    add_structure_bond(&mut structure, &mut structure_bonds, first, second)?;
                }
                topology.add_constraint(first, second, Length::new(constraint.distance))?;
            }
            for site in &molecule.virtual_sites {
                let atom = local_to_global[site.atom];
                let parents = site
                    .parents
                    .iter()
                    .map(|parent| local_to_global[*parent])
                    .collect::<Vec<_>>();
                topology.add_virtual_site_with_geometry(atom, parents, site.geometry.clone())?;
            }

            let listed_exclusions = molecule
                .exclusions
                .iter()
                .map(|(first, second)| pair_key(*first, *second))
                .collect::<HashSet<_>>();
            let mut explicit_pairs = HashMap::<(usize, usize), &super::parse::RawPair>::new();
            for pair in &molecule.pairs {
                let key = pair_key(pair.first, pair.second);
                if explicit_pairs.insert(key, pair).is_some() {
                    return Err(MolError::invalid(format!(
                        "molecule {} has duplicate pair {} {}",
                        molecule.name,
                        pair.first + 1,
                        pair.second + 1
                    )));
                }
                let excluded = listed_exclusions.contains(&key)
                    || distances
                        .get(&key)
                        .is_some_and(|distance| *distance <= molecule.nrexcl);
                if !excluded {
                    return Err(MolError::unsupported(format!(
                        "molecule {}: pair {} {} is not excluded, so GROMACS would add it to the ordinary interaction instead of replacing that",
                        molecule.name,
                        pair.first + 1,
                        pair.second + 1
                    )));
                }
            }
            // gen-pairs only supplies parameters for pairs listed in [ pairs ]; it
            // never adds interactions to the list.
            let exception_keys = explicit_pairs.keys().copied().collect::<HashSet<_>>();
            let mut exclusion_keys = HashSet::new();
            for (pair, distance) in &distances {
                if *distance <= molecule.nrexcl && !exception_keys.contains(pair) {
                    exclusion_keys.insert(*pair);
                }
            }
            for (first, second) in &molecule.exclusions {
                let key = pair_key(*first, *second);
                if exception_keys.contains(&key) {
                    // An explicit exclusion marker is redundant for a 1-4
                    // pair, but writers using nrexcl 0 need it to keep the
                    // pair out of the ordinary nonbonded sum.
                    continue;
                }
                exclusion_keys.insert(key);
            }
            let mut exclusion_keys = exclusion_keys.into_iter().collect::<Vec<_>>();
            exclusion_keys.sort_unstable();
            for (first, second) in exclusion_keys {
                let first = local_to_global[first];
                let second = local_to_global[second];
                topology.add_exclusion(first, second)?;
                global_exclusions.insert(pair_key(first.index(), second.index()));
            }
            let mut exception_keys = exception_keys.into_iter().collect::<Vec<_>>();
            exception_keys.sort_unstable();
            for (first, second) in exception_keys {
                let first_global = local_to_global[first];
                let second_global = local_to_global[second];
                let first_type = raw.atom_types[global_atom_types[first_global.index()]]
                    .name
                    .as_str();
                let second_type = raw.atom_types[global_atom_types[second_global.index()]]
                    .name
                    .as_str();
                let explicit_lj = explicit_pairs
                    .get(&(first, second))
                    .and_then(|pair| pair.explicit_lj)
                    .or_else(|| {
                        raw.pair_types
                            .get(&type_pair_key(first_type, second_type))
                            .copied()
                    });
                let (lj_sigma, lj_epsilon, lj_scale, override_lj) = if let Some(lj) = explicit_lj {
                    let (sigma, epsilon) = convert_lj(defaults.combination_rule, lj)?;
                    (sigma, epsilon, 1.0, true)
                } else {
                    let first_parameters = &raw.atom_types[global_atom_types[first_global.index()]];
                    let second_parameters =
                        &raw.atom_types[global_atom_types[second_global.index()]];
                    let (sigma, epsilon) = combine_lj(
                        defaults.combination_rule,
                        first_parameters,
                        second_parameters,
                    )?;
                    (sigma, epsilon * defaults.fudge_lj, defaults.fudge_lj, false)
                };
                // A zero sigma means the pair has no Lennard-Jones interaction.
                let override_lj = override_lj && lj_sigma > 0.0;
                let charge_scale = explicit_pairs
                    .get(&(first, second))
                    .and_then(|pair| pair.charge_scale)
                    .unwrap_or(defaults.fudge_qq);
                let charge_product = if let (Some(pair), Some(first_charge), Some(second_charge)) = (
                    explicit_pairs.get(&(first, second)),
                    explicit_pairs
                        .get(&(first, second))
                        .and_then(|pair| pair.first_charge),
                    explicit_pairs
                        .get(&(first, second))
                        .and_then(|pair| pair.second_charge),
                ) {
                    first_charge * second_charge * pair.charge_scale.unwrap_or(defaults.fudge_qq)
                } else {
                    global_charges[first_global.index()]
                        * global_charges[second_global.index()]
                        * charge_scale
                };
                topology.add_exception_with_parameters(
                    first_global,
                    second_global,
                    charge_scale,
                    lj_scale,
                    explicit_pairs
                        .get(&(first, second))
                        .and_then(|pair| pair.first_charge)
                        .map(|_| charge_product),
                    override_lj.then_some(Length::new(lj_sigma)),
                    override_lj.then_some(lj_epsilon),
                )?;
                global_exceptions.insert(pair_key(first_global.index(), second_global.index()));
                nonbonded_pair_count += 1;
                check_pair_cap(nonbonded_pair_count, max_nonbonded_pairs)?;
                if lj_epsilon != 0.0 {
                    terms.push(PotentialTerm::NonbondedLj126 {
                        atoms: [first_global, second_global],
                        sigma: Length::new(lj_sigma),
                        epsilon_kj_per_mol: lj_epsilon,
                        source: explicit_pairs.get(&(first, second)).map_or_else(
                            || "gromacs 1-4 pair".to_owned(),
                            |pair| pair.source.clone(),
                        ),
                    });
                }
                if charge_product != 0.0 {
                    terms.push(PotentialTerm::NonbondedCoulomb {
                        atoms: [first_global, second_global],
                        charge_product_e2: charge_product,
                        source: "gromacs 1-4 Coulomb".to_owned(),
                    });
                }
            }
            molecule_instances.push(GromacsMoleculeInstance {
                name: molecule.name.clone(),
                count: 1,
                atom_offset,
                atom_count: molecule.atoms.len(),
            });
        }
    }

    let mut used_types = Vec::<usize>::new();
    let mut known_types = HashMap::new();
    let type_indexes = global_atom_types
        .iter()
        .map(|index| {
            *known_types.entry(*index).or_insert_with(|| {
                used_types.push(*index);
                used_types.len() - 1
            })
        })
        .collect::<Vec<_>>();
    check_pair_cap(
        nonbonded_pair_count + used_types.len() * (used_types.len() + 1) / 2,
        max_nonbonded_pairs,
    )?;
    let lj = PairwiseNonbonded::build_table(used_types.len(), |low, high| {
        let first = &raw.atom_types[used_types[low]];
        let second = &raw.atom_types[used_types[high]];
        let (sigma, epsilon) = raw
            .nonbond_params
            .get(&type_pair_key(&first.name, &second.name))
            .copied()
            .map_or_else(
                || combine_lj(defaults.combination_rule, first, second),
                |lj| convert_lj(defaults.combination_rule, lj),
            )?;
        Ok(LjParameters::new(Length::new(sigma), epsilon))
    })?;
    let pairwise = PairwiseNonbonded {
        charges_e: global_charges,
        type_indexes,
        type_count: used_types.len(),
        lj,
        excluded: PairwiseNonbonded::excluded_pairs(&topology),
        source: "GROMACS atom types and nonbond_params".to_owned(),
    };

    let hamiltonian = Hamiltonian {
        terms,
        cmap_grids,
        torsion_tables: Vec::new(),
        pairwise: Some(pairwise),
        nonbonded: NonbondedRules {
            combination_rule,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14: defaults.fudge_qq,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14: defaults.fudge_lj,
        },
        settings: SimulationSettings {
            boundary: BoundaryCondition::Unknown,
            long_range_electrostatics: LongRangeElectrostatics::Unknown,
            cutoff: None,
            pme: None,
            force_switch: ForceSwitch::None,
            lj_potential_switch: PotentialSwitch::None,
            coulomb_potential_switch: PotentialSwitch::None,
            switch_distance: None,
            dielectric_constant: None,
            reaction_field_dielectric_constant: None,
        },
    };
    let structure = structure.build();
    let topology = topology.build();
    topology.validate(&structure)?;
    hamiltonian.validate(&structure)?;

    Ok(GromacsTopology {
        structure,
        topology,
        hamiltonian,
        system_name: raw.system_name,
        defaults: GromacsDefaults {
            nonbonded_function: defaults.nonbonded_function,
            combination_rule: defaults.combination_rule,
            gen_pairs: defaults.gen_pairs,
            fudge_lj: defaults.fudge_lj,
            fudge_qq: defaults.fudge_qq,
            source: defaults.source.clone(),
        },
        atom_types: raw
            .atom_types
            .into_iter()
            .map(|atom_type| GromacsAtomType {
                name: atom_type.name,
                bonded_type: atom_type.bonded_type,
                atomic_number: atom_type.atomic_number,
                mass: atom_type.mass,
                charge: atom_type.charge,
                v: atom_type.v,
                w: atom_type.w,
                source: atom_type.source,
            })
            .collect(),
        molecule_instances,
        position_restraints,
        tabulated_dihedrals,
        warnings: vec![
            "MDP settings were not applied; boundary and long-range electrostatics remain unknown"
                .to_owned(),
        ],
        source_files: raw.source_files,
    })
}

fn check_pair_cap(count: usize, cap: usize) -> MolResult<()> {
    if count > cap {
        Err(MolError::invalid(format!(
            "GROMACS exceptions plus Lennard-Jones type pairs exceed the configured cap {cap}"
        )))
    } else {
        Ok(())
    }
}

fn molecule_adjacency(molecule: &RawMolecule) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); molecule.atoms.len()];
    for bond in &molecule.bonds {
        adjacency[bond.first].push(bond.second);
        adjacency[bond.second].push(bond.first);
    }
    for constraint in molecule.constraints.iter().filter(|item| item.is_bond) {
        adjacency[constraint.first].push(constraint.second);
        adjacency[constraint.second].push(constraint.first);
    }
    adjacency
}

/// Atoms within `limit` bonds of `start`, with their bond distance.
fn bond_distances(adjacency: &[Vec<usize>], start: usize, limit: usize) -> HashMap<usize, usize> {
    let mut distances = HashMap::from([(start, 0)]);
    let mut queue = VecDeque::from([(start, 0)]);
    while let Some((atom, distance)) = queue.pop_front() {
        if distance >= limit {
            continue;
        }
        for &neighbor in &adjacency[atom] {
            distances.entry(neighbor).or_insert_with(|| {
                queue.push_back((neighbor, distance + 1));
                distance + 1
            });
        }
    }
    distances
}

fn add_structure_bond(
    structure: &mut StructureBuilder,
    bonds: &mut HashSet<(usize, usize)>,
    first: AtomId,
    second: AtomId,
) -> MolResult<()> {
    let key = pair_key(first.index(), second.index());
    if bonds.insert(key) {
        structure.add_bond(first, second, BondOrder::Single)?;
    }
    Ok(())
}

fn combine_lj(rule: u32, first: &RawAtomType, second: &RawAtomType) -> MolResult<(f64, f64)> {
    match rule {
        1 => {
            let c6 = (first.v * second.v).sqrt();
            let c12 = (first.w * second.w).sqrt();
            convert_c6_c12(c6, c12)
        }
        2 => Ok(((first.v + second.v) / 2.0, (first.w * second.w).sqrt())),
        3 => Ok(((first.v * second.v).sqrt(), (first.w * second.w).sqrt())),
        _ => Err(MolError::invalid("unsupported GROMACS combination rule")),
    }
}

fn convert_lj(rule: u32, lj: RawLj) -> MolResult<(f64, f64)> {
    match rule {
        1 => convert_c6_c12(lj.v, lj.w),
        2 | 3 => {
            if lj.v == 0.0 && lj.w == 0.0 {
                return Ok((0.0, 0.0));
            }
            if !lj.v.is_finite() || lj.v <= 0.0 || !lj.w.is_finite() || lj.w < 0.0 {
                return Err(MolError::invalid("invalid explicit GROMACS LJ parameters"));
            }
            Ok((lj.v, lj.w))
        }
        _ => Err(MolError::invalid("unsupported GROMACS combination rule")),
    }
}

fn convert_c6_c12(c6: f64, c12: f64) -> MolResult<(f64, f64)> {
    if c6 == 0.0 && c12 == 0.0 {
        return Ok((0.0, 0.0));
    }
    if !c6.is_finite() || c6 <= 0.0 || !c12.is_finite() || c12 <= 0.0 {
        return Err(MolError::invalid("C6 and C12 must be positive and finite"));
    }
    let sigma = (c12 / c6).powf(1.0 / 6.0);
    let epsilon = c6 * c6 / (4.0 * c12);
    if !sigma.is_finite() || sigma <= 0.0 || !epsilon.is_finite() || epsilon < 0.0 {
        return Err(MolError::invalid(
            "converted GROMACS LJ parameters are invalid",
        ));
    }
    Ok((sigma, epsilon))
}

fn pair_key(first: usize, second: usize) -> (usize, usize) {
    if first <= second {
        (first, second)
    } else {
        (second, first)
    }
}

fn type_pair_key(first: &str, second: &str) -> (String, String) {
    if first <= second {
        (first.to_owned(), second.to_owned())
    } else {
        (second.to_owned(), first.to_owned())
    }
}

fn infer_element(name: &str) -> Option<String> {
    name.chars()
        .find(|character| character.is_alphabetic())
        .map(|character| character.to_ascii_uppercase().to_string())
}

fn element_from_atomic_number(number: u16) -> Option<String> {
    mol_core::element_symbol(u8::try_from(number).ok()?).map(str::to_owned)
}
