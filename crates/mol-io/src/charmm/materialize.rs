//! Materializes CHARMM PSF topology and parameters into the common IR.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use mol_core::{
    Angle, BondOrder, Frame, Length, Mass, MolError, MolResult, NewAtom, StructureBuilder,
};
use mol_model::{
    BoundaryCondition, CmapGrid, CombinationRule, DihedralKind, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialTerm, SimulationSettings,
    TopologyBuilder,
};

use super::parameters::CharmmParameters;
use super::psf::{self, CharmmPsf};
use super::{read_text, CharmmCrdReader, CharmmReadOptions, CharmmSystem};

#[derive(Debug, Clone, Default)]
pub struct CharmmSystemReader;

impl CharmmSystemReader {
    pub fn read_paths(
        psf_path: impl AsRef<Path>,
        crd_path: impl AsRef<Path>,
        parameter_paths: &[PathBuf],
        options: CharmmReadOptions,
    ) -> MolResult<CharmmSystem> {
        let coordinates = CharmmCrdReader::read_path(crd_path, None, options.max_input_bytes)?;
        Self::read_with_coordinates(psf_path, coordinates, parameter_paths, options)
    }

    /// Takes coordinates in PSF order from any other source.
    pub fn read_with_coordinates(
        psf_path: impl AsRef<Path>,
        coordinates: Frame,
        parameter_paths: &[PathBuf],
        options: CharmmReadOptions,
    ) -> MolResult<CharmmSystem> {
        if parameter_paths.is_empty() {
            return Err(MolError::invalid(
                "CHARMM PSF loading requires at least one parameter file",
            ));
        }
        let psf_text = read_text(psf_path.as_ref(), options.max_input_bytes)?;
        let psf = psf::parse(&psf_text, options.max_atoms)?;
        let parameters = CharmmParameters::read(parameter_paths, options.max_input_bytes)?;
        if coordinates.particle_count() != psf.atoms.len() {
            return Err(MolError::invalid(format!(
                "the PSF has {} atom(s) but the coordinates have {}",
                psf.atoms.len(),
                coordinates.particle_count()
            )));
        }
        materialize(psf, parameters, coordinates, &options)
    }
}

fn materialize(
    psf: CharmmPsf,
    parameters: CharmmParameters,
    coordinates: Frame,
    options: &CharmmReadOptions,
) -> MolResult<CharmmSystem> {
    let mut structure = StructureBuilder::new();
    let mut topology = TopologyBuilder::new();
    let mut terms = Vec::new();
    let mut chains = HashMap::<String, mol_core::ChainId>::new();
    let mut residues = HashMap::<(String, i32, String), mol_core::ResidueId>::new();
    let mut atoms = Vec::with_capacity(psf.atoms.len());

    for atom in &psf.atoms {
        let segment = if atom.segment.is_empty() {
            "SYSTEM"
        } else {
            &atom.segment
        };
        let chain = match chains.get(segment) {
            Some(chain) => *chain,
            None => {
                let chain =
                    structure.add_chain(segment.to_owned(), Some(format!("charmm-{segment}")))?;
                chains.insert(segment.to_owned(), chain);
                chain
            }
        };
        let residue_key = (
            segment.to_owned(),
            atom.residue_number,
            atom.residue_name.clone(),
        );
        let residue = match residues.get(&residue_key) {
            Some(residue) => *residue,
            None => {
                let residue = structure.add_residue(
                    atom.residue_name.clone(),
                    Some(atom.residue_number),
                    Some(chain),
                )?;
                residues.insert(residue_key, residue);
                residue
            }
        };
        let mut new_atom = NewAtom::new(atom.name.clone())
            .with_residue(residue, Some(chain))
            .with_source_number(atom.serial as u32)
            .with_mass(Mass::new(atom.mass));
        if let Some(element) = element_from_mass(atom.mass) {
            new_atom = new_atom.with_element(element);
        }
        atoms.push(structure.add_atom(new_atom)?);
    }

    for bond in &psf.bonds {
        let first = atoms[bond[0]];
        let second = atoms[bond[1]];
        structure.add_bond(first, second, BondOrder::Single)?;
        topology.add_bond(first, second)?;
        let param =
            parameters.bond([&psf.atoms[bond[0]].atom_type, &psf.atoms[bond[1]].atom_type])?;
        push_term(
            &mut terms,
            PotentialTerm::BondHarmonic {
                atoms: [first, second],
                force_constant_kj_per_mol_nm2: param.force_constant,
                equilibrium: Length::new(param.equilibrium),
                source: "CHARMM BONDS".to_owned(),
            },
            options,
        )?;
    }

    for angle in &psf.angles {
        let atom_ids = [atoms[angle[0]], atoms[angle[1]], atoms[angle[2]]];
        topology.add_angle(atom_ids)?;
        let param = parameters.angle([
            &psf.atoms[angle[0]].atom_type,
            &psf.atoms[angle[1]].atom_type,
            &psf.atoms[angle[2]].atom_type,
        ])?;
        push_term(
            &mut terms,
            PotentialTerm::AngleHarmonic {
                atoms: atom_ids,
                force_constant_kj_per_mol_rad2: param.force_constant,
                equilibrium: Angle::new(param.equilibrium_degrees.to_radians()),
                source: "CHARMM ANGLES".to_owned(),
            },
            options,
        )?;
        if let (Some(force_constant), Some(equilibrium)) =
            (param.ub_force_constant, param.ub_equilibrium)
        {
            push_term(
                &mut terms,
                PotentialTerm::UreyBradley {
                    atoms: atom_ids,
                    force_constant_kj_per_mol_nm2: force_constant,
                    equilibrium: Length::new(equilibrium),
                    source: "CHARMM ANGLES Urey-Bradley".to_owned(),
                },
                options,
            )?;
        }
    }

    for dihedral in &psf.dihedrals {
        let atom_ids = [
            atoms[dihedral[0]],
            atoms[dihedral[1]],
            atoms[dihedral[2]],
            atoms[dihedral[3]],
        ];
        topology.add_dihedral(atom_ids, DihedralKind::Proper)?;
        for param in parameters.dihedrals([
            &psf.atoms[dihedral[0]].atom_type,
            &psf.atoms[dihedral[1]].atom_type,
            &psf.atoms[dihedral[2]].atom_type,
            &psf.atoms[dihedral[3]].atom_type,
        ])? {
            push_term(
                &mut terms,
                PotentialTerm::DihedralPeriodic {
                    atoms: atom_ids,
                    kind: DihedralKind::Proper,
                    force_constant_kj_per_mol: param.force_constant,
                    periodicity: param.periodicity,
                    phase: Angle::new(param.phase_degrees.to_radians()),
                    source: "CHARMM DIHEDRALS".to_owned(),
                },
                options,
            )?;
        }
    }

    for improper in &psf.impropers {
        let atom_ids = [
            atoms[improper[0]],
            atoms[improper[1]],
            atoms[improper[2]],
            atoms[improper[3]],
        ];
        topology.add_dihedral(atom_ids, DihedralKind::Improper)?;
        let param = parameters.improper([
            &psf.atoms[improper[0]].atom_type,
            &psf.atoms[improper[1]].atom_type,
            &psf.atoms[improper[2]].atom_type,
            &psf.atoms[improper[3]].atom_type,
        ])?;
        push_term(
            &mut terms,
            PotentialTerm::ImproperHarmonic {
                atoms: atom_ids,
                force_constant_kj_per_mol_rad2: param.force_constant,
                equilibrium: Angle::new(param.equilibrium_degrees.to_radians()),
                source: "CHARMM IMPROPER".to_owned(),
            },
            options,
        )?;
    }

    let mut cmap_grids = Vec::new();
    let mut cmap_indexes = HashMap::<*const super::parameters::CmapParam, usize>::new();
    for term in &psf.cmap_terms {
        if term[4] != term[1] || term[5] != term[2] || term[6] != term[3] {
            return Err(MolError::invalid(
                "CHARMM CMAP cross-term does not share three atoms",
            ));
        }
        let types = std::array::from_fn(|index| psf.atoms[term[index]].atom_type.as_str());
        let param = parameters.cmap(types)?;
        let key = param as *const _;
        let grid = if let Some(index) = cmap_indexes.get(&key) {
            *index
        } else {
            let index = cmap_grids.len();
            cmap_grids.push(CmapGrid::new(
                param.size,
                param.energies_kj_per_mol.clone(),
            )?);
            cmap_indexes.insert(key, index);
            index
        };
        push_term(
            &mut terms,
            PotentialTerm::Cmap {
                atoms: [
                    atoms[term[0]],
                    atoms[term[1]],
                    atoms[term[2]],
                    atoms[term[3]],
                    atoms[term[7]],
                ],
                grid,
                source: "CHARMM CMAP".to_owned(),
            },
            options,
        )?;
    }

    let adjacency = bond_adjacency(&psf);
    let mut excluded = HashSet::new();
    for (first, neighbors) in adjacency.iter().enumerate() {
        for second in neighbors {
            excluded.insert(pair(first, *second));
            for third in &adjacency[*second] {
                if first != *third {
                    excluded.insert(pair(first, *third));
                }
            }
        }
    }
    let mut sorted_exclusions = excluded.iter().copied().collect::<Vec<_>>();
    sorted_exclusions.sort_unstable();
    for (first, second) in sorted_exclusions {
        topology.add_exclusion(atoms[first], atoms[second])?;
    }

    let mut used_types = Vec::<String>::new();
    let mut known_types = HashMap::<String, usize>::new();
    let mut type_indexes = Vec::with_capacity(psf.atoms.len());
    for atom in &psf.atoms {
        let index = *known_types
            .entry(atom.atom_type.clone())
            .or_insert_with(|| {
                used_types.push(atom.atom_type.clone());
                used_types.len() - 1
            });
        type_indexes.push(index);
    }
    let type_parameters = used_types
        .iter()
        .map(|name| parameters.nonbonded(name))
        .collect::<MolResult<Vec<_>>>()?;
    let lj = PairwiseNonbonded::build_table(used_types.len(), |low, high| {
        let first = &used_types[low];
        let second = &used_types[high];
        if let Some(param) = parameters.nbfix.get(&ordered_pair(first, second)) {
            Ok(LjParameters::new(
                Length::new(param.sigma_nm),
                param.epsilon_kj_per_mol,
            ))
        } else {
            let first = type_parameters[low];
            let second = type_parameters[high];
            Ok(LjParameters::new(
                Length::new((first.sigma_nm + second.sigma_nm) / 2.0),
                (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt(),
            ))
        }
    })?;

    let mut exception_pairs = HashSet::new();
    for dihedral in &psf.dihedrals {
        let key = pair(dihedral[0], dihedral[3]);
        if !excluded.contains(&key) {
            exception_pairs.insert(key);
        }
    }
    let mut exceptions = exception_pairs.iter().copied().collect::<Vec<_>>();
    exceptions.sort_unstable();
    for (first, second) in exceptions {
        let first_type = type_indexes[first];
        let second_type = type_indexes[second];
        let first_param = type_parameters[first_type];
        let second_param = type_parameters[second_type];
        let override_lj = parameters.nbfix.get(&ordered_pair(
            &used_types[first_type],
            &used_types[second_type],
        ));
        let (sigma, epsilon) = if let Some(param) = override_lj {
            (param.sigma14_nm, param.epsilon14_kj_per_mol)
        } else {
            (
                (first_param.sigma14_nm + second_param.sigma14_nm) / 2.0,
                (first_param.epsilon14_kj_per_mol * second_param.epsilon14_kj_per_mol).sqrt(),
            )
        };
        let charge_product = psf.atoms[first].charge * psf.atoms[second].charge;
        let first = atoms[first];
        let second = atoms[second];
        topology.add_exception_with_parameters(
            first,
            second,
            1.0,
            1.0,
            Some(charge_product),
            Some(Length::new(sigma)),
            Some(epsilon),
        )?;
        if epsilon != 0.0 {
            push_term(
                &mut terms,
                PotentialTerm::NonbondedLj126 {
                    atoms: [first, second],
                    sigma: Length::new(sigma),
                    epsilon_kj_per_mol: epsilon,
                    source: "CHARMM 1-4".to_owned(),
                },
                options,
            )?;
        }
        if charge_product != 0.0 {
            push_term(
                &mut terms,
                PotentialTerm::NonbondedCoulomb {
                    atoms: [first, second],
                    charge_product_e2: charge_product,
                    source: "CHARMM 1-4".to_owned(),
                },
                options,
            )?;
        }
    }

    let pairwise = PairwiseNonbonded {
        charges_e: psf.atoms.iter().map(|atom| atom.charge).collect(),
        type_indexes,
        type_count: used_types.len(),
        lj,
        excluded: PairwiseNonbonded::excluded_pairs(&topology),
        source: "CHARMM NONBONDED".to_owned(),
    };
    let hamiltonian = Hamiltonian {
        terms,
        cmap_grids,
        torsion_tables: Vec::new(),
        pairwise: Some(pairwise),
        nonbonded: NonbondedRules {
            combination_rule: CombinationRule::LorentzBerthelot,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14: 1.0,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14: 1.0,
        },
        settings: SimulationSettings {
            boundary: if coordinates.cell().is_some() {
                BoundaryCondition::Periodic
            } else {
                BoundaryCondition::NonPeriodic
            },
            long_range_electrostatics: LongRangeElectrostatics::None,
            cutoff: None,
            pme: None,
            force_switch: mol_model::ForceSwitch::None,
            lj_potential_switch: mol_model::PotentialSwitch::None,
            coulomb_potential_switch: mol_model::PotentialSwitch::None,
            switch_distance: None,
            dielectric_constant: None,
            reaction_field_dielectric_constant: None,
        },
    };
    let structure = structure.build();
    let topology = topology.build();
    topology.validate(&structure)?;
    hamiltonian.validate(&structure)?;
    coordinates.validate()?;
    if coordinates.particle_count() != structure.atoms.len() {
        return Err(MolError::invalid(
            "CHARMM coordinate and topology atom counts disagree",
        ));
    }
    Ok(CharmmSystem {
        structure,
        topology,
        hamiltonian,
        coordinates,
        warnings: vec![
            "CHARMM PSF does not store run settings; nonperiodic NoCutoff settings were assumed"
                .to_owned(),
        ],
    })
}

fn push_term(
    terms: &mut Vec<PotentialTerm>,
    term: PotentialTerm,
    options: &CharmmReadOptions,
) -> MolResult<()> {
    if terms.len() >= options.max_terms {
        return Err(MolError::invalid(
            "CHARMM potential term count exceeds the configured limit",
        ));
    }
    terms.push(term);
    Ok(())
}

fn bond_adjacency(psf: &CharmmPsf) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); psf.atoms.len()];
    for bond in &psf.bonds {
        adjacency[bond[0]].push(bond[1]);
        adjacency[bond[1]].push(bond[0]);
    }
    adjacency
}

fn pair(first: usize, second: usize) -> (usize, usize) {
    (first.min(second), first.max(second))
}

fn ordered_pair(first: &str, second: &str) -> (String, String) {
    if first <= second {
        (first.to_owned(), second.to_owned())
    } else {
        (second.to_owned(), first.to_owned())
    }
}

/// PSF files store no elements, and names such as CLA or CAL are ambiguous.
fn element_from_mass(mass: f64) -> Option<&'static str> {
    const ELEMENTS: [(&str, f64); 21] = [
        ("H", 1.008),
        ("Li", 6.94),
        ("C", 12.011),
        ("N", 14.007),
        ("O", 15.999),
        ("F", 18.998),
        ("Na", 22.990),
        ("Mg", 24.305),
        ("Al", 26.982),
        ("P", 30.974),
        ("S", 32.06),
        ("Cl", 35.45),
        ("K", 39.098),
        ("Ca", 40.078),
        ("Fe", 55.845),
        ("Zn", 65.38),
        ("Br", 79.904),
        ("Rb", 85.468),
        ("Cd", 112.414),
        ("I", 126.904),
        ("Cs", 132.905),
    ];
    // Half of the smallest gap in the table, between K and Ca, is 0.49.
    ELEMENTS
        .iter()
        .find(|(_, reference)| (mass - reference).abs() < 0.4)
        .map(|(symbol, _)| *symbol)
}
