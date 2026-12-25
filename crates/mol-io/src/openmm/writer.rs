use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{Cell, MolError, MolResult, Periodicity};
use mol_model::{
    BoundaryCondition, CombinationRule, ExceptionPair, ForceSwitch, LongRangeElectrostatics,
    PairwiseNonbonded, PotentialSwitch, PotentialTerm,
};

use super::OpenMMSystem;

#[derive(Debug, Clone, Default)]
pub struct OpenMMSystemWriter;

impl OpenMMSystemWriter {
    pub fn write_path(path: impl AsRef<Path>, system: &OpenMMSystem) -> MolResult<()> {
        let text = system_to_text(system)?;
        fs::write(path, text)
            .map_err(|error| MolError::io(format!("cannot write OpenMM System XML: {error}")))
    }
}

struct MethodSettings {
    method: u32,
    cutoff: f64,
    use_switching: bool,
    switching_distance: f64,
    rf_dielectric: f64,
}

fn system_to_text(system: &OpenMMSystem) -> MolResult<String> {
    system.structure.validate()?;
    system.topology.validate(&system.structure)?;
    system.hamiltonian.validate(&system.structure)?;
    if !system.topology.virtual_sites.is_empty() {
        return Err(MolError::unsupported(
            "OpenMM writer cannot preserve virtual sites",
        ));
    }
    validate_force_types(system)?;
    let method = validate_settings(system)?;
    validate_nonbonded(system)?;
    validate_bonded_terms(system)?;

    let cell = output_cell(system)?;
    let mut output = String::from("<?xml version=\"1.0\" ?>\n");
    output.push_str("<System type=\"System\" version=\"1\">\n");
    write_cell(&mut output, &cell);
    write_particles(&mut output, system)?;
    write_constraints(&mut output, system);
    output.push_str("  <Forces>\n");
    write_bonded_forces(&mut output, system)?;
    if system.hamiltonian.pairwise.is_some() {
        write_nonbonded_force(&mut output, system, &method)?;
    }
    if system
        .force_types
        .iter()
        .any(|force| force == "CMMotionRemover")
    {
        output.push_str("    <Force type=\"CMMotionRemover\" version=\"1\" forceGroup=\"0\" name=\"center of mass\" frequency=\"1\"/>\n");
    }
    output.push_str("  </Forces>\n");
    output.push_str("</System>\n");
    Ok(output)
}

fn validate_force_types(system: &OpenMMSystem) -> MolResult<()> {
    for force in &system.force_types {
        if !matches!(
            force.as_str(),
            "HarmonicBondForce"
                | "HarmonicAngleForce"
                | "PeriodicTorsionForce"
                | "NonbondedForce"
                | "CMMotionRemover"
        ) {
            return Err(MolError::unsupported(format!(
                "OpenMM writer cannot preserve Force type {force}"
            )));
        }
    }
    Ok(())
}

fn validate_settings(system: &OpenMMSystem) -> MolResult<MethodSettings> {
    let settings = &system.hamiltonian.settings;
    if settings.boundary == BoundaryCondition::Unknown {
        return Err(MolError::invalid("OpenMM boundary condition is unknown"));
    }
    if settings.long_range_electrostatics == LongRangeElectrostatics::Unknown {
        return Err(MolError::invalid("OpenMM electrostatics method is unknown"));
    }
    if settings.force_switch != ForceSwitch::None {
        return Err(MolError::unsupported(
            "OpenMM writer cannot represent force switching",
        ));
    }
    if settings.lj_potential_switch == PotentialSwitch::Shift
        || settings.coulomb_potential_switch == PotentialSwitch::Shift
    {
        return Err(MolError::unsupported(
            "OpenMM writer cannot represent potential shifting",
        ));
    }
    if settings.lj_potential_switch != settings.coulomb_potential_switch {
        return Err(MolError::unsupported(
            "OpenMM requires the same switching function for LJ and Coulomb interactions",
        ));
    }
    let use_switching = settings.lj_potential_switch == PotentialSwitch::Switch;
    if use_switching && settings.switch_distance.is_none() {
        return Err(MolError::invalid(
            "OpenMM potential switching requires a switch distance",
        ));
    }

    let method = match (settings.boundary, settings.long_range_electrostatics) {
        (BoundaryCondition::NonPeriodic, LongRangeElectrostatics::None) => 0,
        (BoundaryCondition::NonPeriodic, LongRangeElectrostatics::ReactionField) => 1,
        (BoundaryCondition::Periodic, LongRangeElectrostatics::ReactionField) => 2,
        (BoundaryCondition::Periodic, LongRangeElectrostatics::Pme) => 4,
        (BoundaryCondition::Periodic, LongRangeElectrostatics::None) => {
            return Err(MolError::unsupported(
                "OpenMM has no periodic no-electrostatics method in the declared subset",
            ))
        }
        (BoundaryCondition::NonPeriodic, LongRangeElectrostatics::Pme)
        | (_, LongRangeElectrostatics::Cutoff) => {
            return Err(MolError::unsupported(
                "OpenMM writer cannot represent this electrostatics method",
            ))
        }
        _ => unreachable!(),
    };
    if method == 0 {
        if settings.cutoff.is_some() || use_switching {
            return Err(MolError::invalid(
                "OpenMM NoCutoff systems cannot have a cutoff or switching",
            ));
        }
    } else if settings.cutoff.is_none() {
        return Err(MolError::invalid(
            "OpenMM cutoff-based methods require a cutoff",
        ));
    }
    if settings.boundary == BoundaryCondition::Periodic && system.cell.is_none() {
        return Err(MolError::invalid(
            "periodic OpenMM systems require periodic box vectors",
        ));
    }

    let rf_dielectric = if matches!(method, 1 | 2) {
        if settings
            .dielectric_constant
            .is_some_and(|value| (value - 1.0).abs() > 1.0e-12)
        {
            return Err(MolError::unsupported(
                "OpenMM reaction-field systems require an inner dielectric constant of 1",
            ));
        }
        settings
            .reaction_field_dielectric_constant
            .filter(|value| value.is_finite() && *value > 0.0)
            .ok_or_else(|| {
                MolError::invalid(
                    "OpenMM reaction-field systems require a positive finite rfDielectric",
                )
            })?
    } else {
        if settings.dielectric_constant.is_some()
            || settings.reaction_field_dielectric_constant.is_some()
        {
            return Err(MolError::unsupported(
                "OpenMM dielectric constants do not apply to the selected method",
            ));
        }
        78.3
    };
    Ok(MethodSettings {
        method,
        cutoff: settings.cutoff.map_or(1.0, |cutoff| cutoff.as_nm()),
        use_switching,
        switching_distance: settings
            .switch_distance
            .map_or(-1.0, |distance| distance.as_nm()),
        rf_dielectric,
    })
}

fn validate_nonbonded(system: &OpenMMSystem) -> MolResult<()> {
    for atom in &system.structure.atoms {
        let mass = atom.mass.ok_or_else(|| {
            MolError::invalid(format!("OpenMM particle {} has no mass", atom.id.index()))
        })?;
        if !mass.as_da().is_finite() || mass.as_da() <= 0.0 {
            return Err(MolError::invalid(format!(
                "OpenMM particle {} mass must be positive and finite",
                atom.id.index()
            )));
        }
    }

    let Some(pairwise) = &system.hamiltonian.pairwise else {
        if !system.topology.exclusions.is_empty()
            || !system.topology.exceptions.is_empty()
            || system.hamiltonian.terms.iter().any(|term| {
                matches!(
                    term,
                    PotentialTerm::NonbondedLj126 { .. } | PotentialTerm::NonbondedCoulomb { .. }
                )
            })
        {
            return Err(MolError::invalid(
                "OpenMM nonbonded exceptions require pairwise nonbonded parameters",
            ));
        }
        return Ok(());
    };
    if system.hamiltonian.nonbonded.combination_rule != CombinationRule::LorentzBerthelot {
        return Err(MolError::unsupported(
            "OpenMM writer requires Lorentz-Berthelot nonbonded mixing",
        ));
    }
    validate_lj_table(pairwise)?;
    if pairwise.excluded != PairwiseNonbonded::excluded_pairs(&system.topology) {
        return Err(MolError::invalid(
            "OpenMM pairwise exclusions do not match topology exclusions and exceptions",
        ));
    }

    let exceptions = system
        .topology
        .exceptions
        .iter()
        .map(|exception| {
            (
                pair_index(exception.first.index(), exception.second.index()),
                exception,
            )
        })
        .collect::<HashMap<_, _>>();
    let mut lj_terms = HashMap::<_, _>::new();
    let mut coulomb_terms = HashMap::<_, _>::new();
    for term in &system.hamiltonian.terms {
        match term {
            PotentialTerm::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if lj_terms
                    .insert(key, (*sigma, *epsilon_kj_per_mol))
                    .is_some()
                {
                    return Err(MolError::invalid("duplicate OpenMM LJ exception term"));
                }
            }
            PotentialTerm::NonbondedCoulomb {
                atoms,
                charge_product_e2,
                ..
            } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if coulomb_terms.insert(key, *charge_product_e2).is_some() {
                    return Err(MolError::invalid("duplicate OpenMM Coulomb exception term"));
                }
            }
            _ => {}
        }
    }
    if lj_terms.keys().any(|key| !exceptions.contains_key(key))
        || coulomb_terms
            .keys()
            .any(|key| !exceptions.contains_key(key))
    {
        return Err(MolError::invalid(
            "OpenMM explicit nonbonded terms must belong to topology exceptions",
        ));
    }
    for (key, exception) in exceptions {
        let expected = exception_values(exception, pairwise)?;
        match (lj_terms.get(&key), coulomb_terms.get(&key)) {
            (Some((sigma, epsilon)), charge) => {
                let charge_matches = match (charge, expected.charge_product) {
                    (None, 0.0) => true,
                    (Some(value), expected) => close(*value, expected),
                    (None, _) => false,
                };
                if !close(sigma.as_nm(), expected.sigma)
                    || !close(*epsilon, expected.epsilon)
                    || !charge_matches
                {
                    return Err(MolError::invalid(format!(
                        "OpenMM exception terms do not match topology parameters for {key:?}"
                    )));
                }
            }
            (None, Some(charge)) => {
                if expected.epsilon != 0.0 || !close(*charge, expected.charge_product) {
                    return Err(MolError::invalid(format!(
                        "OpenMM exception terms do not match topology parameters for {key:?}"
                    )));
                }
            }
            (None, None) if expected.epsilon == 0.0 && expected.charge_product == 0.0 => {}
            (None, None) => {
                return Err(MolError::invalid(format!(
                    "OpenMM exception {key:?} has no explicit nonbonded terms"
                )))
            }
        }
    }
    Ok(())
}

fn validate_lj_table(pairwise: &PairwiseNonbonded) -> MolResult<()> {
    for high in 0..pairwise.type_count {
        for low in 0..high {
            let (Some(first), Some(second), Some(mixed)) = (
                pairwise.lj_parameters(low, low),
                pairwise.lj_parameters(high, high),
                pairwise.lj_parameters(low, high),
            ) else {
                return Err(MolError::invalid(
                    "OpenMM Lennard-Jones type table is incomplete",
                ));
            };
            let epsilon = (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt();
            let sigma = (first.sigma.as_nm() + second.sigma.as_nm()) / 2.0;
            if !close(mixed.epsilon_kj_per_mol, epsilon)
                || (epsilon != 0.0 && !close(mixed.sigma.as_nm(), sigma))
            {
                return Err(MolError::unsupported(
                    "OpenMM cannot preserve nonbonded type-pair overrides",
                ));
            }
        }
    }
    Ok(())
}

fn validate_bonded_terms(system: &OpenMMSystem) -> MolResult<()> {
    let mut bond_terms = HashMap::<_, _>::new();
    let mut angle_terms = HashMap::<_, _>::new();
    let mut dihedral_terms = HashMap::<_, Vec<_>>::new();
    for term in &system.hamiltonian.terms {
        match term {
            PotentialTerm::BondHarmonic { atoms, .. } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if bond_terms.insert(key, ()).is_some() {
                    return Err(MolError::invalid("duplicate OpenMM harmonic bond term"));
                }
            }
            PotentialTerm::AngleHarmonic { atoms, .. } => {
                let key = angle_key([atoms[0].index(), atoms[1].index(), atoms[2].index()]);
                if angle_terms.insert(key, ()).is_some() {
                    return Err(MolError::invalid("duplicate OpenMM harmonic angle term"));
                }
            }
            PotentialTerm::DihedralPeriodic { atoms, .. } => {
                dihedral_terms
                    .entry(dihedral_key([
                        atoms[0].index(),
                        atoms[1].index(),
                        atoms[2].index(),
                        atoms[3].index(),
                    ]))
                    .or_default()
                    .push(());
            }
            _ => {}
        }
    }
    let topology_bonds = system
        .topology
        .bonds
        .iter()
        .map(|bond| pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
        .collect::<HashSet<_>>();
    if topology_bonds != bond_terms.into_keys().collect() {
        return Err(MolError::invalid(
            "OpenMM harmonic bond terms do not match topology bonds",
        ));
    }
    let topology_angles = system
        .topology
        .angles
        .iter()
        .map(|angle| {
            angle_key([
                angle.atoms[0].index(),
                angle.atoms[1].index(),
                angle.atoms[2].index(),
            ])
        })
        .collect::<HashSet<_>>();
    if topology_angles != angle_terms.into_keys().collect() {
        return Err(MolError::invalid(
            "OpenMM harmonic angle terms do not match topology angles",
        ));
    }
    let mut topology_dihedrals = HashSet::new();
    for dihedral in &system.topology.dihedrals {
        let key = dihedral_key([
            dihedral.atoms[0].index(),
            dihedral.atoms[1].index(),
            dihedral.atoms[2].index(),
            dihedral.atoms[3].index(),
        ]);
        if !topology_dihedrals.insert(key) {
            return Err(MolError::unsupported(
                "OpenMM cannot preserve duplicate proper/improper topology dihedrals",
            ));
        }
    }
    if topology_dihedrals != dihedral_terms.into_keys().collect() {
        return Err(MolError::invalid(
            "OpenMM periodic torsion terms do not match topology dihedrals",
        ));
    }
    Ok(())
}

struct ExceptionValues {
    charge_product: f64,
    sigma: f64,
    epsilon: f64,
}

fn exception_values(
    exception: &ExceptionPair,
    pairwise: &PairwiseNonbonded,
) -> MolResult<ExceptionValues> {
    let first_type = pairwise.type_indexes[exception.first.index()];
    let second_type = pairwise.type_indexes[exception.second.index()];
    let mixed = pairwise
        .lj_parameters(first_type, second_type)
        .ok_or_else(|| MolError::invalid("OpenMM exception LJ type is out of bounds"))?;
    let (sigma, epsilon) = match (exception.lj_sigma, exception.lj_epsilon_kj_per_mol) {
        (Some(sigma), Some(epsilon)) => (sigma.as_nm(), epsilon),
        (None, None) => (
            mixed.sigma.as_nm(),
            mixed.epsilon_kj_per_mol * exception.lj_scale,
        ),
        _ => {
            return Err(MolError::invalid(
                "OpenMM exception LJ overrides must provide both sigma and epsilon",
            ))
        }
    };
    let charge_product = exception.charge_product_e2.unwrap_or_else(|| {
        pairwise.charges_e[exception.first.index()]
            * pairwise.charges_e[exception.second.index()]
            * exception.charge_scale
    });
    let (sigma, epsilon) = if epsilon == 0.0 {
        (1.0, 0.0)
    } else {
        (sigma, epsilon)
    };
    Ok(ExceptionValues {
        charge_product,
        sigma,
        epsilon,
    })
}

fn output_cell(system: &OpenMMSystem) -> MolResult<Cell> {
    if let Some(cell) = system.cell {
        cell.validate()?;
        if system.hamiltonian.settings.boundary == BoundaryCondition::Periodic
            && cell.periodicity != [Periodicity::Periodic; 3]
        {
            return Err(MolError::invalid(
                "periodic OpenMM systems require a fully periodic cell",
            ));
        }
        return Ok(cell);
    }
    Cell::orthogonal([2.0; 3], [Periodicity::NonPeriodic; 3])
}

fn write_cell(output: &mut String, cell: &Cell) {
    output.push_str("  <PeriodicBoxVectors>\n");
    for (name, vector) in ["A", "B", "C"].into_iter().zip(cell.vectors) {
        output.push_str(&format!(
            "    <{name} x=\"{}\" y=\"{}\" z=\"{}\"/>\n",
            number(vector[0]),
            number(vector[1]),
            number(vector[2])
        ));
    }
    output.push_str("  </PeriodicBoxVectors>\n");
}

fn write_particles(output: &mut String, system: &OpenMMSystem) -> MolResult<()> {
    output.push_str("  <Particles>\n");
    for atom in &system.structure.atoms {
        let mass = atom
            .mass
            .ok_or_else(|| MolError::invalid("OpenMM particle mass is missing"))?;
        output.push_str(&format!(
            "    <Particle mass=\"{}\"/>\n",
            number(mass.as_da())
        ));
    }
    output.push_str("  </Particles>\n");
    Ok(())
}

fn write_constraints(output: &mut String, system: &OpenMMSystem) {
    output.push_str("  <Constraints>\n");
    for constraint in &system.topology.constraints {
        output.push_str(&format!(
            "    <Constraint p1=\"{}\" p2=\"{}\" d=\"{}\"/>\n",
            constraint.atoms[0].index(),
            constraint.atoms[1].index(),
            number(constraint.distance.as_nm())
        ));
    }
    output.push_str("  </Constraints>\n");
}

fn write_bonded_forces(output: &mut String, system: &OpenMMSystem) -> MolResult<()> {
    let bonds = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::BondHarmonic {
                atoms,
                equilibrium,
                force_constant_kj_per_mol_nm2,
                ..
            } => Some((*atoms, *equilibrium, *force_constant_kj_per_mol_nm2)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if !bonds.is_empty() {
        output.push_str("    <Force type=\"HarmonicBondForce\" version=\"2\" forceGroup=\"0\" name=\"bonds\" usesPeriodic=\"0\">\n");
        output.push_str("      <Bonds>\n");
        for (atoms, equilibrium, force_constant) in bonds {
            output.push_str(&format!(
                "        <Bond p1=\"{}\" p2=\"{}\" d=\"{}\" k=\"{}\"/>\n",
                atoms[0].index(),
                atoms[1].index(),
                number(equilibrium.as_nm()),
                number(force_constant)
            ));
        }
        output.push_str("      </Bonds>\n");
        output.push_str("    </Force>\n");
    }

    let angles = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::AngleHarmonic {
                atoms,
                equilibrium,
                force_constant_kj_per_mol_rad2,
                ..
            } => Some((*atoms, *equilibrium, *force_constant_kj_per_mol_rad2)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if !angles.is_empty() {
        output.push_str("    <Force type=\"HarmonicAngleForce\" version=\"2\" forceGroup=\"0\" name=\"angles\" usesPeriodic=\"0\">\n");
        output.push_str("      <Angles>\n");
        for (atoms, equilibrium, force_constant) in angles {
            output.push_str(&format!(
                "        <Angle p1=\"{}\" p2=\"{}\" p3=\"{}\" a=\"{}\" k=\"{}\"/>\n",
                atoms[0].index(),
                atoms[1].index(),
                atoms[2].index(),
                number(equilibrium.as_rad()),
                number(force_constant)
            ));
        }
        output.push_str("      </Angles>\n");
        output.push_str("    </Force>\n");
    }

    let torsions = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                atoms,
                force_constant_kj_per_mol,
                periodicity,
                phase,
                ..
            } => Some((*atoms, *force_constant_kj_per_mol, *periodicity, *phase)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if !torsions.is_empty() {
        output.push_str("    <Force type=\"PeriodicTorsionForce\" version=\"2\" forceGroup=\"0\" name=\"torsions\" usesPeriodic=\"0\">\n");
        output.push_str("      <Torsions>\n");
        for (atoms, force_constant, periodicity, phase) in torsions {
            output.push_str(&format!(
                "        <Torsion p1=\"{}\" p2=\"{}\" p3=\"{}\" p4=\"{}\" periodicity=\"{}\" phase=\"{}\" k=\"{}\"/>\n",
                atoms[0].index(),
                atoms[1].index(),
                atoms[2].index(),
                atoms[3].index(),
                periodicity,
                number(phase.as_rad()),
                number(force_constant)
            ));
        }
        output.push_str("      </Torsions>\n");
        output.push_str("    </Force>\n");
    }
    Ok(())
}

fn write_nonbonded_force(
    output: &mut String,
    system: &OpenMMSystem,
    method: &MethodSettings,
) -> MolResult<()> {
    let pairwise = system
        .hamiltonian
        .pairwise
        .as_ref()
        .ok_or_else(|| MolError::invalid("OpenMM pairwise parameters are missing"))?;
    output.push_str(&format!(
        "    <Force type=\"NonbondedForce\" version=\"4\" forceGroup=\"0\" name=\"nonbonded\" method=\"{}\" cutoff=\"{}\" useSwitchingFunction=\"{}\" switchingDistance=\"{}\" ewaldTolerance=\"0.0005\" rfDielectric=\"{}\" dispersionCorrection=\"0\" exceptionsUsePeriodic=\"{}\" includeDirectSpace=\"1\" alpha=\"0\" nx=\"0\" ny=\"0\" nz=\"0\" ljAlpha=\"0\" ljnx=\"0\" ljny=\"0\" ljnz=\"0\" recipForceGroup=\"-1\">\n",
        method.method,
        number(method.cutoff),
        bool_number(method.use_switching),
        number(method.switching_distance),
        number(method.rf_dielectric),
        0
    ));
    output.push_str("      <GlobalParameters/>\n");
    output.push_str("      <ParticleOffsets/>\n");
    output.push_str("      <ExceptionOffsets/>\n");
    output.push_str("      <Particles>\n");
    for (index, charge) in pairwise.charges_e.iter().enumerate() {
        let type_index = pairwise.type_indexes[index];
        let lj = pairwise
            .lj_parameters(type_index, type_index)
            .ok_or_else(|| MolError::invalid("OpenMM particle LJ type is out of bounds"))?;
        let (sigma, epsilon) = if lj.epsilon_kj_per_mol == 0.0 {
            (1.0, 0.0)
        } else {
            (lj.sigma.as_nm(), lj.epsilon_kj_per_mol)
        };
        output.push_str(&format!(
            "        <Particle q=\"{}\" sig=\"{}\" eps=\"{}\"/>\n",
            number(*charge),
            number(sigma),
            number(epsilon)
        ));
    }
    output.push_str("      </Particles>\n");
    output.push_str("      <Exceptions>\n");
    let mut exceptions = system
        .topology
        .exclusions
        .iter()
        .map(|exclusion| {
            (
                exclusion.first.index().min(exclusion.second.index()),
                exclusion.first.index().max(exclusion.second.index()),
                0.0,
                1.0,
                0.0,
            )
        })
        .collect::<Vec<_>>();
    for exception in &system.topology.exceptions {
        let values = exception_values(exception, pairwise)?;
        exceptions.push((
            exception.first.index().min(exception.second.index()),
            exception.first.index().max(exception.second.index()),
            values.charge_product,
            values.sigma,
            values.epsilon,
        ));
    }
    exceptions.sort_by_key(|(first, second, _, _, _)| (*first, *second));
    for (first, second, charge, sigma, epsilon) in exceptions {
        output.push_str(&format!(
            "        <Exception p1=\"{first}\" p2=\"{second}\" q=\"{}\" sig=\"{}\" eps=\"{}\"/>\n",
            number(charge),
            number(sigma),
            number(epsilon)
        ));
    }
    output.push_str("      </Exceptions>\n");
    output.push_str("    </Force>\n");
    Ok(())
}

fn pair_index(first: usize, second: usize) -> (usize, usize) {
    (first.min(second), first.max(second))
}

fn angle_key(atoms: [usize; 3]) -> [usize; 3] {
    let reversed = [atoms[2], atoms[1], atoms[0]];
    atoms.min(reversed)
}

fn dihedral_key(atoms: [usize; 4]) -> [usize; 4] {
    let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
    atoms.min(reversed)
}

fn close(actual: f64, expected: f64) -> bool {
    (actual - expected).abs() <= 1.0e-12 + 1.0e-6 * expected.abs()
}

fn number(value: f64) -> String {
    value.to_string()
}

fn bool_number(value: bool) -> u8 {
    u8::from(value)
}
