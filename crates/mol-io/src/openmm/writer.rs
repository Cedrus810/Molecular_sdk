use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{Cell, MolError, MolResult, Periodicity};
use mol_model::{
    BoundaryCondition, ExceptionPair, ForceSwitch, LongRangeElectrostatics, PairwiseNonbonded,
    PmeSettings, PotentialSwitch, PotentialTerm,
};

use super::restraint::{FlatBottomForm, RestraintForm};
use super::table::expression;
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

/// `CustomNonbondedForce::CutoffPeriodic`.
const CUSTOM_CUTOFF_PERIODIC: u32 = 2;

struct MethodSettings {
    method: u32,
    cutoff: f64,
    use_switching: bool,
    switching_distance: f64,
    rf_dielectric: f64,
    ewald_tolerance: f64,
    alpha: f64,
    nx: u32,
    ny: u32,
    nz: u32,
}

fn system_to_text(system: &OpenMMSystem) -> MolResult<String> {
    system.structure.validate()?;
    system.topology.validate(&system.structure)?;
    system.hamiltonian.validate(&system.structure)?;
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
    if let Some(pairwise) = &system.hamiltonian.pairwise {
        write_nonbonded_force(&mut output, system, &method)?;
        if has_lj_overrides(pairwise)? {
            write_custom_nonbonded_force(&mut output, system, &method)?;
        }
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
                | "CMAPTorsionForce"
                | "NonbondedForce"
                | "CustomNonbondedForce"
                | "CustomTorsionForce"
                | "RBTorsionForce"
                | "CustomExternalForce"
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
    if settings.coulomb_potential_switch == PotentialSwitch::Switch {
        return Err(MolError::unsupported(
            "OpenMM applies its switching function to Lennard-Jones interactions only",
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
    let (ewald_tolerance, alpha, nx, ny, nz) = if method == 4 {
        let cutoff = settings
            .cutoff
            .ok_or_else(|| MolError::invalid("OpenMM PME requires an explicit cutoff"))?
            .as_nm();
        match settings.pme {
            None => (0.0005, 0.0, 0, 0, 0),
            Some(pme) => {
                if pme.fourier_spacing_nm.is_some() {
                    return Err(MolError::unsupported(
                        "OpenMM cannot preserve GROMACS fourierspacing; supply explicit grid dimensions",
                    ));
                }
                if pme.interpolation_order.is_some_and(|order| order != 5) {
                    return Err(MolError::unsupported(
                        "OpenMM PME uses fifth-order interpolation and cannot preserve another order",
                    ));
                }
                let grid_count = [pme.nx, pme.ny, pme.nz].into_iter().flatten().count();
                if pme.beta_per_nm.is_none() && grid_count != 0 {
                    return Err(MolError::unsupported(
                        "OpenMM cannot preserve PME grid dimensions without an explicit alpha",
                    ));
                }
                if let Some(beta) = pme.beta_per_nm {
                    match (pme.nx, pme.ny, pme.nz) {
                        (Some(nx), Some(ny), Some(nz)) => (0.0005, beta, nx, ny, nz),
                        (None, None, None) => (
                            PmeSettings::openmm_tolerance_from_beta(beta, cutoff)?,
                            0.0,
                            0,
                            0,
                            0,
                        ),
                        _ => {
                            return Err(MolError::unsupported(
                                "OpenMM PME requires all three grid dimensions or none",
                            ));
                        }
                    }
                } else {
                    (0.0005, 0.0, 0, 0, 0)
                }
            }
        }
    } else {
        (0.0005, 0.0, 0, 0, 0)
    };
    Ok(MethodSettings {
        method,
        cutoff: settings.cutoff.map_or(1.0, |cutoff| cutoff.as_nm()),
        use_switching,
        switching_distance: settings
            .switch_distance
            .map_or(-1.0, |distance| distance.as_nm()),
        rf_dielectric,
        ewald_tolerance,
        alpha,
        nx,
        ny,
        nz,
    })
}

fn validate_nonbonded(system: &OpenMMSystem) -> MolResult<()> {
    let site_atoms = system
        .topology
        .virtual_sites
        .iter()
        .map(|site| site.atom.index())
        .collect::<HashSet<_>>();
    for (index, atom) in system.structure.atoms.iter().enumerate() {
        let mass = atom.mass.ok_or_else(|| {
            MolError::invalid(format!("OpenMM particle {} has no mass", atom.id.index()))
        })?;
        if !mass.as_da().is_finite() {
            return Err(MolError::invalid(format!(
                "OpenMM particle {} mass must be finite",
                atom.id.index()
            )));
        }
        if site_atoms.contains(&index) {
            if mass.as_da() != 0.0 {
                return Err(MolError::invalid(
                    "OpenMM virtual-site particles must have zero mass",
                ));
            }
        } else if mass.as_da() <= 0.0 {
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
            if pairwise.lj_parameters(low, low).is_none()
                || pairwise.lj_parameters(high, high).is_none()
                || pairwise.lj_parameters(low, high).is_none()
            {
                return Err(MolError::invalid(
                    "OpenMM Lennard-Jones type table is incomplete",
                ));
            }
        }
    }
    Ok(())
}

fn has_lj_overrides(pairwise: &PairwiseNonbonded) -> MolResult<bool> {
    for high in 0..pairwise.type_count {
        for low in 0..high {
            let first = pairwise.lj_parameters(low, low).ok_or_else(|| {
                MolError::invalid("OpenMM Lennard-Jones type table is incomplete")
            })?;
            let second = pairwise.lj_parameters(high, high).ok_or_else(|| {
                MolError::invalid("OpenMM Lennard-Jones type table is incomplete")
            })?;
            let mixed = pairwise.lj_parameters(low, high).ok_or_else(|| {
                MolError::invalid("OpenMM Lennard-Jones type table is incomplete")
            })?;
            let epsilon = (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt();
            let sigma = (first.sigma.as_nm() + second.sigma.as_nm()) / 2.0;
            if !close(mixed.epsilon_kj_per_mol, epsilon)
                || (epsilon != 0.0 && !close(mixed.sigma.as_nm(), sigma))
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn validate_bonded_terms(system: &OpenMMSystem) -> MolResult<()> {
    let mut bond_terms = HashMap::<_, _>::new();
    let mut angle_terms = HashMap::<_, _>::new();
    let mut dihedral_terms = HashMap::<_, Vec<_>>::new();
    let mut improper_terms = HashMap::<_, ()>::new();
    let mut urey_bradley_terms = HashMap::<_, ()>::new();
    let constrained = system
        .topology
        .constraints
        .iter()
        .map(|constraint| pair_index(constraint.atoms[0].index(), constraint.atoms[1].index()))
        .collect::<HashSet<_>>();
    for term in &system.hamiltonian.terms {
        match term {
            PotentialTerm::BondHarmonic { atoms, .. } => {
                let key = pair_index(atoms[0].index(), atoms[1].index());
                if constrained.contains(&key) {
                    return Err(MolError::invalid(
                        "OpenMM constrained bonds must not retain harmonic bond terms",
                    ));
                }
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
            PotentialTerm::UreyBradley { atoms, .. } => {
                let key = angle_key([atoms[0].index(), atoms[1].index(), atoms[2].index()]);
                if urey_bradley_terms.insert(key, ()).is_some() {
                    return Err(MolError::invalid("duplicate OpenMM Urey-Bradley term"));
                }
            }
            PotentialTerm::ImproperHarmonic { atoms, .. } => {
                let key = dihedral_key([
                    atoms[0].index(),
                    atoms[1].index(),
                    atoms[2].index(),
                    atoms[3].index(),
                ]);
                if improper_terms.insert(key, ()).is_some() {
                    return Err(MolError::invalid("duplicate OpenMM harmonic improper term"));
                }
            }
            PotentialTerm::DihedralPeriodic { atoms, .. }
            | PotentialTerm::DihedralRyckaertBellemans { atoms, .. }
            | PotentialTerm::DihedralTabulated { atoms, .. } => {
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
        .filter(|bond| {
            !constrained.contains(&pair_index(bond.atoms[0].index(), bond.atoms[1].index()))
        })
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
    if !urey_bradley_terms
        .keys()
        .all(|key| topology_angles.contains(key))
    {
        return Err(MolError::invalid(
            "OpenMM Urey-Bradley terms must belong to topology angles",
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
        topology_dihedrals.insert(key);
    }
    if !dihedral_terms
        .into_keys()
        .all(|key| topology_dihedrals.contains(&key))
        || !improper_terms
            .into_keys()
            .all(|key| topology_dihedrals.contains(&key))
    {
        return Err(MolError::invalid(
            "OpenMM torsion terms do not match topology dihedrals",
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
    let sites = system
        .topology
        .virtual_sites
        .iter()
        .map(|site| (site.atom.index(), site))
        .collect::<HashMap<_, _>>();
    for (index, atom) in system.structure.atoms.iter().enumerate() {
        let mass = atom
            .mass
            .ok_or_else(|| MolError::invalid("OpenMM particle mass is missing"))?;
        if let Some(site) = sites.get(&index) {
            output.push_str(&format!(
                "    <Particle mass=\"{}\">\n",
                number(mass.as_da())
            ));
            match &site.geometry {
                mol_model::VirtualSiteGeometry::Linear { weights } if weights.len() == 2 => {
                    output.push_str(&format!(
                        "      <TwoParticleAverageSite p1=\"{}\" p2=\"{}\" w1=\"{}\" w2=\"{}\"/>\n",
                        site.parents[0].index(),
                        site.parents[1].index(),
                        number(weights[0]),
                        number(weights[1])
                    ));
                }
                mol_model::VirtualSiteGeometry::Linear { weights } if weights.len() == 3 => {
                    output.push_str(&format!(
                        "      <ThreeParticleAverageSite p1=\"{}\" p2=\"{}\" p3=\"{}\" w1=\"{}\" w2=\"{}\" w3=\"{}\"/>\n",
                        site.parents[0].index(),
                        site.parents[1].index(),
                        site.parents[2].index(),
                        number(weights[0]),
                        number(weights[1]),
                        number(weights[2])
                    ));
                }
                mol_model::VirtualSiteGeometry::OutOfPlane {
                    weights,
                    cross_coefficient,
                } if (weights[0] + weights[1] + weights[2] - 1.0).abs() <= 1.0e-12 => {
                    output.push_str(&format!(
                        "      <OutOfPlaneSite p1=\"{}\" p2=\"{}\" p3=\"{}\" w12=\"{}\" w13=\"{}\" wc=\"{}\"/>\n",
                        site.parents[0].index(),
                        site.parents[1].index(),
                        site.parents[2].index(),
                        number(weights[1]),
                        number(weights[2]),
                        number(*cross_coefficient)
                    ));
                }
                mol_model::VirtualSiteGeometry::LocalFrame {
                    origin,
                    x,
                    y,
                    position_nm,
                } => {
                    output.push_str("      <LocalCoordinatesSite");
                    for (index, parent) in site.parents.iter().enumerate() {
                        output.push_str(&format!(" p{}=\"{}\"", index + 1, parent.index()));
                    }
                    for (index, value) in position_nm.iter().enumerate() {
                        output.push_str(&format!(" pos{}=\"{}\"", index + 1, number(*value)));
                    }
                    for (name, weights) in [("wo", origin), ("wx", x), ("wy", y)] {
                        for (index, weight) in weights.iter().enumerate() {
                            output.push_str(&format!(
                                " {name}{}=\"{}\"",
                                index + 1,
                                number(*weight)
                            ));
                        }
                    }
                    output.push_str("/>\n");
                }
                _ => {
                    return Err(MolError::unsupported(
                        "OpenMM virtual sites require two or three parents",
                    ))
                }
            }
            output.push_str("    </Particle>\n");
        } else {
            output.push_str(&format!(
                "    <Particle mass=\"{}\"/>\n",
                number(mass.as_da())
            ));
        }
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

    let urey_bradley = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::UreyBradley {
                atoms,
                equilibrium,
                force_constant_kj_per_mol_nm2,
                ..
            } => Some((*atoms, *equilibrium, *force_constant_kj_per_mol_nm2)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if !urey_bradley.is_empty() {
        output.push_str("    <Force type=\"HarmonicBondForce\" version=\"2\" forceGroup=\"3\" name=\"urey_bradley\" usesPeriodic=\"0\">\n");
        output.push_str("      <Bonds>\n");
        for (atoms, equilibrium, force_constant) in urey_bradley {
            output.push_str(&format!(
                "        <Bond p1=\"{}\" p2=\"{}\" d=\"{}\" k=\"{}\"/>\n",
                atoms[0].index(),
                atoms[2].index(),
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
    let impropers = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::ImproperHarmonic {
                atoms,
                equilibrium,
                force_constant_kj_per_mol_rad2,
                ..
            } => Some((*atoms, *equilibrium, *force_constant_kj_per_mol_rad2)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if !impropers.is_empty() {
        output.push_str("    <Force type=\"CustomTorsionForce\" version=\"3\" forceGroup=\"4\" name=\"impropers\" usesPeriodic=\"0\" energy=\"k*min(dtheta, 2*pi-dtheta)^2; dtheta = abs(theta-theta0);pi = 3.141593;\">\n");
        output.push_str("      <PerTorsionParameters>\n        <Parameter name=\"k\"/>\n        <Parameter name=\"theta0\"/>\n      </PerTorsionParameters>\n      <GlobalParameters/>\n      <EnergyParameterDerivatives/>\n      <Torsions>\n");
        for (atoms, equilibrium, force_constant) in impropers {
            output.push_str(&format!(
                "        <Torsion p1=\"{}\" p2=\"{}\" p3=\"{}\" p4=\"{}\" param1=\"{}\" param2=\"{}\"/>\n",
                atoms[0].index(),
                atoms[1].index(),
                atoms[2].index(),
                atoms[3].index(),
                // The expression has no factor of one half.
                number(force_constant / 2.0),
                number(equilibrium.as_rad())
            ));
        }
        output.push_str("      </Torsions>\n");
        output.push_str("    </Force>\n");
    }
    write_cmap_force(output, system)?;
    write_ryckaert_bellemans_force(output, system);
    write_tabulated_torsions(output, system);
    write_position_restraints(output, system)?;
    write_flat_bottom_restraints(output, system)
}

fn write_ryckaert_bellemans_force(output: &mut String, system: &OpenMMSystem) {
    let mut torsions = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralRyckaertBellemans {
                atoms,
                coefficients_kj_per_mol,
                ..
            } => Some((atoms, coefficients_kj_per_mol)),
            _ => None,
        })
        .peekable();
    if torsions.peek().is_none() {
        return;
    }
    output.push_str("    <Force type=\"RBTorsionForce\" version=\"2\" forceGroup=\"0\" name=\"rb_torsions\" usesPeriodic=\"0\">\n      <Torsions>\n");
    for (atoms, coefficients) in torsions {
        output.push_str("        <Torsion");
        for (index, atom) in atoms.iter().enumerate() {
            output.push_str(&format!(" p{}=\"{}\"", index + 1, atom.index()));
        }
        for (index, coefficient) in coefficients.iter().enumerate() {
            output.push_str(&format!(" c{index}=\"{}\"", number(*coefficient)));
        }
        output.push_str("/>\n");
    }
    output.push_str("      </Torsions>\n    </Force>\n");
}

/// One force for every table in use.
fn write_tabulated_torsions(output: &mut String, system: &OpenMMSystem) {
    for (index, table) in system.hamiltonian.torsion_tables.iter().enumerate() {
        let mut torsions = system
            .hamiltonian
            .terms
            .iter()
            .filter_map(|term| match term {
                PotentialTerm::DihedralTabulated {
                    atoms,
                    table,
                    scale,
                    ..
                } if *table == index => Some((atoms, scale)),
                _ => None,
            })
            .peekable();
        if torsions.peek().is_none() {
            continue;
        }
        output.push_str(&format!(
            "    <Force type=\"CustomCompoundBondForce\" version=\"3\" forceGroup=\"0\" name=\"tabulated_torsions_{index}\" particles=\"4\" usesPeriodic=\"0\" energy=\"{}\">\n      <PerBondParameters>\n        <Parameter name=\"k\"/>\n      </PerBondParameters>\n      <GlobalParameters/>\n      <EnergyParameterDerivatives/>\n      <Bonds>\n",
            expression(table)
        ));
        for (atoms, scale) in torsions {
            output.push_str("        <Bond");
            for (index, atom) in atoms.iter().enumerate() {
                output.push_str(&format!(" p{}=\"{}\"", index + 1, atom.index()));
            }
            output.push_str(&format!(" param1=\"{}\"/>\n", number(*scale)));
        }
        output.push_str("      </Bonds>\n      <Functions>\n        <Function name=\"c\" type=\"Discrete1DFunction\" version=\"1\">\n          <Values>\n");
        for value in table.coefficients().as_flattened() {
            output.push_str(&format!("            <Value v=\"{}\"/>\n", number(*value)));
        }
        output.push_str(
            "          </Values>\n        </Function>\n      </Functions>\n    </Force>\n",
        );
    }
}

fn write_position_restraints(output: &mut String, system: &OpenMMSystem) -> MolResult<()> {
    let restraints = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::PositionRestraint {
                atoms: [atom],
                force_constants_kj_per_mol_nm2,
                reference_nm,
                ..
            } => Some((atom, force_constants_kj_per_mol_nm2, reference_nm)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if restraints.is_empty() {
        return Ok(());
    }
    let even = restraints.iter().all(|(_, [x, y, z], _)| x == y && y == z);
    let periodic = system.hamiltonian.settings.boundary == BoundaryCondition::Periodic;
    let rectangular = is_rectangular(system);
    if periodic && !even && !rectangular {
        return Err(MolError::unsupported(
            "OpenMM position restraints with different constants per axis require a rectangular cell",
        ));
    }
    let form = RestraintForm::ALL
        .into_iter()
        .find(|form| form.periodic == periodic && form.even == even)
        .ok_or_else(|| MolError::invalid("no OpenMM restraint expression applies"))?;
    open_external_force(
        output,
        "position_restraints",
        form.energy,
        form.parameters(),
    );
    for (atom, constants, reference) in restraints {
        output.push_str(&format!("        <Particle index=\"{}\"", atom.index()));
        let constants = if even {
            &constants[..1]
        } else {
            &constants[..]
        };
        for (index, value) in constants.iter().chain(reference).enumerate() {
            output.push_str(&format!(" param{}=\"{}\"", index + 1, number(*value)));
        }
        output.push_str("/>\n");
    }
    output.push_str("      </Particles>\n    </Force>\n");
    Ok(())
}

fn is_rectangular(system: &OpenMMSystem) -> bool {
    system.cell.is_none_or(|cell| {
        (0..3).all(|row| (0..3).all(|column| row == column || cell.vectors[row][column] == 0.0))
    })
}

/// Writes a `CustomExternalForce` up to its particles.
fn open_external_force(output: &mut String, name: &str, energy: &str, parameters: &[&str]) {
    output.push_str(&format!(
        "    <Force type=\"CustomExternalForce\" version=\"1\" forceGroup=\"0\" name=\"{name}\" energy=\"{energy}\">\n      <PerParticleParameters>\n"
    ));
    for name in parameters {
        output.push_str(&format!("        <Parameter name=\"{name}\"/>\n"));
    }
    output
        .push_str("      </PerParticleParameters>\n      <GlobalParameters/>\n      <Particles>\n");
}

fn write_flat_bottom_restraints(output: &mut String, system: &OpenMMSystem) -> MolResult<()> {
    let restraints = || {
        system
            .hamiltonian
            .terms
            .iter()
            .filter_map(|term| match term {
                PotentialTerm::FlatBottomRestraint {
                    atoms: [atom],
                    axes,
                    radius_nm,
                    inverted,
                    force_constant_kj_per_mol_nm2,
                    reference_nm,
                    ..
                } => {
                    let side = if *inverted { -1.0 } else { 1.0 };
                    let action = [*force_constant_kj_per_mol_nm2, *radius_nm, side];
                    Some((atom, action, axes, reference_nm))
                }
                _ => None,
            })
    };
    if restraints().next().is_none() {
        return Ok(());
    }
    let sphere = restraints().all(|(_, _, axes, _)| *axes == [true; 3]);
    let periodic = system.hamiltonian.settings.boundary == BoundaryCondition::Periodic;
    if periodic && !sphere && !is_rectangular(system) {
        return Err(MolError::unsupported(
            "OpenMM flat-bottom restraints that ignore an axis require a rectangular cell",
        ));
    }
    let form = FlatBottomForm::ALL
        .into_iter()
        .find(|form| form.periodic == periodic && form.sphere == sphere)
        .ok_or_else(|| MolError::invalid("no OpenMM restraint expression applies"))?;
    open_external_force(
        output,
        "flat_bottom_restraints",
        form.energy,
        form.parameters(),
    );
    for (atom, action, axes, reference) in restraints() {
        output.push_str(&format!("        <Particle index=\"{}\"", atom.index()));
        let axes = axes.map(|used| f64::from(u8::from(used)));
        let axes = if sphere { &[][..] } else { &axes[..] };
        for (index, value) in action.iter().chain(axes).chain(reference).enumerate() {
            output.push_str(&format!(" param{}=\"{}\"", index + 1, number(*value)));
        }
        output.push_str("/>\n");
    }
    output.push_str("      </Particles>\n    </Force>\n");
    Ok(())
}

/// `CMAPTorsionForce`: grids in OpenMM layout (0-degree origin, psi outer) and
/// one `Torsion` per CMAP term with `b1..b3` repeating `a2..a4`.
fn write_cmap_force(output: &mut String, system: &OpenMMSystem) -> MolResult<()> {
    let grids = &system.hamiltonian.cmap_grids;
    let torsions = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::Cmap { atoms, grid, .. } => Some((*atoms, *grid)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if grids.is_empty() && torsions.is_empty() {
        return Ok(());
    }
    output.push_str("    <Force type=\"CMAPTorsionForce\" version=\"2\" forceGroup=\"0\" name=\"cmap\" usesPeriodic=\"0\">\n");
    output.push_str("      <Maps>\n");
    for grid in grids {
        output.push_str(&format!("        <Map size=\"{}\">\n", grid.size));
        for value in grid.to_openmm_layout()? {
            output.push_str(&format!("          <Energy e=\"{}\"/>\n", number(value)));
        }
        output.push_str("        </Map>\n");
    }
    output.push_str("      </Maps>\n");
    output.push_str("      <Torsions>\n");
    for (atoms, grid) in torsions {
        output.push_str(&format!(
            "        <Torsion map=\"{grid}\" a1=\"{}\" a2=\"{}\" a3=\"{}\" a4=\"{}\" b1=\"{}\" b2=\"{}\" b3=\"{}\" b4=\"{}\"/>\n",
            atoms[0].index(),
            atoms[1].index(),
            atoms[2].index(),
            atoms[3].index(),
            atoms[1].index(),
            atoms[2].index(),
            atoms[3].index(),
            atoms[4].index()
        ));
    }
    output.push_str("      </Torsions>\n");
    output.push_str("    </Force>\n");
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
    let custom_lj = has_lj_overrides(pairwise)?;
    if custom_lj && method.use_switching {
        return Err(MolError::unsupported(
            "OpenMM NBFIX CustomNonbondedForce writing does not support LJ switching",
        ));
    }
    output.push_str(&format!(
        "    <Force type=\"NonbondedForce\" version=\"4\" forceGroup=\"0\" name=\"nonbonded\" method=\"{}\" cutoff=\"{}\" useSwitchingFunction=\"{}\" switchingDistance=\"{}\" ewaldTolerance=\"{}\" rfDielectric=\"{}\" dispersionCorrection=\"0\" exceptionsUsePeriodic=\"{}\" includeDirectSpace=\"1\" alpha=\"{}\" nx=\"{}\" ny=\"{}\" nz=\"{}\" ljAlpha=\"0\" ljnx=\"0\" ljny=\"0\" ljnz=\"0\" recipForceGroup=\"-1\">\n",
        method.method,
        number(method.cutoff),
        bool_number(method.use_switching),
        number(method.switching_distance),
        number(method.ewald_tolerance),
        number(method.rf_dielectric),
        0,
        number(method.alpha),
        method.nx,
        method.ny,
        method.nz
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
        let (sigma, epsilon) = if custom_lj || lj.epsilon_kj_per_mol == 0.0 {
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

fn write_custom_nonbonded_force(
    output: &mut String,
    system: &OpenMMSystem,
    method: &MethodSettings,
) -> MolResult<()> {
    let pairwise = system
        .hamiltonian
        .pairwise
        .as_ref()
        .ok_or_else(|| MolError::invalid("OpenMM pairwise parameters are missing"))?;
    // This force has no PME; its cutoff applies to LJ alone, as NonbondedForce
    // does with PME.
    let custom_method = match method.method {
        4 => CUSTOM_CUTOFF_PERIODIC,
        other => other,
    };
    output.push_str(&format!(
        "    <Force type=\"CustomNonbondedForce\" version=\"3\" forceGroup=\"0\" name=\"nbfix\" method=\"{}\" cutoff=\"{}\" useSwitchingFunction=\"0\" switchingDistance=\"-1\" useLongRangeCorrection=\"0\" energy=\"(a/r6)^2-b/r6; r6=r^6;a=acoef(type1, type2);b=bcoef(type1, type2)\">\n",
        custom_method, number(method.cutoff)
    ));
    output.push_str("      <PerParticleParameters>\n        <Parameter name=\"type\"/>\n      </PerParticleParameters>\n      <GlobalParameters/>\n      <ComputedValues/>\n      <EnergyParameterDerivatives/>\n      <Particles>\n");
    for type_index in &pairwise.type_indexes {
        output.push_str(&format!("        <Particle param1=\"{}\"/>\n", type_index));
    }
    output.push_str("      </Particles>\n      <Exclusions>\n");
    for pair in &pairwise.excluded {
        output.push_str(&format!(
            "        <Exclusion p1=\"{}\" p2=\"{}\"/>\n",
            pair[0].index(),
            pair[1].index()
        ));
    }
    output.push_str("      </Exclusions>\n      <Functions>\n");
    let size = pairwise.type_count;
    // The expression squares a, so a = 2 sqrt(epsilon) sigma^6.
    for name in ["acoef", "bcoef"] {
        output.push_str(&format!(
            "        <Function name=\"{name}\" type=\"Discrete2DFunction\" version=\"1\" xsize=\"{size}\" ysize=\"{size}\">\n          <Values>\n"
        ));
        for high in 0..size {
            for low in 0..size {
                let lj = pairwise.lj_parameters(low, high).ok_or_else(|| {
                    MolError::invalid("OpenMM Lennard-Jones type table is incomplete")
                })?;
                let sigma6 = lj.sigma.as_nm().powi(6);
                let coefficient = if name == "acoef" {
                    2.0 * lj.epsilon_kj_per_mol.sqrt() * sigma6
                } else {
                    4.0 * lj.epsilon_kj_per_mol * sigma6
                };
                output.push_str(&format!(
                    "            <Value v=\"{}\"/>\n",
                    number(coefficient)
                ));
            }
        }
        output.push_str("          </Values>\n        </Function>\n");
    }
    output.push_str("      </Functions>\n      <InteractionGroups/>\n    </Force>\n");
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
