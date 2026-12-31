//! CHARMM36m cases: two five-residue pieces of ubiquitin joined by an
//! arginine-aspartate salt bridge, which exercises NBFIX, Urey-Bradley terms,
//! harmonic impropers, CMAP, and separate 1-4 Lennard-Jones parameters.
//!
//! `crates/mol-io/tests/charmm.rs` compares the energy terms read from the PSF
//! with values computed by OpenMM's own CHARMM reader.

use super::cmap::{
    frame_of, other, read_input, round_to_shared_precision, run_engine, write_input, EngineFiles,
    GromacsBox, Tools,
};
use super::*;
use mol_io::{GromacsSystem, GromacsSystemWriter};

const PSF: &str = "tests/fixtures/charmm/salt-bridge.psf";
const CRD: &str = "tests/fixtures/charmm/salt-bridge.crd";
const PRM: &str = "tests/fixtures/charmm/salt-bridge.prm";
const FIXTURES: [(&str, &str); 3] = [
    (PSF, "salt-bridge.psf"),
    (CRD, "salt-bridge.crd"),
    (PRM, "salt-bridge.prm"),
];

const SWITCH_START_NM: f64 = 1.0;
const SWITCH_END_NM: f64 = 1.2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ParameterError {
    NoUreyBradley,
    ShiftedImproper,
    NoNbfix,
    Ordinary14,
}

impl ParameterError {
    pub(super) const ALL: [Self; 4] = [
        Self::NoUreyBradley,
        Self::ShiftedImproper,
        Self::NoNbfix,
        Self::Ordinary14,
    ];

    const fn slug(self) -> &'static str {
        match self {
            Self::NoUreyBradley => "no_urey_bradley",
            Self::ShiftedImproper => "improper_phase_plus_10_degrees",
            Self::NoNbfix => "no_nbfix",
            Self::Ordinary14 => "ordinary_lj_for_1_4",
        }
    }

    fn apply(self, loaded: &mut molecular_sdk::LoadedSystem) -> std::io::Result<()> {
        use mol_model::PotentialTerm;
        let hamiltonian = &mut loaded.hamiltonian;
        let pairwise = hamiltonian
            .pairwise
            .as_mut()
            .ok_or_else(|| other("CHARMM fixture has no nonbonded parameters"))?;
        match self {
            Self::NoUreyBradley => hamiltonian
                .terms
                .retain(|term| !matches!(term, PotentialTerm::UreyBradley { .. })),
            Self::ShiftedImproper => {
                for term in &mut hamiltonian.terms {
                    if let PotentialTerm::ImproperHarmonic { equilibrium, .. } = term {
                        *equilibrium =
                            mol_core::Angle::new(equilibrium.as_rad() + 10.0_f64.to_radians());
                    }
                }
            }
            Self::NoNbfix => {
                let original = pairwise.clone();
                let own = |index| {
                    original
                        .lj_parameters(index, index)
                        .ok_or_else(|| mol_core::MolError::invalid("LJ table is incomplete"))
                };
                pairwise.lj =
                    mol_model::PairwiseNonbonded::build_table(original.type_count, |low, high| {
                        let (first, second) = (own(low)?, own(high)?);
                        Ok(mol_model::LjParameters::new(
                            mol_core::Length::new(
                                (first.sigma.as_nm() + second.sigma.as_nm()) / 2.0,
                            ),
                            (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt(),
                        ))
                    })
                    .map_err(other)?;
            }
            Self::Ordinary14 => {
                let ordinary = |first: usize, second: usize| {
                    pairwise
                        .lj_parameters(pairwise.type_indexes[first], pairwise.type_indexes[second])
                        .ok_or_else(|| other("LJ table is incomplete"))
                };
                for term in &mut hamiltonian.terms {
                    if let PotentialTerm::NonbondedLj126 {
                        atoms,
                        sigma,
                        epsilon_kj_per_mol,
                        ..
                    } = term
                    {
                        let value = ordinary(atoms[0].index(), atoms[1].index())?;
                        *sigma = value.sigma;
                        *epsilon_kj_per_mol = value.epsilon_kj_per_mol;
                    }
                }
                for exception in &mut loaded.topology.exceptions {
                    let value = ordinary(exception.first.index(), exception.second.index())?;
                    exception.lj_sigma = Some(value.sigma);
                    exception.lj_epsilon_kj_per_mol = Some(value.epsilon_kj_per_mol);
                }
            }
        }
        Ok(())
    }
}

fn load(
    root: &Path,
    configuration: Configuration,
) -> std::io::Result<(molecular_sdk::LoadedSystem, Frame, GromacsBox)> {
    let mut loaded = molecular_sdk::load_system(
        &root.join(PSF),
        Some(&root.join(CRD)),
        &molecular_sdk::SystemLoadOptions {
            charmm_parameters: vec![root.join(PRM)],
            ..molecular_sdk::SystemLoadOptions::default()
        },
    )
    .map_err(|error| other(format!("SDK PSF load failed: {error}")))?;
    apply_configuration(&mut loaded, configuration)?;
    round_to_shared_precision(&mut loaded)?;
    let frame = frame_of(&loaded)?;
    let atoms = frame.positions().as_chunks::<3>().0;
    let extent = atoms
        .iter()
        .flat_map(|first| {
            atoms.iter().map(move |second| {
                (0..3)
                    .map(|axis| (first[axis] - second[axis]).powi(2))
                    .sum::<f64>()
            })
        })
        .fold(0.0, f64::max)
        .sqrt();
    let cutoff_nm = extent + 0.1;
    let gromacs_box = GromacsBox {
        cutoff_nm,
        edge_nm: 2.0 * cutoff_nm + 0.2,
    };
    Ok((loaded, frame, gromacs_box))
}

fn sdk_values(loaded: &molecular_sdk::LoadedSystem, frame: &Frame) -> std::io::Result<Values> {
    let result = loaded
        .hamiltonian
        .evaluate_reference(frame.positions())
        .map_err(other)?;
    Ok(Values {
        energy_kj_per_mol: result.energy_kj_per_mol,
        forces_kj_per_mol_nm: result.forces_kj_per_mol_nm,
    })
}

fn run(
    root: &Path,
    id: String,
    engines: &[VsEngine],
    values: impl FnOnce(&Tools, &mut CaseReport) -> std::io::Result<(Values, Values)>,
) -> CaseReport {
    let label = engines.last().map_or("SDK", |engine| engine.label());
    let mut case = base_case(id, label, &FIXTURES, root);
    let tools = Tools::find();
    for engine in engines {
        if tools.get(*engine).is_none() {
            return skip_case(&mut case, format!("{} was not found", engine.label()));
        }
    }
    let result = values(&tools, &mut case);
    if let Some(engine) = engines.last() {
        tools.record(*engine, &mut case);
    }
    match result {
        Ok((reference, external)) => {
            case.reference = Some(reference);
            finish_case(&mut case, external)
        }
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// SDK evaluation of the PSF against the engine that reads the converted files.
pub(super) fn run_psf(root: &Path, to: VsEngine, configuration: Configuration) -> CaseReport {
    let id = format!("charmm_psf_to_{}_{}", to.slug(), configuration.suffix());
    run(root, id, &[to], |tools, case| {
        psf_values(root, tools, to, configuration, None, case)
    })
}

fn psf_values(
    root: &Path,
    tools: &Tools,
    to: VsEngine,
    configuration: Configuration,
    parameter_error: Option<ParameterError>,
    case: &mut CaseReport,
) -> std::io::Result<(Values, Values)> {
    let (mut loaded, frame, gromacs_box) = load(root, configuration)?;
    let reference = sdk_values(&loaded, &frame)?;
    if to == VsEngine::Amber {
        scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
    }
    if let Some(parameter_error) = parameter_error {
        parameter_error.apply(&mut loaded)?;
    }
    let temp = tempfile::tempdir()?;
    let files = EngineFiles::new(temp.path(), to, "converted");
    write_input(loaded, to, &files, gromacs_box)?;
    let external = run_engine(root, tools, to, &files, &frame, gromacs_box, case)?;
    Ok((reference, external))
}

/// Runs the source engine on its own files, converts them, and runs the target engine.
pub(super) fn run_conversion(
    root: &Path,
    from: VsEngine,
    to: VsEngine,
    configuration: Configuration,
) -> CaseReport {
    let id = format!(
        "charmm_{}_to_{}_{}",
        from.slug(),
        to.slug(),
        configuration.suffix()
    );
    run(root, id, &[from, to], |tools, case| {
        let (base, frame, gromacs_box) = load(root, configuration)?;
        let temp = tempfile::tempdir()?;
        let source = EngineFiles::new(temp.path(), from, "source");
        let target = EngineFiles::new(temp.path(), to, "converted");
        write_input(base, from, &source, gromacs_box)?;
        let reference = run_engine(root, tools, from, &source, &frame, gromacs_box, case)?;
        let mut loaded = read_input(from, &source, &frame)?;
        if from == VsEngine::Amber {
            scale_coulomb(&mut loaded, AMBER_TO_SDK_COULOMB);
        } else if to == VsEngine::Amber {
            scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
        }
        write_input(loaded, to, &target, gromacs_box)?;
        let external = run_engine(root, tools, to, &target, &frame, gromacs_box, case)?;
        Ok((reference, external))
    })
}

/// CHARMM simulations switch the LJ force between 1.0 and 1.2 nm.
pub(super) fn run_force_switch(root: &Path) -> CaseReport {
    let id = "charmm_psf_to_gromacs_force_switch".to_owned();
    run(root, id, &[VsEngine::Gromacs], |tools, case| {
        let (mut loaded, mut frame, gromacs_box) = load(root, Configuration::Equilibrium)?;
        let cell = gromacs_box.cell()?;
        frame.set_cell(Some(cell)).map_err(other)?;
        let settings = &mut loaded.hamiltonian.settings;
        settings.boundary = BoundaryCondition::Periodic;
        settings.long_range_electrostatics = LongRangeElectrostatics::Cutoff;
        settings.cutoff = Some(mol_core::Length::new(SWITCH_END_NM));
        settings.switch_distance = Some(mol_core::Length::new(SWITCH_START_NM));
        settings.force_switch = mol_model::ForceSwitch::Switch;
        settings.dielectric_constant = Some(1.0);
        let result = loaded
            .hamiltonian
            .evaluate_reference_in_cell(frame.positions(), &cell)
            .map_err(other)?;
        let reference = Values {
            energy_kj_per_mol: result.energy_kj_per_mol,
            forces_kj_per_mol_nm: result.forces_kj_per_mol_nm,
        };
        let temp = tempfile::tempdir()?;
        let files = EngineFiles::new(temp.path(), VsEngine::Gromacs, "switched");
        GromacsSystemWriter::write_paths(
            &files.topology,
            &files.coordinates,
            &files.settings,
            &GromacsSystem {
                structure: loaded.structure,
                topology: loaded.topology,
                hamiltonian: loaded.hamiltonian,
                cell: Some(cell),
                coordinates: Some(frame.clone()),
                system_name: Some("CHARMM force switch".to_owned()),
            },
        )
        .map_err(other)?;
        let external = run_engine(
            root,
            tools,
            VsEngine::Gromacs,
            &files,
            &frame,
            gromacs_box,
            case,
        )?;
        Ok((reference, external))
    })
}

/// PSF and CRD with a separately stated cell, through the conversion that
/// `mol convert --box-nm` runs, with a periodic reaction field.
pub(super) fn run_periodic(root: &Path) -> CaseReport {
    let id = "charmm_psf_with_cell_to_openmm_reaction_field".to_owned();
    run(root, id, &[VsEngine::OpenMm], |tools, case| {
        // Small enough for the pieces to interact with their periodic images.
        let gromacs_box = GromacsBox {
            cutoff_nm: 1.2,
            edge_nm: 3.0,
        };
        let loaded = molecular_sdk::load_system(
            &root.join(PSF),
            Some(&root.join(CRD)),
            &molecular_sdk::SystemLoadOptions {
                charmm_parameters: vec![root.join(PRM)],
                cell: Some(gromacs_box.cell()?),
                ..molecular_sdk::SystemLoadOptions::default()
            },
        )
        .map_err(other)?;
        let frame = frame_of(&loaded)?;
        let prepared = molecular_sdk::prepare_conversion(
            loaded,
            molecular_sdk::SystemFormat::OpenMmSystemXml,
            &molecular_sdk::ConversionOptions {
                policy: vs_conversion_policy(),
                openmm_method: Some(molecular_sdk::OpenMmMethod::ReactionField),
                cutoff_nm: Some(gromacs_box.cutoff_nm),
                coordinates_preserved_separately: true,
                ..molecular_sdk::ConversionOptions::default()
            },
        )
        .map_err(other)?;
        let result = prepared
            .loaded
            .hamiltonian
            .evaluate_reference_in_cell(frame.positions(), &gromacs_box.cell()?)
            .map_err(other)?;
        let reference = Values {
            energy_kj_per_mol: result.energy_kj_per_mol,
            forces_kj_per_mol_nm: result.forces_kj_per_mol_nm,
        };
        let temp = tempfile::tempdir()?;
        let files = EngineFiles::new(temp.path(), VsEngine::OpenMm, "periodic");
        molecular_sdk::write_prepared_files(
            &prepared,
            &molecular_sdk::SystemOutputPaths {
                system: &files.topology,
                coordinates: None,
                mdp: None,
                restraint_coordinates: None,
                dihedral_tables: &[],
            },
        )
        .map_err(other)?;
        write_openmm_coordinates(&files.coordinates, frame.positions())?;
        let external = run_engine(
            root,
            tools,
            VsEngine::OpenMm,
            &files,
            &frame,
            gromacs_box,
            case,
        )?;
        Ok((reference, external))
    })
}

/// PSF to OpenMM with a deliberately wrong parameter; the comparison has to fail.
pub(super) fn run_negative(root: &Path, parameter_error: ParameterError) -> CaseReport {
    let id = format!("negative_charmm_{}", parameter_error.slug());
    let mut case = run(root, id, &[VsEngine::OpenMm], |tools, case| {
        psf_values(
            root,
            tools,
            VsEngine::OpenMm,
            Configuration::Equilibrium,
            Some(parameter_error),
            case,
        )
    });
    let Some(comparison) = &case.comparison else {
        return case; // The run itself was skipped or failed.
    };
    if comparison.passed {
        return fail_case(&mut case, "CHARMM negative control was not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("CHARMM negative control rejected as expected".to_owned());
    case
}
