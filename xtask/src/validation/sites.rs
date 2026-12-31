//! SMIRNOFF virtual sites in real engines: sites at a fixed distance in flexible
//! molecules, and rigid waters whose sites turn into plain weights.
//!
//! `crates/mol-io/tests/smirnoff.rs` compares the same molecules with OpenFF
//! Interchange.

use super::cmap::{
    frame_of, other, read_input, round_to_shared_precision, run_engine, write_input, EngineFiles,
    GromacsBox, Tools,
};
use super::*;
use molecular_sdk::{FixedDistanceSite, LoadedSystem, MergeOptions, MoleculeReader};

const DIRECTORY: &str = "tests/fixtures/smirnoff";
const FIXTURES: [(&str, &str); 5] = [
    (
        "tests/fixtures/smirnoff/openff-2.2.1.offxml",
        "openff-2.2.1.offxml",
    ),
    (
        "tests/fixtures/smirnoff/virtual-sites.offxml",
        "virtual-sites.offxml",
    ),
    (
        "tests/fixtures/smirnoff/tip4p_fb-1.0.1.offxml",
        "tip4p_fb-1.0.1.offxml",
    ),
    (
        "tests/fixtures/smirnoff/tip5p-1.0.0.offxml",
        "tip5p-1.0.0.offxml",
    ),
    (
        "tests/fixtures/smirnoff/virtual-sites.sdf",
        "virtual-sites.sdf",
    ),
];
/// Name of the rule that constrains all hydrogens.
const HYDROGEN_CONSTRAINT: &str = "c1";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Subject {
    Chlorobenzene,
    Acetone,
    Pyridine,
    /// An amine, hydroxyl, carbonyl, and chlorine: every type of site.
    EveryType,
    Tip4pDimer,
    Tip5pDimer,
}

impl Subject {
    pub(super) const CASES: [(Self, VsEngine); 11] = [
        (Self::Chlorobenzene, VsEngine::Gromacs),
        (Self::Chlorobenzene, VsEngine::OpenMm),
        (Self::Acetone, VsEngine::Gromacs),
        (Self::Acetone, VsEngine::OpenMm),
        (Self::Pyridine, VsEngine::Gromacs),
        (Self::Pyridine, VsEngine::OpenMm),
        (Self::EveryType, VsEngine::OpenMm),
        (Self::Tip4pDimer, VsEngine::Gromacs),
        (Self::Tip4pDimer, VsEngine::Amber),
        (Self::Tip5pDimer, VsEngine::Gromacs),
        (Self::Tip5pDimer, VsEngine::OpenMm),
    ];

    const fn name(self) -> &'static str {
        match self {
            Self::Chlorobenzene => "chlorobenzene",
            Self::Acetone => "acetone",
            Self::Pyridine => "pyridine",
            Self::EveryType => "every_type",
            Self::Tip4pDimer => "tip4p_fb_dimer",
            Self::Tip5pDimer => "tip5p_dimer",
        }
    }

    /// Record in the SDF file and the force field read after OpenFF.
    const fn input(self) -> (usize, &'static str) {
        match self {
            Self::Chlorobenzene => (0, "virtual-sites.offxml"),
            Self::Acetone => (1, "virtual-sites.offxml"),
            Self::Pyridine => (3, "virtual-sites.offxml"),
            Self::EveryType => (7, "virtual-sites.offxml"),
            Self::Tip4pDimer => (8, "tip4p_fb-1.0.1.offxml"),
            Self::Tip5pDimer => (9, "tip5p-1.0.0.offxml"),
        }
    }

    fn has_expected_sites(self, loaded: &LoadedSystem) -> bool {
        let forms = loaded
            .topology
            .virtual_sites
            .iter()
            .map(|site| site.geometry.fixed_distance())
            .collect::<Vec<_>>();
        let all = |wanted: fn(&FixedDistanceSite) -> bool| {
            !forms.is_empty() && forms.iter().all(|form| form.as_ref().is_some_and(wanted))
        };
        match self {
            Self::Chlorobenzene => all(|site| matches!(site, FixedDistanceSite::Line { .. })),
            Self::Acetone => all(|site| matches!(site, FixedDistanceSite::Angle { .. })),
            Self::Pyridine => all(|site| matches!(site, FixedDistanceSite::Plane { .. })),
            Self::EveryType => forms.len() == 5,
            Self::Tip4pDimer => forms.len() == 2,
            Self::Tip5pDimer => forms.len() == 4,
        }
    }
}

fn load(root: &Path, subject: Subject) -> std::io::Result<LoadedSystem> {
    let directory = root.join(DIRECTORY);
    let (index, sites) = subject.input();
    let mut force_field = molecular_sdk::SmirnoffReader::read_paths(
        &[directory.join("openff-2.2.1.offxml"), directory.join(sites)],
        &molecular_sdk::SmirnoffReadOptions::default(),
    )
    .map_err(other)?;
    // GROMACS moves atoms onto their constraints before it computes anything, and
    // the molecules do not satisfy them. Waters do.
    force_field
        .constraints
        .retain(|rule| rule.id != HYDROGEN_CONSTRAINT);
    let file = fs::File::open(directory.join("virtual-sites.sdf"))?;
    let mut reader = molecular_sdk::SdfReader::new(std::io::BufReader::new(file));
    for _ in 0..index {
        reader.read_record().map_err(other)?;
    }
    let record = reader
        .read_record()
        .map_err(other)?
        .ok_or_else(|| other("the molecule is missing"))?;
    let charges_e = record
        .data
        .iter()
        .find(|item| item.name == "atom.dprop.PartialCharge")
        .map(|item| {
            item.value
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()
        .map_err(other)?;
    let system = molecular_sdk::parameterize_by_environment(
        &record.structure,
        record.frame,
        &force_field,
        &molecular_sdk::EnvironmentOptions {
            charges_e: charges_e.as_deref(),
            allow_missing: false,
        },
    )
    .map_err(other)?
    .system;
    if !matches!(subject, Subject::Tip4pDimer | Subject::Tip5pDimer) {
        return Ok(system);
    }
    // The second water is turned by 120 degrees and shifted.
    let mut second = system.clone();
    let frame = second
        .coordinates
        .as_mut()
        .ok_or_else(|| other("the water has no coordinates"))?;
    let moved = frame
        .positions()
        .as_chunks::<3>()
        .0
        .iter()
        .flat_map(|[x, y, z]| [0.27 + y, 0.03 + z, 0.05 + x])
        .collect();
    frame.set_positions(moved).map_err(other)?;
    molecular_sdk::merge_systems(&[system, second], &MergeOptions::default())
        .map(|(merged, _)| merged)
        .map_err(other)
}

/// The cutoff exceeds every distance. A larger box would cost GROMACS digits: it
/// keeps coordinates in single precision.
fn box_around(frame: &Frame) -> GromacsBox {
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
    GromacsBox {
        cutoff_nm,
        edge_nm: 2.0 * cutoff_nm + 0.2,
    }
}

fn reference(loaded: &LoadedSystem, frame: &Frame) -> std::io::Result<Values> {
    let mut result = loaded
        .hamiltonian
        .evaluate_reference(frame.positions())
        .map_err(other)?;
    loaded
        .topology
        .propagate_virtual_site_forces(frame.positions(), &mut result.forces_kj_per_mol_nm)
        .map_err(other)?;
    Ok(Values {
        energy_kj_per_mol: result.energy_kj_per_mol,
        forces_kj_per_mol_nm: result.forces_kj_per_mol_nm,
    })
}

fn values(
    root: &Path,
    subject: Subject,
    engine: VsEngine,
    case: &mut CaseReport,
) -> std::io::Result<(Values, Values)> {
    let tools = Tools::find();
    tools.record(engine, case);
    let mut loaded = load(root, subject)?;
    if !subject.has_expected_sites(&loaded) {
        return Err(other("the molecule has unexpected virtual sites"));
    }
    if engine != VsEngine::OpenMm {
        // Plain weights for a rigid molecule share a force differently among its
        // atoms than a fixed distance does, with the same total and torque.
        loaded.topology.simplify_rigid_virtual_sites();
    }
    if loaded.topology.constraints.is_empty() {
        round_to_shared_precision(&mut loaded)?;
        let mut positions = frame_of(&loaded)?.positions().to_vec();
        loaded
            .topology
            .reconstruct_virtual_sites(&mut positions)
            .map_err(other)?;
        if let Some(frame) = &mut loaded.coordinates {
            frame.set_positions(positions).map_err(other)?;
        }
    }
    let frame = frame_of(&loaded)?;
    let no_box = box_around(&frame);
    let expected = reference(&loaded, &frame)?;
    if engine == VsEngine::Amber {
        scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
    }
    let temp = tempfile::tempdir()?;
    let files = EngineFiles::new(temp.path(), engine, "sites");
    write_input(loaded, engine, &files, no_box)?;
    let external = run_engine(root, &tools, engine, &files, &frame, no_box, case)?;
    // What the SDK reads from its own file has to mean the same.
    let mut read = read_input(engine, &files, &frame)?;
    if engine == VsEngine::Amber {
        scale_coulomb(&mut read, AMBER_TO_SDK_COULOMB);
    }
    let again = reference(&read, &frame)?;
    let difference = (again.energy_kj_per_mol - expected.energy_kj_per_mol).abs();
    if difference > 1.0e-5 {
        return Err(other(format!(
            "the system read back differs by {difference:e} kJ/mol"
        )));
    }
    Ok((expected, external))
}

pub(super) fn run(root: &Path, subject: Subject, engine: VsEngine) -> CaseReport {
    let id = format!("smirnoff_sites_{}_to_{}", subject.name(), engine.slug());
    let mut case = base_case(id, engine.label(), &FIXTURES, root);
    if Tools::find().get(engine).is_none() {
        return skip_case(&mut case, format!("{} was not found", engine.label()));
    }
    match values(root, subject, engine, &mut case) {
        Ok((expected, external)) => {
            case.reference = Some(expected);
            if engine != VsEngine::Amber {
                return finish_case(&mut case, external);
            }
            let Ok(frame) = load(root, subject).and_then(|loaded| frame_of(&loaded)) else {
                return fail_case(&mut case, "the waters have no coordinates");
            };
            finish_vs_amber_rigid_water_case(&mut case, external, frame.positions(), 1.0e-3)
        }
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}
