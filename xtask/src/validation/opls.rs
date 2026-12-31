//! OPLS-AA ubiquitin from `gmx pdb2gmx`: Ryckaert-Bellemans torsions, geometric
//! mixing, and position restraints that the MDP file switches on.

use super::cmap::{
    frame_of, other, round_to_shared_precision, run_engine, write_input, EngineFiles, GromacsBox,
    Tools,
};
use super::*;
use mol_model::PotentialTerm;

const PDB: &str = "tests/fixtures/amber/ubq.pdb";
/// The cutoff exceeds every distance in the protein and reaches no image.
const BOX: GromacsBox = GromacsBox {
    edge_nm: 12.0,
    cutoff_nm: 5.8,
};
/// How far the reference positions are from the atoms, at most, in units of 0.001 nm.
const DISPLACEMENT: usize = 20;

/// What the topology of `pdb2gmx` is changed into.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Variant {
    Plain,
    FlatBottom,
    Tabulated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum InjectedError {
    /// Ryckaert-Bellemans angles measured from cis instead of trans.
    TorsionOrigin,
    /// Atoms held at their present positions instead of the reference.
    RestraintReference,
    /// The force column of dihedral tables taken as dV/dphi.
    TableSlope,
}

impl InjectedError {
    pub(super) const ALL: [Self; 3] = [
        Self::TorsionOrigin,
        Self::RestraintReference,
        Self::TableSlope,
    ];

    const fn slug(self) -> &'static str {
        match self {
            Self::TorsionOrigin => "ryckaert_bellemans_origin",
            Self::RestraintReference => "position_restraint_reference",
            Self::TableSlope => "dihedral_table_slope",
        }
    }

    fn apply(self, loaded: &mut molecular_sdk::LoadedSystem, positions: &[f64]) {
        if self == Self::TableSlope {
            for table in &mut loaded.hamiltonian.torsion_tables {
                for slope in &mut table.slopes_kj_per_mol_rad {
                    *slope = -*slope;
                }
            }
        }
        for term in &mut loaded.hamiltonian.terms {
            match term {
                PotentialTerm::DihedralRyckaertBellemans {
                    coefficients_kj_per_mol: values,
                    ..
                } if self == Self::TorsionOrigin => {
                    for power in [1, 3, 5] {
                        values[power] = -values[power];
                    }
                }
                PotentialTerm::PositionRestraint {
                    atoms: [atom],
                    reference_nm,
                    ..
                } if self == Self::RestraintReference => {
                    let start = 3 * atom.index();
                    reference_nm.copy_from_slice(&positions[start..start + 3]);
                }
                _ => {}
            }
        }
    }
}

/// Copies a GRO file and moves every atom by up to `DISPLACEMENT` per axis.
fn displace(source: &Path, target: &Path) -> std::io::Result<()> {
    let text = fs::read_to_string(source)?;
    let count = text
        .lines()
        .nth(1)
        .and_then(|line| line.trim().parse::<usize>().ok())
        .ok_or_else(|| other("pdb2gmx wrote no atom count"))?;
    let mut output = String::with_capacity(text.len());
    for (index, line) in text.lines().enumerate() {
        if (2..2 + count).contains(&index) {
            output.push_str(&line[..20]);
            for axis in 0..3 {
                let value = line[20 + 8 * axis..28 + 8 * axis]
                    .trim()
                    .parse::<f64>()
                    .map_err(other)?;
                // Any fixed pattern without a common shift will do.
                let step = (index * 7 + axis * 11) % (2 * DISPLACEMENT + 1);
                let shift = (step as f64 - DISPLACEMENT as f64) / 1000.0;
                output.push_str(&format!("{:8.3}", value + shift));
            }
        } else {
            output.push_str(line);
        }
        output.push('\n');
    }
    fs::write(target, output)
}

/// Replaces the restraints of `pdb2gmx` by flat-bottom ones of every geometry. With
/// atoms up to 0.035 nm from their references, some act and others do not.
fn flatten_restraints(path: &Path) -> std::io::Result<()> {
    let text = fs::read_to_string(path)?;
    let mut output = String::with_capacity(text.len());
    let mut count = 0_usize;
    for line in text.lines() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if let [atom, "1", _, _, _] = fields.as_slice() {
            let geometry = count % 8 + 1;
            let radius = ["0.005", "-0.012", "0.015", "-0.03"][count / 8 % 4];
            output.push_str(&format!("{atom} 2 {geometry} {radius} {}\n", 800 + count));
            count += 1;
        } else {
            output.push_str(line);
            output.push('\n');
        }
    }
    if count < 64 {
        return Err(other("pdb2gmx wrote too few position restraints"));
    }
    fs::write(path, output)
}

/// Numbers and interval counts of the dihedral tables. GROMACS skips number 1.
const TABLES: [(usize, usize); 2] = [(0, 36), (2, 75)];

/// Turns every third Ryckaert-Bellemans dihedral into a tabulated one and writes the
/// tables next to the topology. The slopes are not those of a smooth curve through
/// the energies, so that no other interpolation can give the same result, and nothing
/// is symmetric about zero.
fn tabulate_dihedrals(topology: &Path) -> std::io::Result<()> {
    let text = fs::read_to_string(topology)?;
    let mut output = String::with_capacity(text.len());
    let mut dihedrals = 0_usize;
    for line in text.lines() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if let [first, second, third, fourth, "3"] = fields.as_slice() {
            dihedrals += 1;
            if dihedrals.is_multiple_of(3) {
                let number = TABLES[dihedrals / 3 % 2].0;
                let scale = 0.5 + (dihedrals % 7) as f64 / 4.0;
                output.push_str(&format!(
                    "{first} {second} {third} {fourth} 8 {number} {scale}\n"
                ));
                continue;
            }
        }
        output.push_str(line);
        output.push('\n');
    }
    if dihedrals < 300 {
        return Err(other("pdb2gmx wrote too few dihedrals"));
    }
    fs::write(topology, output)?;
    for (number, intervals) in TABLES {
        let mut table = String::from("# angle, energy, force\n");
        for index in 0..=intervals {
            let angle = 360.0 * index as f64 / intervals as f64 - 180.0;
            // The two ends are the same angle.
            let phase = (index % intervals) as f64 * std::f64::consts::TAU / intervals as f64;
            let energy = 4.0 * (phase + 0.4).sin() + 2.0 * (3.0 * phase + number as f64).cos();
            let force = 0.05 * (2.0 * phase + 1.0).sin() + 0.02;
            table.push_str(&format!("{angle} {energy} {force}\n"));
        }
        fs::write(
            topology.with_file_name(format!("opls_d{number}.xvg")),
            table,
        )?;
    }
    Ok(())
}

fn conversion(
    root: &Path,
    to: VsEngine,
    variant: Variant,
    error: Option<InjectedError>,
    case: &mut CaseReport,
) -> std::io::Result<()> {
    let tools = Tools::find();
    let gmx = tools
        .get(VsEngine::Gromacs)
        .ok_or_else(|| other("GROMACS was not found"))?;
    tools.record(to, case);
    let temp = tempfile::tempdir()?;
    let source = EngineFiles::new(temp.path(), VsEngine::Gromacs, "opls");
    let input = root.join(PDB).display().to_string();
    let edge = BOX.edge_nm.to_string();
    let mut run = |arguments: &[&str]| {
        run_command(gmx, arguments, temp.path(), None, &mut case.commands).map(|_| ())
    };
    run(&[
        "pdb2gmx",
        "-f",
        &input,
        "-ff",
        "oplsaa",
        "-water",
        "tip3p",
        "-ignh",
        "-o",
        "raw.gro",
        "-p",
        "opls.top",
        "-i",
        "posre.itp",
    ])?;
    run(&[
        "editconf", "-f", "raw.gro", "-o", "opls.gro", "-box", &edge, &edge, &edge,
    ])?;
    if variant == Variant::Tabulated {
        tabulate_dihedrals(&source.topology)?;
    }
    if variant == Variant::FlatBottom {
        flatten_restraints(&temp.path().join("posre.itp"))?;
    }
    displace(
        &source.coordinates,
        &restraint_coordinates(&source.coordinates),
    )?;
    // prmtop has no place for restraints, so AMBER is compared without them.
    let define = if to == VsEngine::Amber {
        ""
    } else {
        "define = -DPOSRES\n"
    };
    fs::write(
        &source.settings,
        format!(
            "{define}integrator = md\nnsteps = 0\nnstxout = 1\nnstfout = 1\nnstenergy = 1\nnstcalcenergy = 1\ncutoff-scheme = Verlet\nverlet-buffer-tolerance = -1\nrlist = {0}\npbc = xyz\ncoulombtype = Cut-off\nrcoulomb = {0}\nepsilon-rf = 1\nrvdw = {0}\nvdw-modifier = None\ncoulomb-modifier = None\nconstraints = none\ncomm-mode = None\n",
            BOX.cutoff_nm
        ),
    )?;

    let share = gmx
        .parent()
        .and_then(Path::parent)
        .map(|prefix| prefix.join("share/gromacs/top"))
        .ok_or_else(|| other("the GROMACS force-field directory was not found"))?;
    let mut options = molecular_sdk::SystemLoadOptions {
        mdp: Some(source.settings.clone()),
        restraint_coordinates: Some(restraint_coordinates(&source.coordinates)),
        dihedral_tables: dihedral_tables(&source.topology)?,
        ..molecular_sdk::SystemLoadOptions::default()
    };
    options.gromacs.include_roots = vec![temp.path().to_path_buf(), share];
    let mut loaded =
        molecular_sdk::load_system(&source.topology, Some(&source.coordinates), &options)
            .map_err(other)?;
    round_to_shared_precision(&mut loaded)?;
    let frame = frame_of(&loaded)?;
    let count = |test: fn(&PotentialTerm) -> bool| {
        loaded
            .hamiltonian
            .terms
            .iter()
            .filter(|term| test(term))
            .count()
    };
    let torsions = count(|term| matches!(term, PotentialTerm::DihedralRyckaertBellemans { .. }));
    let restraints = count(if variant == Variant::FlatBottom {
        |term| matches!(term, PotentialTerm::FlatBottomRestraint { .. })
    } else {
        |term| matches!(term, PotentialTerm::PositionRestraint { .. })
    });
    let tabulated = count(|term| matches!(term, PotentialTerm::DihedralTabulated { .. }));
    if torsions == 0
        || (tabulated == 0) == (variant == Variant::Tabulated)
        || (restraints == 0) != (to == VsEngine::Amber)
    {
        return Err(other("the topology lacks the terms this case is about"));
    }
    case.metrics = Some(serde_json::json!({
        "atoms": loaded.structure.atoms.len(),
        "ryckaert_bellemans": torsions,
        "position_restraints": restraints,
        "tabulated_dihedrals": tabulated,
    }));

    let reference = run_engine(root, &tools, VsEngine::Gromacs, &source, &frame, BOX, case)?;
    if to == VsEngine::Amber {
        scale_coulomb(&mut loaded, 1.0 / AMBER_TO_SDK_COULOMB);
    }
    if let Some(error) = error {
        error.apply(&mut loaded, frame.positions());
    }
    let target = EngineFiles::new(temp.path(), to, "sdk");
    write_input(loaded, to, &target, BOX)?;
    let external = run_engine(root, &tools, to, &target, &frame, BOX, case)?;
    let comparison = compare(&reference, &external, FORCE_ATOL_SINGLE);
    case.status = if comparison.passed {
        ValidationStatus::Passed
    } else {
        ValidationStatus::Failed
    };
    case.reference = Some(reference);
    case.external = Some(external);
    case.comparison = Some(comparison);
    Ok(())
}

pub(super) fn run_conversion(root: &Path, to: VsEngine) -> CaseReport {
    let mut case = base_case(
        format!("opls_gromacs_to_{}", to.slug()),
        to.label(),
        &[(PDB, "ubq.pdb")],
        root,
    );
    match conversion(root, to, Variant::Plain, None, &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// The same protein held by flat-bottom restraints.
pub(super) fn run_flat_bottom(root: &Path, to: VsEngine) -> CaseReport {
    let mut case = base_case(
        format!("flat_bottom_gromacs_to_{}", to.slug()),
        to.label(),
        &[(PDB, "ubq.pdb")],
        root,
    );
    match conversion(root, to, Variant::FlatBottom, None, &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// The same protein with a third of its dihedrals taken from tables.
pub(super) fn run_tabulated(root: &Path, to: VsEngine) -> CaseReport {
    let mut case = base_case(
        format!("tabulated_dihedrals_gromacs_to_{}", to.slug()),
        to.label(),
        &[(PDB, "ubq.pdb")],
        root,
    );
    match conversion(root, to, Variant::Tabulated, None, &mut case) {
        Ok(()) => case,
        Err(error) => fail_case(&mut case, error.to_string()),
    }
}

/// The comparison must notice a torsion or a restraint with the wrong origin.
pub(super) fn run_negative(root: &Path, error: InjectedError) -> CaseReport {
    let mut case = base_case(
        format!("negative_opls_{}", error.slug()),
        "OpenMM",
        &[(PDB, "ubq.pdb")],
        root,
    );
    let variant = if error == InjectedError::TableSlope {
        Variant::Tabulated
    } else {
        Variant::Plain
    };
    if let Err(error) = conversion(root, VsEngine::OpenMm, variant, Some(error), &mut case) {
        return fail_case(&mut case, error.to_string());
    }
    if case.comparison.as_ref().is_none_or(|result| result.passed) {
        return fail_case(&mut case, "the wrong parameters were not detected");
    }
    case.status = ValidationStatus::Passed;
    case.reason = Some("the wrong parameters were rejected as expected".to_owned());
    case
}
