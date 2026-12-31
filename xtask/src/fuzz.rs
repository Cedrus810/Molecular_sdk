//! Mutation fuzzing of every file reader.
//!
//! Each case is one fixture with a few random edits. The seed and the case number
//! determine it, so any failure can be produced again. Cases run in child processes
//! with limited memory, which also catches aborts such as stack overflows.

use std::fs;
use std::io;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use molecular_sdk::{
    detect_trajectory_format, load_parameters, open_molecules, open_trajectory, prepare_conversion,
    write_prepared_files, AltLocPolicy, ConversionOptions, ConversionPolicy, Frame,
    GromacsDihedralTable, GromacsMethod, LoadedSystem, LossKind, MolError, MolResult,
    MoleculeFormat, OpenMMForceFieldReadOptions, OpenMMForceFieldReader, OpenMmMethod, ReadStatus,
    Selection, SmirnoffReadOptions, SmirnoffReader, SystemFormat, SystemLoadOptions,
    SystemOutputPaths, TrajectoryReadOptions, XyzUnit,
};

/// Address space of a worker. The fixtures need far less than a tenth of it.
const MEMORY_KIB: u64 = 4 * 1024 * 1024;
/// A case takes milliseconds, except when an edit makes an HDF5 file declare millions
/// of particles; one such frame takes about 15 s.
const TIME_LIMIT: Duration = Duration::from_secs(60);

#[derive(Clone, Copy)]
enum Kind {
    Trajectory,
    /// Read as a system, with the other files of the case beside it.
    System {
        main: &'static str,
        coordinates: Option<&'static str>,
        parameters: Option<&'static str>,
        mdp: Option<&'static str>,
    },
    ForceField,
    Smirnoff,
    Molecules(MoleculeFormat),
    Selection,
    DihedralTable,
}

const fn system(main: &'static str) -> Kind {
    Kind::System {
        main,
        coordinates: None,
        parameters: None,
        mdp: None,
    }
}

const AMBER: Kind = Kind::System {
    main: "ala-dipeptide.prmtop",
    coordinates: Some("ala-dipeptide.inpcrd"),
    parameters: None,
    mdp: None,
};
const AMBER_NETCDF: Kind = Kind::System {
    main: "ala-dipeptide.prmtop",
    coordinates: Some("ala-dipeptide.ncrst"),
    parameters: None,
    mdp: None,
};
const GROMACS: Kind = Kind::System {
    main: "system.top",
    coordinates: None,
    parameters: None,
    mdp: Some("run.mdp"),
};
const CHARMM: Kind = Kind::System {
    main: "chain.psf",
    coordinates: Some("chain.crd"),
    parameters: Some("chain.prm"),
    mdp: None,
};

/// Directory, files that belong together, and how they are read. The first file is
/// the one that is changed.
const TARGETS: &[(&str, &[&str], Kind)] = &[
    ("", &["tiny.xyz"], Kind::Trajectory),
    ("", &["box.gro"], Kind::Trajectory),
    ("", &["model.pdb"], Kind::Trajectory),
    ("", &["run.xtc"], Kind::Trajectory),
    ("", &["engine.trr"], Kind::Trajectory),
    ("", &["engine.dcd"], Kind::Trajectory),
    ("", &["external.h5"], Kind::Trajectory),
    ("h5md", &["gromacs.h5md"], Kind::Trajectory),
    ("h5md", &["mdanalysis.h5md"], Kind::Trajectory),
    ("amber", &["engine.nc"], Kind::Trajectory),
    ("amber", &["engine-cdf5.nc"], Kind::Trajectory),
    (
        "amber",
        &["ala-dipeptide.prmtop", "ala-dipeptide.inpcrd"],
        AMBER,
    ),
    (
        "amber",
        &["ala-dipeptide.inpcrd", "ala-dipeptide.prmtop"],
        AMBER,
    ),
    (
        "amber",
        &["ala-dipeptide.ncrst", "ala-dipeptide.prmtop"],
        AMBER_NETCDF,
    ),
    (
        "gromacs",
        &["system.top", "forcefield.itp", "molecules.itp", "run.mdp"],
        GROMACS,
    ),
    (
        "gromacs",
        &["forcefield.itp", "system.top", "molecules.itp", "run.mdp"],
        GROMACS,
    ),
    (
        "gromacs",
        &["molecules.itp", "system.top", "forcefield.itp", "run.mdp"],
        GROMACS,
    ),
    (
        "gromacs",
        &["run.mdp", "system.top", "forcefield.itp", "molecules.itp"],
        GROMACS,
    ),
    ("charmm", &["chain.psf", "chain.crd", "chain.prm"], CHARMM),
    ("charmm", &["chain.crd", "chain.psf", "chain.prm"], CHARMM),
    ("charmm", &["chain.prm", "chain.psf", "chain.crd"], CHARMM),
    ("openmm", &["system.xml"], system("system.xml")),
    ("openmm", &["local-frame.xml"], system("local-frame.xml")),
    ("mmcif", &["1ubq.cif"], Kind::Trajectory),
    ("smirnoff", &["virtual-sites.offxml"], Kind::Smirnoff),
    ("smirnoff", &["tip5p-1.0.0.offxml"], Kind::Smirnoff),
    (
        "chem",
        &["molecules.sdf"],
        Kind::Molecules(MoleculeFormat::Sdf),
    ),
    (
        "chem",
        &["molecules-v3000.sdf"],
        Kind::Molecules(MoleculeFormat::Sdf),
    ),
    (
        "chem",
        &["alanine-sybyl.mol2"],
        Kind::Molecules(MoleculeFormat::Mol2),
    ),
    ("", &[FORCE_FIELD.0], Kind::ForceField),
    ("", &[SELECTION.0], Kind::Selection),
    ("", &[DIHEDRAL_TABLE.0], Kind::DihedralTable),
];

/// Inputs without a fixture file.
const FORCE_FIELD: (&str, &str) = (
    "water.xml",
    r#"<ForceField>
 <AtomTypes>
  <Type name="O" class="OW" element="O" mass="15.99943"/>
  <Type name="H" class="HW" element="H" mass="1.007947"/>
  <Type name="M" class="MW" mass="0"/>
 </AtomTypes>
 <Residues>
  <Residue name="HOH">
   <Atom name="O" type="O" charge="0"/>
   <Atom name="H1" type="H" charge="0.5"/>
   <Atom name="H2" type="H" charge="0.5"/>
   <Atom name="M" type="M" charge="-1"/>
   <VirtualSite type="average3" siteName="M" atomName1="O" atomName2="H1" atomName3="H2" weight1="0.8" weight2="0.1" weight3="0.1"/>
   <Bond atomName1="O" atomName2="H1"/>
   <Bond atomName1="O" atomName2="H2"/>
  </Residue>
 </Residues>
 <HarmonicBondForce><Bond class1="OW" class2="HW" length="0.09572" k="462750.4"/></HarmonicBondForce>
 <HarmonicAngleForce><Angle class1="HW" class2="OW" class3="HW" angle="1.82421813418" k="836.8"/></HarmonicAngleForce>
 <PeriodicTorsionForce ordering="amber"><Proper class1="" class2="OW" class3="OW" class4="" periodicity1="2" phase1="3.14159265359" k1="0.5"/></PeriodicTorsionForce>
 <NonbondedForce coulomb14scale="0.833333" lj14scale="0.5">
  <UseAttributeFromResidue name="charge"/>
  <Atom type="O" sigma="0.315" epsilon="0.635968"/>
  <Atom type="H" sigma="1" epsilon="0"/>
  <Atom type="M" sigma="1" epsilon="0"/>
 </NonbondedForce>
</ForceField>
"#,
);
const SELECTION: (&str, &str) = (
    "selection.txt",
    "(protein and not name H* CA) or resid -3:20 and (chain A or index >= 5) and element == C",
);

const DIHEDRAL_TABLE: (&str, &str) = (
    "table_d0.xvg",
    "# table\n@ title\n-180 0 1\n-90 1.5 0.2\n0 2 -1\n90 1 0.5\n180 0 1\n",
);

/// The splitmix64 generator.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = self.0;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    }

    /// A number below `limit`, which must be positive.
    fn below(&mut self, limit: usize) -> usize {
        (self.next() % limit as u64) as usize
    }

    fn pick<'a, T: ?Sized>(&mut self, values: &[&'a T]) -> &'a T {
        values[self.below(values.len())]
    }
}

const WORDS: &[&str] = &[
    "0",
    "-1",
    "1",
    "2147483647",
    "-2147483648",
    "4294967295",
    "4294967296",
    "99999999999999999999",
    "1e308",
    "-1e308",
    "1e-320",
    "nan",
    "inf",
    "-0.0",
    "0.5",
    "",
    "*",
    "****",
    "x",
    "\"",
    "\\",
    "(",
    ")",
    "not",
    "<",
    ">",
    "&",
    "/",
    "%FLAG",
    "#include",
    "[",
    "]",
    ";",
    "é",
    "\u{0}",
    "\t",
];
const INTEGERS: &[u32] = &[
    0,
    1,
    3,
    7,
    0x7f,
    0xff,
    0x7fff,
    0xffff,
    0x0100_0000,
    0x7fff_ffff,
    0x8000_0000,
    0xffff_ffff,
];

/// Changes a text file by lines and words, and a binary file by integers and bytes.
fn mutate(input: &[u8], random: &mut Random) -> Vec<u8> {
    let mut data = input.to_vec();
    let text = std::str::from_utf8(input).is_ok();
    for _ in 0..1 + random.below(4) {
        if data.is_empty() {
            break;
        }
        let at = random.below(data.len());
        match (random.below(10), text) {
            (0, _) => data.truncate(at),
            (1, _) => data[at] ^= 1 << random.below(8),
            (2, _) => data[at] = random.next() as u8,
            (3, _) => {
                let end = (at + 1 + random.below(64)).min(data.len());
                data.drain(at..end);
            }
            (4, _) => {
                let end = (at + 1 + random.below(256)).min(data.len());
                let piece = data[at..end].to_vec();
                let place = random.below(data.len());
                data.splice(place..place, piece);
            }
            (5, true) => {
                // Deep nesting and long runs.
                let word = word_at(&data, at);
                let mut piece = data[word].to_vec();
                piece.push(b' ');
                let count = 1 + random.below(20_000);
                let count = count.min(1_000_000 / piece.len());
                data.splice(at..at, piece.repeat(count));
            }
            (6 | 7, true) => {
                let line = line_at(&data, at);
                let piece = data[line.clone()].to_vec();
                if random.below(2) == 0 {
                    data.drain(line);
                } else {
                    let place = line_at(&data, random.below(data.len())).start;
                    data.splice(place..place, piece);
                }
            }
            (_, true) => {
                let word = word_at(&data, at);
                data.splice(word, random.pick(WORDS).bytes());
            }
            (_, false) => {
                let value = INTEGERS[random.below(INTEGERS.len())];
                let bytes = if random.below(2) == 0 {
                    value.to_be_bytes()
                } else {
                    value.to_le_bytes()
                };
                let at = at & !3;
                for (target, byte) in data[at..].iter_mut().zip(bytes) {
                    *target = byte;
                }
            }
        }
    }
    data
}

fn line_at(data: &[u8], at: usize) -> std::ops::Range<usize> {
    let start = data[..at].iter().rposition(|byte| *byte == b'\n');
    let end = data[at..].iter().position(|byte| *byte == b'\n');
    start.map_or(0, |index| index + 1)..end.map_or(data.len(), |index| at + index + 1)
}

fn word_at(data: &[u8], at: usize) -> std::ops::Range<usize> {
    let ends = |byte: &u8| byte.is_ascii_whitespace() || *byte == b'"';
    let start = data[..at].iter().rposition(ends);
    let end = data[at..].iter().position(ends);
    start.map_or(0, |index| index + 1)..end.map_or(data.len(), |index| at + index)
}

/// Name and content.
type InputFile = (String, Vec<u8>);

/// Files of one case; the first one is changed.
fn case_files(root: &Path, seed: u64, case: u64) -> io::Result<(Vec<InputFile>, Kind)> {
    let (directory, names, kind) = TARGETS[(case % TARGETS.len() as u64) as usize];
    let mut random = Random(seed ^ case.wrapping_mul(0xd6e8_feb8_6659_fd93));
    let mut files = Vec::new();
    for name in names {
        let data = match [FORCE_FIELD, SELECTION, DIHEDRAL_TABLE]
            .iter()
            .find(|(own, _)| own == name)
        {
            Some((_, text)) => text.as_bytes().to_vec(),
            None => fs::read(root.join("tests/fixtures").join(directory).join(name))?,
        };
        files.push(((*name).to_owned(), data));
    }
    files[0].1 = mutate(&files[0].1, &mut random);
    Ok((files, kind))
}

fn exercise(directory: &Path, first: &str, kind: Kind) -> MolResult<()> {
    let path = directory.join(first);
    match kind {
        Kind::Trajectory => {
            let format = detect_trajectory_format(&path)?;
            let options = TrajectoryReadOptions {
                xyz_unit: Some(XyzUnit::Angstrom),
                alternate_locations: AltLocPolicy::HighestOccupancy,
            };
            let mut reader = open_trajectory(&path, format, &options)?;
            let mut frame = Frame::empty();
            while reader.read_into(&mut frame)? == ReadStatus::Ready {
                if let Err(error) = frame.validate() {
                    panic!("the reader returned an invalid frame: {error}");
                }
                if frame.particle_count() > 1_000_000 {
                    break;
                }
            }
        }
        Kind::System {
            main,
            coordinates,
            parameters,
            mdp,
        } => {
            let options = SystemLoadOptions {
                mdp: mdp.map(|name| directory.join(name)),
                charmm_parameters: parameters
                    .map(|name| directory.join(name))
                    .into_iter()
                    .collect(),
                ..SystemLoadOptions::default()
            };
            let coordinates = coordinates.map(|name| directory.join(name));
            let system = load_parameters(&directory.join(main), coordinates.as_deref(), &options)?;
            write_everywhere(directory, &system);
        }
        Kind::ForceField => {
            OpenMMForceFieldReader::read_paths(&[path], OpenMMForceFieldReadOptions::default())?;
        }
        Kind::Smirnoff => {
            SmirnoffReader::read_paths(&[path], &SmirnoffReadOptions::default())?;
        }
        Kind::Molecules(format) => {
            let mut reader = open_molecules(
                io::BufReader::new(fs::File::open(path).map_err(io_error)?),
                format,
            );
            while reader.read_record()?.is_some() {}
        }
        Kind::DihedralTable => {
            GromacsDihedralTable::read_path(path)?;
        }
        Kind::Selection => {
            let text = String::from_utf8_lossy(&fs::read(path).map_err(io_error)?).into_owned();
            Selection::parse(&text)?;
        }
    }
    Ok(())
}

fn io_error(error: io::Error) -> MolError {
    MolError::io(error.to_string())
}

/// Whatever a reader accepts, planning and writing may refuse but not panic.
fn write_everywhere(directory: &Path, system: &LoadedSystem) {
    for (target, name, method) in [
        (SystemFormat::AmberPrmtopInpcrd, "out.prmtop", None),
        (SystemFormat::OpenMmSystemXml, "out.xml", None),
        (
            SystemFormat::GromacsTopology,
            "out.top",
            Some(GromacsMethod::Cutoff),
        ),
    ] {
        let mut policy = ConversionPolicy::default();
        for kind in ALL_LOSSES {
            policy = policy.allow_loss(*kind);
        }
        let options = ConversionOptions {
            policy,
            gromacs_method: method,
            openmm_method: Some(if system.cell.is_some() {
                OpenMmMethod::Pme
            } else {
                OpenMmMethod::NoCutoff
            }),
            cutoff_nm: Some(0.9),
            ..ConversionOptions::default()
        };
        let Ok(prepared) = prepare_conversion(system.clone(), target, &options) else {
            continue;
        };
        let coordinates = directory.join("out.coordinates");
        let mdp = directory.join("out.mdp");
        let _ = write_prepared_files(
            &prepared,
            &SystemOutputPaths {
                system: &directory.join(name),
                coordinates: Some(&coordinates),
                mdp: method.map(|_| mdp.as_path()),
                restraint_coordinates: None,
                dihedral_tables: &[],
            },
        );
    }
}

const ALL_LOSSES: &[LossKind] = &[
    LossKind::StructuralMetadata,
    LossKind::FormalCharges,
    LossKind::BondOrders,
    LossKind::DihedralKind,
    LossKind::Constraints,
    LossKind::VirtualSites,
    LossKind::RunSettings,
    LossKind::UnknownRunSettings,
    LossKind::NonbondedCombinationRule,
    LossKind::NonbondedScaling,
    LossKind::TopologyClassification,
    LossKind::CellOrientation,
    LossKind::CoordinateMetadata,
    LossKind::Coordinates,
    LossKind::PositionRestraints,
];

/// Runs every `stride`-th case from `start` until the time is up. Prints one line per
/// panic, and the case in progress goes to `progress`, for the parent to read when
/// this process dies.
pub fn worker(root: &Path, arguments: &[String]) -> io::Result<()> {
    let number = |index: usize| -> io::Result<u64> {
        arguments
            .get(index)
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| io::Error::other("fuzz-worker is started by fuzz"))
    };
    let (seed, start, stride, seconds) = (number(0)?, number(1)?, number(2)?, number(3)?);
    let progress = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| io::Error::other("fuzz-worker is started by fuzz"))?,
    );
    let work = tempfile::tempdir()?;
    let current = Arc::new(Mutex::new(Instant::now()));
    let watched = Arc::clone(&current);
    std::thread::spawn(move || loop {
        std::thread::sleep(Duration::from_millis(500));
        let started = watched.lock().map(|time| *time);
        if started.is_ok_and(|time| time.elapsed() > TIME_LIMIT) {
            std::process::exit(TIMED_OUT);
        }
    });
    let message = Arc::new(Mutex::new(String::new()));
    let stored = Arc::clone(&message);
    std::panic::set_hook(Box::new(move |info| {
        if let Ok(mut text) = stored.lock() {
            *text = info.to_string().replace('\n', " ");
        }
    }));
    let deadline = Instant::now() + Duration::from_secs(seconds);
    let mut case = start;
    let mut accepted = 0_u64;
    let mut done = 0_u64;
    while Instant::now() < deadline {
        fs::write(&progress, case.to_string())?;
        let (files, kind) = case_files(root, seed, case)?;
        for (name, data) in &files {
            fs::write(work.path().join(name), data)?;
        }
        if let Ok(mut time) = current.lock() {
            *time = Instant::now();
        }
        match catch_unwind(AssertUnwindSafe(|| {
            exercise(work.path(), &files[0].0, kind)
        })) {
            Ok(result) => accepted += u64::from(result.is_ok()),
            Err(_) => println!(
                "panic {case} {}",
                message.lock().map(|text| text.clone()).unwrap_or_default()
            ),
        }
        done += 1;
        case += stride;
    }
    println!("done {done} {accepted}");
    Ok(())
}

const TIMED_OUT: i32 = 40;

/// The HDF5 library reserves whatever size an attribute declares, before the SDK sees
/// it. Only a change of that library can prevent it.
fn is_hdf5(name: &str) -> bool {
    [".h5", ".h5md"].iter().any(|end| name.ends_with(end))
}

struct Failure {
    case: u64,
    reason: String,
}

/// Fuzzes for `seconds` on `jobs` processes and saves the input of every distinct
/// failure below `save`.
pub fn run(root: &Path, options: &Options) -> io::Result<()> {
    let program = std::env::current_exe()?;
    let work = tempfile::tempdir()?;
    let failures = Mutex::new(Vec::<Failure>::new());
    let totals = [AtomicU64::new(0), AtomicU64::new(0)];
    let oversized = AtomicU64::new(0);
    let deadline = Instant::now() + Duration::from_secs(options.seconds);
    std::thread::scope(|scope| {
        for job in 0..options.jobs {
            let (program, work, failures, totals) = (&program, work.path(), &failures, &totals);
            let oversized = &oversized;
            scope.spawn(move || -> io::Result<()> {
                let progress = work.join(job.to_string());
                let mut start = options.first + job;
                loop {
                    let left = deadline.saturating_duration_since(Instant::now()).as_secs();
                    if left == 0 {
                        return Ok(());
                    }
                    let output = Command::new("sh")
                        .args(["-c", "ulimit -c 0 -v \"$0\" && exec \"$@\""])
                        .arg(MEMORY_KIB.to_string())
                        .arg(program)
                        .arg("fuzz-worker")
                        .args([options.seed, start, options.jobs, left].map(|v| v.to_string()))
                        .arg(&progress)
                        .stderr(Stdio::piped())
                        .output()?;
                    let mut found = Vec::new();
                    for line in String::from_utf8_lossy(&output.stdout).lines() {
                        let mut parts = line.splitn(3, ' ');
                        match (parts.next(), parts.next(), parts.next()) {
                            (Some("panic"), Some(case), Some(reason)) => found.push(Failure {
                                case: case.parse().unwrap_or(0),
                                reason: reason.to_owned(),
                            }),
                            (Some("done"), Some(done), Some(accepted)) => {
                                for (total, value) in totals.iter().zip([done, accepted]) {
                                    total.fetch_add(value.parse().unwrap_or(0), Ordering::Relaxed);
                                }
                            }
                            _ => {}
                        }
                    }
                    let finished = output.status.success();
                    if !finished {
                        let case = fs::read_to_string(&progress)?.parse().unwrap_or(0);
                        let error = String::from_utf8_lossy(&output.stderr);
                        let reason = if output.status.code() == Some(TIMED_OUT) {
                            format!("no result after {} s", TIME_LIMIT.as_secs())
                        } else {
                            format!("{}: {}", output.status, error.trim().replace('\n', " "))
                        };
                        let (files, _) = case_files(root, options.seed, case)?;
                        if is_hdf5(&files[0].0) && reason.contains("memory allocation") {
                            oversized.fetch_add(1, Ordering::Relaxed);
                        } else {
                            found.push(Failure { case, reason });
                        }
                        start = case + options.jobs;
                    }
                    if let Ok(mut failures) = failures.lock() {
                        failures.extend(found);
                    }
                    if finished {
                        return Ok(());
                    }
                }
            });
        }
    });
    let mut failures = failures.into_inner().unwrap_or_default();
    failures.sort_by_key(|failure| failure.case);
    let mut seen = Vec::<String>::new();
    for failure in &failures {
        let (files, _) = case_files(root, options.seed, failure.case)?;
        // The source position, or the kind of crash, identifies a defect.
        let place = failure.reason.split(": ").next().unwrap_or_default();
        if seen.iter().any(|known| known == place) {
            continue;
        }
        seen.push(place.to_owned());
        let directory = options.save.join(failure.case.to_string());
        fs::create_dir_all(&directory)?;
        for (name, data) in &files {
            fs::write(directory.join(name), data)?;
        }
        println!(
            "case {} ({}): {}\n  saved to {}",
            failure.case,
            files[0].0,
            failure.reason,
            directory.display()
        );
    }
    let [done, accepted] = totals.map(AtomicU64::into_inner);
    println!(
        "{done} cases, {accepted} read successfully, {} failures at {} places (seed {})",
        failures.len(),
        seen.len(),
        options.seed
    );
    let oversized = oversized.into_inner();
    if oversized > 0 {
        println!("{oversized} damaged HDF5 files made the HDF5 library ask for too much memory");
    }
    if failures.is_empty() {
        Ok(())
    } else {
        Err(io::Error::other("fuzzing found failures"))
    }
}

pub struct Options {
    pub seconds: u64,
    pub jobs: u64,
    pub seed: u64,
    pub first: u64,
    pub save: PathBuf,
}

impl Options {
    pub fn parse(root: &Path, arguments: impl Iterator<Item = String>) -> io::Result<Self> {
        let mut options = Self {
            seconds: 60,
            // Half of the logical processors, which is one per core on most machines.
            jobs: std::thread::available_parallelism()
                .map_or(1, |count| (count.get() as u64 / 2).max(1)),
            seed: 1,
            first: 0,
            save: root.join("target/fuzz"),
        };
        let mut arguments = arguments;
        while let Some(name) = arguments.next() {
            let value = arguments
                .next()
                .ok_or_else(|| io::Error::other(format!("{name} requires a value")))?;
            let number = || {
                value
                    .parse::<u64>()
                    .map_err(|_| io::Error::other(format!("{name} requires a number")))
            };
            match name.as_str() {
                "--seconds" => options.seconds = number()?,
                "--jobs" => options.jobs = number()?.max(1),
                "--seed" => options.seed = number()?,
                "--first" => options.first = number()?,
                "--save" => options.save = PathBuf::from(&value),
                _ => return Err(io::Error::other(format!("unexpected fuzz argument {name}"))),
            }
        }
        Ok(options)
    }
}
