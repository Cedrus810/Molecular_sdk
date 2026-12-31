//! `cargo bench -p mol-benches [-- FILTER] [--json PATH]`
//!
//! Every case runs once to warm up and then until it has five samples and half a
//! second. The table gives the median and the fastest sample.

use std::error::Error;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use mol_benches::{solvated_system, WaterBox};
use molecular_sdk::{
    detect_format, load_system, make_whole, open_trajectory, prepare_conversion, select_particles,
    slice_system, superpose, wrap_molecules, write_prepared_files, AtomId, Connectivity,
    ConversionOptions, ConversionPolicy, Frame, FrameUnwrapper, GromacsMethod, LoadedSystem,
    LossKind, MinimumImage, MoleculeCenter, OpenMmMethod, ReadStatus, Selection, SelectionOptions,
    SliceOptions, SystemFormat, SystemLoadOptions, SystemOutputPaths, TrajectoryFileWriter,
    TrajectoryReadOptions, TrajectoryWriteOptions, TrajectoryWriter, XyzUnit,
};

type Outcome<T = ()> = Result<T, Box<dyn Error>>;

const MIN_SAMPLES: usize = 5;
const MIN_TIME: Duration = Duration::from_millis(500);

struct Runner {
    filter: Option<String>,
    results: Vec<serde_json::Value>,
}

impl Runner {
    /// Times `body`, which handles `atoms` atoms.
    fn run(&mut self, name: &str, atoms: usize, mut body: impl FnMut() -> Outcome) -> Outcome {
        if self
            .filter
            .as_ref()
            .is_some_and(|text| !name.contains(text.as_str()))
        {
            return Ok(());
        }
        body()?;
        let mut samples = Vec::new();
        let started = Instant::now();
        while samples.len() < MIN_SAMPLES || started.elapsed() < MIN_TIME {
            let start = Instant::now();
            body()?;
            samples.push(start.elapsed().as_secs_f64());
        }
        samples.sort_by(f64::total_cmp);
        let (median, fastest) = (samples[samples.len() / 2], samples[0]);
        println!(
            "| {name} | {atoms} | {:.3} | {:.3} | {:.1} |",
            median * 1.0e3,
            fastest * 1.0e3,
            atoms as f64 / median * 1.0e-6
        );
        self.results.push(serde_json::json!({
            "name": name,
            "atoms": atoms,
            "samples": samples.len(),
            "median_s": median,
            "fastest_s": fastest,
        }));
        Ok(())
    }
}

fn write_trajectory(path: &Path, water: &WaterBox, frames: &[Frame]) -> Outcome {
    let format = detect_format(path.extension().and_then(|value| value.to_str()), &[])?;
    let options = TrajectoryWriteOptions {
        xyz_unit: Some(XyzUnit::Nanometre),
        ..TrajectoryWriteOptions::default()
    };
    let mut writer = TrajectoryFileWriter::create(path, format, &options)?;
    let fields = format.stored_fields();
    for frame in frames {
        let mut frame = frame.clone();
        if !fields.velocities {
            frame.set_velocities(None)?;
        }
        writer.write_frame_with_structure_metadata(&frame, Some(&water.metadata), None)?;
    }
    writer.finish()?;
    Ok(())
}

fn read_trajectory(path: &Path) -> Outcome {
    let format = detect_format(path.extension().and_then(|value| value.to_str()), &[])?;
    let options = TrajectoryReadOptions {
        xyz_unit: Some(XyzUnit::Nanometre),
        ..TrajectoryReadOptions::default()
    };
    let mut reader = open_trajectory(path, format, &options)?;
    let mut frame = Frame::empty();
    while reader.read_into(&mut frame)? == ReadStatus::Ready {
        black_box(frame.positions());
    }
    Ok(())
}

fn trajectories(runner: &mut Runner, directory: &Path) -> Outcome {
    let water = WaterBox::new(20);
    let frames = (0..10)
        .map(|index| water.frame(index))
        .collect::<Result<Vec<_>, _>>()?;
    let atoms = water.atom_count() * frames.len();
    for extension in ["xtc", "trr", "dcd", "h5md", "gro", "pdb", "cif", "xyz"] {
        let path = directory.join(format!("water.{extension}"));
        runner.run(&format!("write {extension}"), atoms, || {
            if path.exists() {
                std::fs::remove_file(&path)?;
            }
            write_trajectory(&path, &water, &frames)
        })?;
        if !path.exists() {
            write_trajectory(&path, &water, &frames)?;
        }
        runner.run(&format!("read {extension}"), atoms, || {
            read_trajectory(&path)
        })?;
    }
    Ok(())
}

fn geometry(runner: &mut Runner) -> Outcome {
    let water = WaterBox::new(32);
    let atoms = water.atom_count();
    let frames = [water.frame(0)?, water.frame(1)?];
    let cell = *frames[0].cell().ok_or("the water box has a cell")?;
    let id = |index| AtomId::from_index(index).ok_or("too many atoms");
    let pairs = water
        .bonds()
        .map(|(first, second)| Ok((id(first)?, id(second)?)))
        .collect::<Result<Vec<_>, &str>>()?;
    let connectivity = Connectivity::from_pairs(atoms, pairs)?;
    let molecules = connectivity.molecules();
    let mut whole = frames[0].positions().to_vec();
    make_whole(&mut whole, &cell, &connectivity)?;
    runner.run("make whole", atoms, || {
        let mut positions = frames[0].positions().to_vec();
        black_box(make_whole(&mut positions, &cell, &connectivity)?);
        Ok(())
    })?;
    runner.run("wrap molecules", atoms, || {
        let mut positions = whole.clone();
        let center = MoleculeCenter::Geometry;
        black_box(wrap_molecules(&mut positions, &cell, &molecules, center)?);
        Ok(())
    })?;
    runner.run("unwrap one frame", atoms, || {
        let mut unwrapper = FrameUnwrapper::new();
        for frame in &frames {
            black_box(unwrapper.unwrap(&mut frame.clone())?);
        }
        Ok(())
    })?;
    runner.run("superpose", atoms, || {
        black_box(superpose(&whole, frames[1].positions(), None)?);
        Ok(())
    })?;
    let image = MinimumImage::new(&cell)?;
    runner.run("minimum image", atoms, || {
        for point in whole.as_chunks::<3>().0 {
            black_box(image.apply(*point)?);
        }
        Ok(())
    })?;
    let selection = Selection::parse("resname SOL and not name HW* or resid 5:500")?;
    runner.run("select atoms", atoms, || {
        let options = SelectionOptions::default();
        black_box(select_particles(&selection, &water.metadata, options)?);
        Ok(())
    })
}

/// Everything that AMBER, GROMACS, and OpenMM cannot hold.
const LOSSES: [LossKind; 5] = [
    LossKind::BondOrders,
    LossKind::StructuralMetadata,
    LossKind::DihedralKind,
    LossKind::RunSettings,
    LossKind::UnknownRunSettings,
];

fn convert(system: &LoadedSystem, output: &Path, directory: &Path) -> Outcome {
    let target = SystemFormat::from_path(output).ok_or("unknown system format")?;
    let options = ConversionOptions {
        policy: LOSSES
            .into_iter()
            .fold(ConversionPolicy::default(), ConversionPolicy::allow_loss),
        gromacs_method: Some(GromacsMethod::Pme),
        openmm_method: Some(OpenMmMethod::Pme),
        cutoff_nm: Some(0.9),
        coordinates_preserved_separately: true,
        ..ConversionOptions::default()
    };
    let prepared = prepare_conversion(system.clone(), target, &options)?;
    let coordinates = directory.join(if target == SystemFormat::AmberPrmtopInpcrd {
        "system.inpcrd"
    } else {
        "system.gro"
    });
    let mdp = directory.join("system.mdp");
    write_prepared_files(
        &prepared,
        &SystemOutputPaths {
            system: output,
            coordinates: Some(&coordinates),
            mdp: (target == SystemFormat::GromacsTopology).then_some(mdp.as_path()),
            restraint_coordinates: None,
            dihedral_tables: &[],
        },
    )?;
    Ok(())
}

fn systems(runner: &mut Runner, directory: &Path) -> Outcome {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/fixtures");
    let system = solvated_system(&fixtures, 27)?;
    let atoms = system.structure.atoms.len();
    for name in ["system.prmtop", "system.top", "system.xml"] {
        let path = directory.join(name);
        runner.run(&format!("convert to {name}"), atoms, || {
            convert(&system, &path, directory)
        })?;
        if !path.exists() {
            convert(&system, &path, directory)?;
        }
        let coordinates = match name {
            "system.prmtop" => directory.join("system.inpcrd"),
            _ => directory.join("system.gro"),
        };
        let options = SystemLoadOptions {
            mdp: (name == "system.top").then(|| directory.join("system.mdp")),
            ..SystemLoadOptions::default()
        };
        runner.run(&format!("load {name}"), atoms, || {
            black_box(load_system(&path, Some(&coordinates), &options)?);
            Ok(())
        })?;
    }
    let half = system.structure.atoms[..atoms / 27 * 13]
        .iter()
        .map(|atom| atom.id)
        .collect::<Vec<_>>();
    runner.run("slice a system", atoms, || {
        black_box(slice_system(&system, &half, SliceOptions::default())?);
        Ok(())
    })
}

fn main() -> Outcome {
    let mut runner = Runner {
        filter: None,
        results: Vec::new(),
    };
    let mut json = None::<PathBuf>;
    let mut arguments = std::env::args().skip(1);
    while let Some(argument) = arguments.next() {
        match argument.as_str() {
            // Cargo adds this one.
            "--bench" => {}
            "--json" => json = Some(arguments.next().ok_or("--json requires a path")?.into()),
            _ => runner.filter = Some(argument),
        }
    }
    let directory = tempfile::tempdir()?;
    println!("| Case | Atoms | Median, ms | Fastest, ms | Million atoms/s |");
    println!("|---|---:|---:|---:|---:|");
    trajectories(&mut runner, directory.path())?;
    geometry(&mut runner)?;
    systems(&mut runner, directory.path())?;
    if let Some(path) = json {
        std::fs::write(path, serde_json::to_vec_pretty(&runner.results)?)?;
    }
    Ok(())
}
