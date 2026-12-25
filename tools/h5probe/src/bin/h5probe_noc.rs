use std::path::Path;

use hdf5::File;
use ndarray::{Array1, Array2, Array3};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = Path::new("tests/fixtures/generated/stream_noc.h5");
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    write_and_append(path)?;
    verify_reopen(path)?;
    verify_external(Path::new("tests/fixtures/generated/external.h5"))?;
    verify_truncated(path)?;
    println!("hdf5-no-c probe passed: {}", path.display());
    Ok(())
}

fn write_and_append(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::create(path)?;
    let particles = file.create_group("particles")?;
    particles
        .new_attr::<u64>()
        .create("version")?
        .write_scalar(&1)?;
    let box_group = particles.create_group("box")?;
    box_group
        .new_dataset::<u8>()
        .shape([3])
        .create("boundary")?
        .write(&[1u8, 1, 1])?;
    box_group
        .new_attr::<i64>()
        .create("dimension")?
        .write_scalar(&3)?;

    let value = particles.create_group("value")?;
    let step = value
        .new_dataset::<i64>()
        .shape(0..)
        .chunk(2)
        .create("step")?;
    let time = value
        .new_dataset::<f64>()
        .shape(0..)
        .chunk(2)
        .create("time")?;
    let position = value
        .new_dataset::<f64>()
        .shape((0.., 3))
        .chunk((2, 3))
        .shuffle()
        .deflate(6)
        .create("position")?;
    let edges = particles.create_group("edges")?;
    let box_data = edges
        .new_dataset::<f64>()
        .shape((0.., 3, 3))
        .chunk((2, 3, 3))
        .create("box")?;

    for frame in 0..4usize {
        step.resize(frame + 1)?;
        time.resize(frame + 1)?;
        position.resize((frame + 1, 3))?;
        box_data.resize((frame + 1, 3, 3))?;
        step.write_slice(
            &Array1::from_vec(vec![(frame * 50) as i64]),
            (frame..frame + 1,),
        )?;
        time.write_slice(
            &Array1::from_vec(vec![frame as f64 / 10.0]),
            (frame..frame + 1,),
        )?;
        let x = frame as f64 / 10.0;
        position.write_slice(
            &Array2::from_shape_vec((1, 3), vec![x, 0.0, 0.0])?,
            (frame..frame + 1, ..),
        )?;
        let edge = (frame + 2) as f64 / 10.0;
        let matrix = Array3::from_shape_vec(
            (1, 3, 3),
            vec![edge, 0.0, 0.0, 0.0, edge, 0.0, 0.0, 0.0, edge],
        )?;
        box_data.write_slice(&matrix, (frame..frame + 1, .., ..))?;
        file.flush()?;
    }
    file.close()?;
    Ok(())
}

fn verify_reopen(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::open(path)?;
    assert_eq!(file.dataset("particles/value/step")?.shape(), &[4]);
    assert_eq!(
        file.dataset("particles/value/step")?.read_raw::<i64>()?,
        vec![0, 50, 100, 150]
    );
    assert_eq!(file.dataset("particles/value/position")?.shape(), &[4, 3]);
    assert_eq!(
        file.dataset("particles/value/position")?
            .read_slice::<f64, _, _>((2..4, ..))?,
        Array2::from_shape_vec((2, 3), vec![0.2, 0.0, 0.0, 0.3, 0.0, 0.0])?
    );
    assert_eq!(file.dataset("particles/edges/box")?.shape(), &[4, 3, 3]);
    assert_eq!(
        file.dataset("particles/edges/box")?
            .read_raw::<f64>()?
            .len(),
        36
    );
    assert_eq!(
        file.dataset("particles/value/position")?.chunk(),
        Some(vec![2, 3])
    );
    assert_eq!(file.dataset("particles/value/position")?.filters().len(), 2);
    file.close()?;
    println!("reopen, cross-chunk append, partial read, and filters verified");
    Ok(())
}

fn verify_external(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::open(path)?;
    assert_eq!(
        file.dataset("particles/value/step")?.read_raw::<i64>()?,
        vec![7, 8]
    );
    assert_eq!(
        file.dataset("particles/value/position")?
            .read_raw::<f64>()?,
        vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    );
    file.close()?;
    println!("independent libhdf5 fixture read successfully");
    Ok(())
}

fn verify_truncated(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let bytes = std::fs::read(path)?;
    let truncated = path.with_file_name("truncated.h5");
    std::fs::write(&truncated, &bytes[..bytes.len() / 2])?;
    let result = File::open(&truncated).and_then(|file| {
        let read = file
            .dataset("particles/value/position")
            .and_then(|dataset| dataset.read_raw::<f64>());
        file.close()?;
        read.map(|_| ())
    });
    assert!(
        result.is_err(),
        "reading a truncated dataset unexpectedly succeeded"
    );
    println!("truncated input rejected");
    Ok(())
}
