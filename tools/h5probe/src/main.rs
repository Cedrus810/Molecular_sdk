use std::path::{Path, PathBuf};

use hdf5_pure::{AttrValue, DeflateLevel, Error, File, FileBuilder, MaxExtent};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = PathBuf::from("tests/fixtures/generated/stream.h5");
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    write_and_append(&path)?;
    verify_reopen(&path)?;
    verify_external(Path::new("tests/fixtures/generated/external.h5"))?;
    println!("hdf5-pure negative probe passed: rank-2 streaming append unsupported");
    Ok(())
}

fn write_and_append(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let mut root = FileBuilder::new();
    let mut particles = root.create_group("particles");
    particles.set_attr("version", AttrValue::String("1.0".into()));
    let mut box_group = particles.create_group("box");
    box_group.create_dataset("boundary").with_data(&[1u8, 1, 1]);
    box_group.set_attr("dimension", AttrValue::I64(3));

    let mut value = particles.create_group("value");
    value
        .create_dataset("step")
        .with_data(&[0i64])
        .with_shape(&[1])
        .with_maxshape(&[MaxExtent::unlimited()])
        .with_chunks(&[2]);
    value
        .create_dataset("time")
        .with_data(&[0.0f64])
        .with_shape(&[1])
        .with_maxshape(&[MaxExtent::unlimited()])
        .with_chunks(&[2]);
    value
        .create_dataset("position")
        .with_data(&[0.0f64, 0.0, 0.0])
        .with_shape(&[1, 3])
        .with_maxshape(&[MaxExtent::unlimited(), MaxExtent::fixed(3)?])
        .with_chunks(&[2, 3])
        .with_shuffle()
        .with_deflate(DeflateLevel::Six);
    particles.add_group(value.finish());
    particles.add_group(box_group.finish());

    let mut edges = particles.create_group("edges");
    edges
        .create_dataset("box")
        .with_data(&[2.0f64, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0])
        .with_shape(&[1, 3, 3])
        .with_maxshape(&[
            MaxExtent::unlimited(),
            MaxExtent::fixed(3)?,
            MaxExtent::fixed(3)?,
        ])
        .with_chunks(&[2, 3, 3]);
    particles.add_group(edges.finish());
    root.add_group(particles.finish());
    root.write(path)?;

    let file = File::open_rw(path)?;
    file.dataset("particles/value/step")?
        .append(&[50i64, 100, 150])?;
    file.dataset("particles/value/time")?
        .append(&[0.1, 0.2, 0.3])?;
    let mut position = file.dataset("particles/value/position")?;
    match position.append(&[0.1f64, 0.0, 0.0]) {
        Err(Error::AppendInPlaceUnsupported(_)) => {}
        Err(error) => return Err(error.into()),
        Ok(()) => return Err("rank-2 append unexpectedly succeeded".into()),
    }
    file.close()?;
    Ok(())
}

fn verify_reopen(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::open(path)?;
    assert_eq!(file.dataset("particles/value/step")?.shape()?, vec![4]);
    assert_eq!(
        file.dataset("particles/value/step")?.read::<i64>()?,
        vec![0, 50, 100, 150]
    );
    assert_eq!(
        file.dataset("particles/value/position")?.shape()?,
        vec![1, 3]
    );
    assert_eq!(file.dataset("particles/edges/box")?.shape()?, vec![1, 3, 3]);
    assert_eq!(
        file.dataset("particles/value/position")?.filters()?,
        vec![hdf5_pure::FilterId::Shuffle, hdf5_pure::FilterId::Deflate]
    );
    println!("rank-1 append, reopen, partial read, and filters verified");
    Ok(())
}

fn verify_external(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::open(path)?;
    assert_eq!(
        file.dataset("particles/value/step")?.read::<i64>()?,
        vec![7, 8]
    );
    assert_eq!(
        file.dataset("particles/value/position")?.read::<f64>()?,
        vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    );
    println!("independent libhdf5 fixture read successfully");
    Ok(())
}
