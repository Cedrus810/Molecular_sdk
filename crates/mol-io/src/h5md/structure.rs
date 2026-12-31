//! Particle identities and bonds, which H5MD itself does not define.
//!
//! The SDK writes one column per field under `h5md/modules/molecular_sdk`:
//! text as indexes into `<field>_table`, with -1 for a missing value. Bonds use
//! the standard `connectivity` group. GROMACS topologies are read as well.

use std::collections::HashMap;

use hdf5::types::VarLenUnicode;
use hdf5::{Dataset, File, Group};
use mol_core::{element_symbol, BondOrder, MolError, MolResult};
use ndarray::Array2;

use super::{checked, h5_error, read_strings};
use crate::{CanonicalParticleIds, MetadataBond, ParticleMetadata, StructureMetadata};

const SDK_MODULE: &str = "h5md/modules/molecular_sdk";
const GROMACS_MODULE: &str = "h5md/modules/gromacs_topology";
const BONDS: &str = "connectivity/bonds";
const MISSING: i64 = i64::MIN;

#[derive(Default)]
pub(super) struct StoredStructure {
    pub metadata: Option<StructureMetadata>,
    pub warnings: Vec<String>,
}

pub(super) fn read(
    file: &File,
    particles: usize,
    ids: Option<&[i64]>,
) -> MolResult<StoredStructure> {
    let mut stored = StoredStructure::default();
    let (named, orders) = if let Ok(module) = file.group(SDK_MODULE) {
        let version: Vec<i32> = module
            .attr("version")
            .and_then(|attribute| attribute.read_raw())
            .map_err(|error| h5_error(error, SDK_MODULE))?;
        if version.first() != Some(&1) {
            stored.warnings.push(format!(
                "{SDK_MODULE} version {version:?} is not supported; particle names were not read"
            ));
            return Ok(stored);
        }
        (
            read_columns(&module, particles)?,
            text_column(&module, "bond_order")?,
        )
    } else if let Ok(module) = file.group(GROMACS_MODULE) {
        (read_gromacs(file, &module)?, None)
    } else {
        return Ok(stored);
    };
    if named.len() != particles {
        stored.warnings.push(format!(
            "the stored topology names {} particle(s) but the trajectory has {particles}; names were not read",
            named.len()
        ));
        return Ok(stored);
    }
    let bonds = read_bonds(file, particles, ids, orders, &mut stored.warnings)?;
    stored.metadata = Some(StructureMetadata {
        particles: named,
        bonds,
    });
    Ok(stored)
}

fn integers(group: &Group, name: &str) -> MolResult<Vec<i64>> {
    let path = format!("{}/{name}", group.name());
    group
        .dataset(name)
        .and_then(|dataset| dataset.read_raw())
        .map_err(|error| h5_error(error, &path))
}

/// Resolves a column of indexes into its table; -1 stands for a missing value.
fn indexed_text(group: &Group, name: &str) -> MolResult<Vec<Option<String>>> {
    let path = format!("{}/{name}", group.name());
    let table_name = format!("{name}_table");
    let table = group
        .dataset(&table_name)
        .map_err(|error| h5_error(error, &path))?;
    let table = read_strings(&table, &path)?;
    integers(group, name)?
        .into_iter()
        .map(|index| match usize::try_from(index) {
            Err(_) => Ok(None),
            Ok(index) => table
                .get(index)
                .cloned()
                .map(Some)
                .ok_or_else(|| h5_error(format!("index {index} is not in {table_name}"), &path)),
        })
        .collect()
}

fn text_column(group: &Group, name: &str) -> MolResult<Option<Vec<Option<String>>>> {
    if group.link_exists(name) {
        indexed_text(group, name).map(Some)
    } else {
        Ok(None)
    }
}

fn read_columns(module: &Group, particles: usize) -> MolResult<Vec<ParticleMetadata>> {
    let check = |name: &str, length: usize| {
        if length == particles {
            Ok(())
        } else {
            Err(h5_error(
                format!("{length} value(s) do not match {particles} particle(s)"),
                &format!("{SDK_MODULE}/{name}"),
            ))
        }
    };
    let text = |name: &str| -> MolResult<Vec<Option<String>>> {
        match text_column(module, name)? {
            Some(values) => check(name, values.len()).map(|()| values),
            None => Ok(vec![None; particles]),
        }
    };
    let whole = |name: &str| -> MolResult<Vec<Option<i64>>> {
        if !module.link_exists(name) {
            return Ok(vec![None; particles]);
        }
        let values = integers(module, name)?;
        check(name, values.len())?;
        Ok(values
            .into_iter()
            .map(|value| (value != MISSING).then_some(value))
            .collect())
    };
    let out_of_range =
        |name: &str| h5_error("a value is out of range", &format!("{SDK_MODULE}/{name}"));
    let residue_number = |name: &str, value: Option<i64>| {
        value
            .map(|value| i32::try_from(value).map_err(|_| out_of_range(name)))
            .transpose()
    };

    let names = text("particle_name")?;
    let elements = text("element")?;
    let residue_names = text("residue_name")?;
    let insertion_codes = text("insertion_code")?;
    let chains = text("chain")?;
    let residue_numbers = whole("residue_number")?;
    let source_numbers = whole("source_number")?;
    let charges = if module.link_exists("formal_charge") {
        let values: Vec<f64> = module
            .dataset("formal_charge")
            .and_then(|dataset| dataset.read_raw())
            .map_err(|error| h5_error(error, SDK_MODULE))?;
        check("formal_charge", values.len())?;
        values
    } else {
        vec![f64::NAN; particles]
    };
    let label_atoms = text("label_atom")?;
    let label_asyms = text("label_asym")?;
    let label_entities = text("label_entity")?;
    let label_sequence = whole("label_seq")?;

    (0..particles)
        .map(|index| {
            let canonical = match (
                &label_atoms[index],
                &label_asyms[index],
                &label_entities[index],
            ) {
                (Some(atom), Some(asym), Some(entity)) => Some(CanonicalParticleIds {
                    atom_id: atom.clone(),
                    asym_id: asym.clone(),
                    entity_id: entity.clone(),
                    seq_id: residue_number("label_seq", label_sequence[index])?,
                }),
                _ => None,
            };
            Ok(ParticleMetadata {
                name: names[index].clone().unwrap_or_default(),
                element: elements[index].clone(),
                residue_name: residue_names[index].clone(),
                residue_number: residue_number("residue_number", residue_numbers[index])?,
                insertion_code: insertion_codes[index]
                    .as_ref()
                    .and_then(|code| code.chars().next()),
                chain_id: chains[index].clone(),
                source_number: source_numbers[index]
                    .map(|value| u32::try_from(value).map_err(|_| out_of_range("source_number")))
                    .transpose()?,
                formal_charge: Some(charges[index]).filter(|charge| !charge.is_nan()),
                canonical,
            })
        })
        .collect()
}

/// GROMACS 2026 up to 2026.3 stored residue numbers one too high.
fn gromacs_residue_offset(file: &File) -> i64 {
    let creator = |name: &str| {
        file.group("h5md/creator")
            .and_then(|creator| creator.attr(name))
            .and_then(|attribute| attribute.read_scalar::<VarLenUnicode>())
            .ok()
            .and_then(|value| checked(&value, "h5md/creator").ok())
            .unwrap_or_default()
    };
    let version = creator("version");
    let release = version
        .split(|character: char| !(character.is_ascii_digit() || character == '.'))
        .next()
        .unwrap_or_default();
    i64::from(
        creator("name") == "GROMACS"
            && matches!(release, "2026" | "2026.0" | "2026.1" | "2026.2" | "2026.3"),
    )
}

struct GromacsMolecule {
    particles: Vec<ParticleMetadata>,
    residue_numbers: Vec<i64>,
    residues: i64,
}

fn read_gromacs_molecule(module: &Group, name: &str, offset: i64) -> MolResult<GromacsMolecule> {
    let path = format!("{GROMACS_MODULE}/{name}");
    let group = module.group(name).map_err(|error| h5_error(error, &path))?;
    let names = indexed_text(&group, "particle_name")?;
    let residue_names = indexed_text(&group, "residue_name")?;
    let residue_numbers = integers(&group, "residue_id")?;
    let species = integers(&group, "species")?;
    let residues = group
        .attr("residue_count")
        .and_then(|attribute| attribute.read_scalar::<i64>())
        .map_err(|error| h5_error(error, &path))?;
    if [residue_names.len(), residue_numbers.len(), species.len()] != [names.len(); 3] {
        return Err(h5_error("the particle columns differ in length", &path));
    }
    let particles = names
        .into_iter()
        .zip(residue_names)
        .zip(species)
        .map(|((name, residue_name), species)| {
            let mut particle = ParticleMetadata::new(name.unwrap_or_default());
            particle.residue_name = residue_name;
            particle.element = u8::try_from(species)
                .ok()
                .and_then(element_symbol)
                .map(str::to_owned);
            particle
        })
        .collect();
    Ok(GromacsMolecule {
        particles,
        residue_numbers: residue_numbers
            .into_iter()
            .map(|number| number - offset)
            .collect(),
        residues,
    })
}

/// Expands the molecule blocks. Like GROMACS, molecules with one residue are
/// numbered on from the largest residue number of the others.
fn read_gromacs(file: &File, module: &Group) -> MolResult<Vec<ParticleMetadata>> {
    let names = module
        .attr("molecule_block_names")
        .map_err(|error| h5_error(error, GROMACS_MODULE))
        .and_then(|attribute| read_strings(&attribute, GROMACS_MODULE))?;
    let counts: Vec<i64> = module
        .attr("molecule_block_counts")
        .and_then(|attribute| attribute.read_raw())
        .map_err(|error| h5_error(error, GROMACS_MODULE))?;
    if names.len() != counts.len() {
        return Err(h5_error(
            "the molecule block lists differ in length",
            GROMACS_MODULE,
        ));
    }
    let offset = gromacs_residue_offset(file);
    let mut molecules = HashMap::new();
    for name in &names {
        if !molecules.contains_key(name) {
            molecules.insert(name, read_gromacs_molecule(module, name, offset)?);
        }
    }
    let mut next = molecules
        .values()
        .filter(|molecule| molecule.residues > 1)
        .flat_map(|molecule| &molecule.residue_numbers)
        .copied()
        .max()
        .unwrap_or(0)
        .max(0)
        + 1;
    let mut particles = Vec::new();
    for (name, count) in names.iter().zip(counts) {
        let molecule = &molecules[name];
        for _ in 0..count {
            let renumbered = (molecule.residues == 1).then_some(next);
            next += i64::from(renumbered.is_some());
            for (particle, number) in molecule.particles.iter().zip(&molecule.residue_numbers) {
                let mut particle = particle.clone();
                particle.residue_number = i32::try_from(renumbered.unwrap_or(*number)).ok();
                particles.push(particle);
            }
        }
    }
    Ok(particles)
}

fn order_name(order: BondOrder) -> Option<&'static str> {
    match order {
        BondOrder::Single => Some("single"),
        BondOrder::Double => Some("double"),
        BondOrder::Triple => Some("triple"),
        BondOrder::Aromatic => Some("aromatic"),
        BondOrder::Unknown => None,
    }
}

fn read_bonds(
    file: &File,
    particles: usize,
    ids: Option<&[i64]>,
    orders: Option<Vec<Option<String>>>,
    warnings: &mut Vec<String>,
) -> MolResult<Vec<MetadataBond>> {
    if !file.link_exists(BONDS) {
        return Ok(Vec::new());
    }
    let Ok(dataset) = file.dataset(BONDS) else {
        warnings.push(format!("{BONDS} varies with time and was ignored"));
        return Ok(Vec::new());
    };
    let shape = dataset.shape();
    let [count, 2] = shape[..] else {
        return Err(h5_error(
            format!("expected shape [bonds, 2], found {shape:?}"),
            BONDS,
        ));
    };
    if orders.as_ref().is_some_and(|orders| orders.len() != count) {
        return Err(h5_error("the bond orders do not match the bonds", BONDS));
    }
    let values: Vec<i64> = dataset.read_raw().map_err(|error| h5_error(error, BONDS))?;
    // With an `id` element, tuples hold identifiers instead of indexes.
    let slots = ids.map(|ids| {
        ids.iter()
            .enumerate()
            .map(|(slot, id)| (*id, slot))
            .collect::<HashMap<_, _>>()
    });
    let particle = |value: i64| {
        match &slots {
            Some(slots) => slots.get(&value).copied(),
            None => usize::try_from(value)
                .ok()
                .filter(|index| *index < particles),
        }
        .ok_or_else(|| h5_error(format!("a bond refers to unknown particle {value}"), BONDS))
    };
    values
        .as_chunks::<2>()
        .0
        .iter()
        .enumerate()
        .map(|(row, pair)| {
            let order = orders
                .as_ref()
                .and_then(|orders| orders[row].as_deref())
                .and_then(|name| {
                    [
                        BondOrder::Single,
                        BondOrder::Double,
                        BondOrder::Triple,
                        BondOrder::Aromatic,
                    ]
                    .into_iter()
                    .find(|order| order_name(*order) == Some(name))
                })
                .unwrap_or(BondOrder::Unknown);
            Ok(MetadataBond {
                first: particle(pair[0])?,
                second: particle(pair[1])?,
                order,
            })
        })
        .collect()
}

fn write_numbers<T: hdf5::H5Type>(group: &Group, name: &str, values: &[T]) -> MolResult<Dataset> {
    let path = format!("{SDK_MODULE}/{name}");
    let dataset = group
        .new_dataset::<T>()
        .shape(values.len())
        .chunk(values.len())
        .shuffle()
        .deflate(6)
        .create(name)
        .map_err(|error| h5_error(error, &path))?;
    dataset
        .write_raw(values)
        .map_err(|error| h5_error(error, &path))?;
    Ok(dataset)
}

/// Writes nothing when every value is missing.
fn write_text<'a>(
    group: &Group,
    name: &str,
    values: impl Iterator<Item = Option<&'a str>>,
) -> MolResult<()> {
    let mut table: Vec<VarLenUnicode> = Vec::new();
    let mut known = HashMap::new();
    let mut indexes = Vec::new();
    for value in values {
        indexes.push(match value {
            None => -1,
            Some(text) => match known.get(text) {
                Some(index) => *index,
                None => {
                    let index = i32::try_from(table.len())
                        .map_err(|_| MolError::invalid("too many distinct names"))?;
                    table.push(text.parse().map_err(|_| {
                        MolError::invalid(format!("{name} {text:?} cannot be stored in H5MD"))
                    })?);
                    known.insert(text, index);
                    index
                }
            },
        });
    }
    if table.is_empty() {
        return Ok(());
    }
    write_numbers(group, name, &indexes)?;
    let table_name = format!("{name}_table");
    group
        .new_dataset::<VarLenUnicode>()
        .shape(table.len())
        .create(table_name.as_str())
        .and_then(|dataset| dataset.write_raw(&table))
        .map_err(|error| h5_error(error, &format!("{SDK_MODULE}/{table_name}")))
}

fn write_whole(
    group: &Group,
    name: &str,
    values: impl Iterator<Item = Option<i64>>,
) -> MolResult<()> {
    let values = values.collect::<Vec<_>>();
    if values.iter().all(Option::is_none) {
        return Ok(());
    }
    let stored = values
        .iter()
        .map(|value| value.unwrap_or(MISSING))
        .collect::<Vec<_>>();
    write_numbers(group, name, &stored)?
        .new_attr::<i64>()
        .create("missing")
        .and_then(|attribute| attribute.write_scalar(&MISSING))
        .map_err(|error| h5_error(error, &format!("{SDK_MODULE}/{name}")))
}

pub(super) fn write(file: &File, particles: &Group, metadata: &StructureMetadata) -> MolResult<()> {
    let module = file
        .create_group(SDK_MODULE)
        .map_err(|error| h5_error(error, SDK_MODULE))?;
    module
        .new_attr::<i32>()
        .shape([2])
        .create("version")
        .and_then(|version| version.write_raw(&[1, 0]))
        .map_err(|error| h5_error(error, SDK_MODULE))?;
    let atoms = &metadata.particles;
    let labels = atoms
        .iter()
        .map(|atom| atom.canonical.as_ref())
        .collect::<Vec<_>>();
    let codes = atoms
        .iter()
        .map(|atom| atom.insertion_code.map(String::from))
        .collect::<Vec<_>>();
    write_text(
        &module,
        "particle_name",
        atoms.iter().map(|atom| Some(atom.name.as_str())),
    )?;
    write_text(
        &module,
        "element",
        atoms.iter().map(|atom| atom.element.as_deref()),
    )?;
    write_text(
        &module,
        "residue_name",
        atoms.iter().map(|atom| atom.residue_name.as_deref()),
    )?;
    write_text(
        &module,
        "insertion_code",
        codes.iter().map(Option::as_deref),
    )?;
    write_text(
        &module,
        "chain",
        atoms.iter().map(|atom| atom.chain_id.as_deref()),
    )?;
    write_whole(
        &module,
        "residue_number",
        atoms.iter().map(|atom| atom.residue_number.map(i64::from)),
    )?;
    write_whole(
        &module,
        "source_number",
        atoms.iter().map(|atom| atom.source_number.map(i64::from)),
    )?;
    if atoms.iter().any(|atom| atom.formal_charge.is_some()) {
        let charges = atoms
            .iter()
            .map(|atom| atom.formal_charge.unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        write_numbers(&module, "formal_charge", &charges)?;
    }
    write_text(
        &module,
        "label_atom",
        labels.iter().map(|ids| ids.map(|ids| ids.atom_id.as_str())),
    )?;
    write_text(
        &module,
        "label_asym",
        labels.iter().map(|ids| ids.map(|ids| ids.asym_id.as_str())),
    )?;
    write_text(
        &module,
        "label_entity",
        labels
            .iter()
            .map(|ids| ids.map(|ids| ids.entity_id.as_str())),
    )?;
    write_whole(
        &module,
        "label_seq",
        labels
            .iter()
            .map(|ids| ids.and_then(|ids| ids.seq_id).map(i64::from)),
    )?;
    if metadata.bonds.is_empty() {
        return Ok(());
    }
    let mut pairs = Vec::with_capacity(metadata.bonds.len() * 2);
    for bond in &metadata.bonds {
        if bond.first >= atoms.len() || bond.second >= atoms.len() {
            return Err(MolError::invalid("a bond refers to an unknown particle"));
        }
        pairs.extend([bond.first as i64, bond.second as i64]);
    }
    let pairs = Array2::from_shape_vec((metadata.bonds.len(), 2), pairs)
        .map_err(|error| MolError::invalid(error.to_string()))?;
    let connectivity = file
        .create_group("connectivity")
        .map_err(|error| h5_error(error, "connectivity"))?;
    let dataset = connectivity
        .new_dataset::<i64>()
        .shape((metadata.bonds.len(), 2))
        .create("bonds")
        .map_err(|error| h5_error(error, BONDS))?;
    dataset
        .write(&pairs)
        .map_err(|error| h5_error(error, BONDS))?;
    dataset
        .new_reference_attr("particles_group", particles)
        .map_err(|error| h5_error(error, BONDS))?;
    write_text(
        &module,
        "bond_order",
        metadata.bonds.iter().map(|bond| order_name(bond.order)),
    )
}
