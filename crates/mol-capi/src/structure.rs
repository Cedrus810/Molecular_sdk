//! Atom names and atom selection.

use std::ffi::{c_char, CString};

use molecular_sdk::{
    detect_trajectory_format, open_trajectory, select_particles, Frame, MissingFieldPolicy,
    MolError, ParticleMetadata, ReadStatus, Selection, SelectionOptions, StructureMetadata,
    TrajectoryReader,
};

use crate::error::{argument, c_string, guard};
use crate::reader::{mol_read_options, read_options};
use crate::{clear, handle, path_argument, release, store, text_argument};

struct Labels {
    name: CString,
    element: Option<CString>,
    residue: Option<CString>,
    chain: Option<CString>,
}

#[allow(non_camel_case_types)]
pub struct mol_structure {
    pub(crate) metadata: StructureMetadata,
    labels: Vec<Labels>,
}

impl mol_structure {
    pub(crate) fn new(metadata: StructureMetadata) -> Self {
        let text = |value: &Option<String>| value.as_deref().map(c_string);
        let labels = metadata
            .particles
            .iter()
            .map(|particle| Labels {
                name: c_string(&particle.name),
                element: text(&particle.element),
                residue: text(&particle.residue_name),
                chain: text(&particle.chain_id),
            })
            .collect();
        Self { metadata, labels }
    }
}

/// Strings are owned by the structure; missing ones are null.
#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_atom {
    pub name: *const c_char,
    pub element: *const c_char,
    pub residue_name: *const c_char,
    pub chain: *const c_char,
    pub residue_number: i32,
    pub serial: u32,
    pub has_residue_number: bool,
    pub has_serial: bool,
}

pub(crate) fn metadata_of(reader: &dyn TrajectoryReader) -> Option<StructureMetadata> {
    reader.structure_metadata().cloned().or_else(|| {
        reader.particle_names().map(|names| StructureMetadata {
            particles: names
                .iter()
                .map(|name| ParticleMetadata::new(name.clone()))
                .collect(),
            bonds: Vec::new(),
        })
    })
}

/// Reads the atom names of the first frame of a PDB, mmCIF, GRO, or XYZ file.
#[no_mangle]
pub unsafe extern "C" fn mol_structure_open(
    path: *const c_char,
    options: *const mol_read_options,
    out: *mut *mut mol_structure,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a terminated string.
        let path = unsafe { path_argument(path) }?;
        // SAFETY: the header requires null or initialized options.
        let options = unsafe { read_options(options) }?;
        let format = detect_trajectory_format(&path)?;
        let mut reader = open_trajectory(&path, format, &options)?;
        if reader.read_into(&mut Frame::empty())? != ReadStatus::Ready {
            return Err(MolError::invalid(
                "the structure file has no complete frame",
            ));
        }
        let metadata = metadata_of(reader.as_ref()).ok_or_else(|| {
            MolError::unsupported(format!(
                "{} files do not store atom names",
                format.extension()
            ))
        })?;
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_structure::new(metadata)) };
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_structure_free(structure: *mut mol_structure) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(structure) };
}

#[no_mangle]
pub unsafe extern "C" fn mol_structure_particle_count(structure: *const mol_structure) -> usize {
    // SAFETY: the header requires null or a live handle.
    unsafe { structure.as_ref() }.map_or(0, |structure| structure.labels.len())
}

#[no_mangle]
pub unsafe extern "C" fn mol_structure_atom(
    structure: *const mol_structure,
    index: usize,
    out: *mut mol_atom,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle.
        let structure = unsafe { handle(structure, "structure") }?;
        if out.is_null() {
            return Err(argument("output pointer must not be null"));
        }
        let (Some(labels), Some(particle)) = (
            structure.labels.get(index),
            structure.metadata.particles.get(index),
        ) else {
            return Err(argument("atom index is out of bounds"));
        };
        let text = |value: &Option<CString>| {
            value
                .as_ref()
                .map_or(std::ptr::null(), |value| value.as_ptr())
        };
        let atom = mol_atom {
            name: labels.name.as_ptr(),
            element: text(&labels.element),
            residue_name: text(&labels.residue),
            chain: text(&labels.chain),
            residue_number: particle.residue_number.unwrap_or_default(),
            serial: particle.source_number.unwrap_or_default(),
            has_residue_number: particle.residue_number.is_some(),
            has_serial: particle.source_number.is_some(),
        };
        // SAFETY: non-null and writable according to the header.
        unsafe { out.write(atom) };
        Ok(())
    })
}

/// Evaluates a selection. The indexes must be released with
/// [`mol_indexes_free`].
#[no_mangle]
pub unsafe extern "C" fn mol_structure_select(
    structure: *const mol_structure,
    expression: *const c_char,
    skip_missing_fields: bool,
    atoms: *mut *mut u32,
    atom_count: *mut usize,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(atoms) }?;
        if atom_count.is_null() {
            return Err(argument("atom_count must not be null"));
        }
        // SAFETY: the header requires a live handle.
        let structure = unsafe { handle(structure, "structure") }?;
        // SAFETY: the header requires a terminated string.
        let expression = unsafe { text_argument(expression, "expression") }?;
        let options = SelectionOptions {
            missing_field: if skip_missing_fields {
                MissingFieldPolicy::Skip
            } else {
                MissingFieldPolicy::Error
            },
        };
        let selected =
            select_particles(&Selection::parse(expression)?, &structure.metadata, options)?
                .atoms
                .iter()
                .map(|atom| atom.raw())
                .collect::<Box<[u32]>>();
        // SAFETY: non-null and writable according to the header.
        unsafe {
            atom_count.write(selected.len());
            atoms.write(Box::into_raw(selected).cast());
        }
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_indexes_free(atoms: *mut u32, atom_count: usize) {
    if !atoms.is_null() {
        let slice = std::ptr::slice_from_raw_parts_mut(atoms, atom_count);
        // SAFETY: created by `mol_structure_select` with this length.
        drop(unsafe { Box::from_raw(slice) });
    }
}
