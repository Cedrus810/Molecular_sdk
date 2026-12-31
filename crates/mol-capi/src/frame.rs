//! Frame handles. A handle shares ownership of an immutable frame.

use std::sync::Arc;

use molecular_sdk::{
    select_frame_atoms, AtomId, Cell, Frame, MolError, MolResult, Periodicity, Time,
};

use crate::error::{argument, guard};
use crate::{array, clear, handle, handle_mut, release, store, vector_length};

#[allow(non_camel_case_types)]
pub struct mol_frame {
    pub(crate) frame: Arc<Frame>,
}

/// Mutable access. When a tensor, a reader, or another handle shares the data,
/// this handle first gets its own copy, so the others never see a change.
fn writable(frame: &mut mol_frame) -> &mut Frame {
    Arc::make_mut(&mut frame.frame)
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_create(
    particle_count: usize,
    positions: *const f64,
    out: *mut *mut mol_frame,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires three values per particle.
        let positions = unsafe { array(positions, vector_length(particle_count)?, "positions") }?;
        let frame = Arc::new(Frame::new(positions.to_vec())?);
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_frame { frame }) };
        Ok(())
    })
}

/// Another handle to the same data; nothing is copied.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_share(frame: *const mol_frame, out: *mut *mut mol_frame) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let frame = Arc::clone(&unsafe { handle(frame, "frame") }?.frame);
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_frame { frame }) };
        Ok(())
    })
}

/// A copy of the listed atoms in the given order.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_select(
    frame: *const mol_frame,
    atoms: *const u32,
    atom_count: usize,
    out: *mut *mut mol_frame,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let frame = unsafe { handle(frame, "frame") }?;
        // SAFETY: the header requires `atom_count` readable indexes.
        let atoms = unsafe { array(atoms, atom_count, "atoms") }?
            .iter()
            .map(|atom| AtomId::from_raw(*atom))
            .collect::<Vec<_>>();
        let frame = Arc::new(select_frame_atoms(&frame.frame, &atoms)?);
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_frame { frame }) };
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_free(frame: *mut mol_frame) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(frame) };
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_particle_count(frame: *const mol_frame) -> usize {
    // SAFETY: the header requires null or a live handle.
    unsafe { frame.as_ref() }.map_or(0, |frame| frame.frame.particle_count())
}

fn data(values: Option<&[f64]>) -> *const f64 {
    values.map_or(std::ptr::null(), <[f64]>::as_ptr)
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_positions(frame: *const mol_frame) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    data(unsafe { frame.as_ref() }.map(|frame| frame.frame.positions()))
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_velocities(frame: *const mol_frame) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    data(unsafe { frame.as_ref() }.and_then(|frame| frame.frame.velocities()))
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_forces(frame: *const mol_frame) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    data(unsafe { frame.as_ref() }.and_then(|frame| frame.frame.forces()))
}

/// Writes a present value and returns whether there was one.
///
/// # Safety
/// `out` must be null or valid for writing.
unsafe fn optional<T>(value: Option<T>, out: *mut T) -> bool {
    match value {
        Some(value) => {
            if !out.is_null() {
                // SAFETY: non-null and writable according to the caller.
                unsafe { out.write(value) };
            }
            true
        }
        None => false,
    }
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_step(frame: *const mol_frame, step: *mut i64) -> bool {
    // SAFETY: the header requires null or a live handle and a writable output.
    unsafe { optional(frame.as_ref().and_then(|frame| frame.frame.step()), step) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_time(frame: *const mol_frame, time_ps: *mut f64) -> bool {
    // SAFETY: the header requires null or a live handle and a writable output.
    unsafe {
        optional(
            frame
                .as_ref()
                .and_then(|frame| frame.frame.time())
                .map(Time::as_ps),
            time_ps,
        )
    }
}

const PERIODICITY_UNKNOWN: i32 = -1;

/// Writes a present cell and returns whether there was one.
///
/// # Safety
/// The outputs must be null or valid for writing.
pub(crate) unsafe fn write_cell(
    cell: Option<&Cell>,
    vectors_nm: *mut [f64; 9],
    periodic: *mut [i32; 3],
) -> bool {
    let vectors = cell.map(|cell| {
        let [a, b, c] = cell.vectors;
        [a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]]
    });
    let flags = cell.map(|cell| {
        cell.periodicity.map(|axis| match axis {
            Periodicity::Periodic => 1,
            Periodicity::NonPeriodic => 0,
            Periodicity::Unknown => PERIODICITY_UNKNOWN,
        })
    });
    // SAFETY: forwarded from the caller.
    unsafe { optional(vectors, vectors_nm) && optional(flags, periodic) }
}

/// Reads a cell. Null flags mean periodic along every vector.
///
/// # Safety
/// `periodic` must be null or valid for reading.
pub(crate) unsafe fn cell_argument(v: &[f64; 9], periodic: *const [i32; 3]) -> MolResult<Cell> {
    // SAFETY: forwarded from the caller.
    let flags = unsafe { periodic.as_ref() }.copied().unwrap_or([1; 3]);
    let mut periodicity = [Periodicity::Periodic; 3];
    for (axis, flag) in periodicity.iter_mut().zip(flags) {
        *axis = match flag {
            1 => Periodicity::Periodic,
            0 => Periodicity::NonPeriodic,
            PERIODICITY_UNKNOWN => Periodicity::Unknown,
            _ => return Err(argument("periodicity must be 1, 0, or -1")),
        };
    }
    Cell::new(
        [[v[0], v[1], v[2]], [v[3], v[4], v[5]], [v[6], v[7], v[8]]],
        periodicity,
    )
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_cell(
    frame: *const mol_frame,
    vectors_nm: *mut [f64; 9],
    periodic: *mut [i32; 3],
) -> bool {
    // SAFETY: the header requires null or a live handle, and null or writable
    // arrays of nine and three values.
    unsafe {
        write_cell(
            frame.as_ref().and_then(|frame| frame.frame.cell()),
            vectors_nm,
            periodic,
        )
    }
}

#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_positions(
    frame: *mut mol_frame,
    positions: *const f64,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires three values per particle.
        let values = unsafe { array(positions, frame.positions().len(), "positions") }?;
        frame.set_positions_from_slice(values)
    })
}

/// # Safety
/// `values` must be null or hold three values per particle.
unsafe fn vectors(frame: &Frame, values: *const f64, name: &str) -> MolResult<Option<Vec<f64>>> {
    if values.is_null() {
        return Ok(None);
    }
    // SAFETY: forwarded from the caller.
    unsafe { array(values, frame.positions().len(), name) }.map(|values| Some(values.to_vec()))
}

/// Null removes the velocities.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_velocities(
    frame: *mut mol_frame,
    velocities: *const f64,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires null or three values per particle.
        let values = unsafe { vectors(frame, velocities, "velocities") }?;
        frame.set_velocities(values)
    })
}

/// Null removes the forces.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_forces(frame: *mut mol_frame, forces: *const f64) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires null or three values per particle.
        let values = unsafe { vectors(frame, forces, "forces") }?;
        frame.set_forces(values)
    })
}

/// Null removes the step.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_step(frame: *mut mol_frame, step: *const i64) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires null or a readable value.
        frame.set_step(unsafe { step.as_ref() }.copied());
        Ok(())
    })
}

/// Null removes the time.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_time(frame: *mut mol_frame, time_ps: *const f64) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires null or a readable value.
        let time = unsafe { time_ps.as_ref() }
            .map(|time| Time::from_ps(*time))
            .transpose()?;
        frame.set_time(time)
    })
}

/// Null vectors remove the cell; null flags mean fully periodic.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_set_cell(
    frame: *mut mol_frame,
    vectors_nm: *const [f64; 9],
    periodic: *const [i32; 3],
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        // SAFETY: the header requires null or nine readable values.
        let Some(v) = (unsafe { vectors_nm.as_ref() }) else {
            return frame.set_cell(None);
        };
        // SAFETY: the header requires null or three readable values.
        frame.set_cell(Some(unsafe { cell_argument(v, periodic) }?))
    })
}

/// Rebuilds molecules split by periodic boundaries, using `bond_count` pairs
/// of atom indexes.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_make_whole(
    frame: *mut mol_frame,
    bonds: *const u32,
    bond_count: usize,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frame = writable(unsafe { handle_mut(frame, "frame") }?);
        let length = bond_count
            .checked_mul(2)
            .ok_or_else(|| argument("bond count is too large"))?;
        // SAFETY: the header requires two readable indexes per bond.
        let bonds = unsafe { array(bonds, length, "bonds") }?;
        let connectivity = molecular_sdk::Connectivity::from_pairs(
            frame.particle_count(),
            bonds
                .as_chunks::<2>()
                .0
                .iter()
                .map(|[first, second]| (AtomId::from_raw(*first), AtomId::from_raw(*second))),
        )?;
        let cell = *frame
            .cell()
            .ok_or_else(|| MolError::invalid("the frame has no cell"))?;
        let mut positions = frame.positions().to_vec();
        molecular_sdk::make_whole(&mut positions, &cell, &connectivity)?;
        frame.set_positions_from_slice(&positions)
    })
}
