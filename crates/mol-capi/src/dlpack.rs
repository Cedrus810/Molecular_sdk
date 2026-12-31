//! DLPack export of frame arrays as CPU tensors of shape `[N, 3]`.

use std::ffi::c_void;
use std::sync::Arc;

use molecular_sdk::{Frame, MolError, MolResult};

use crate::error::{argument, guard};
use crate::frame::mol_frame;
use crate::{clear, handle};

pub const MOL_FIELD_POSITIONS: i32 = 0;
pub const MOL_FIELD_VELOCITIES: i32 = 1;
pub const MOL_FIELD_FORCES: i32 = 2;

const DEVICE_CPU: i32 = 1;
const TYPE_FLOAT: u8 = 2;
const FLAG_READ_ONLY: u64 = 1;

#[repr(C)]
pub struct DLDevice {
    pub device_type: i32,
    pub device_id: i32,
}

#[repr(C)]
pub struct DLDataType {
    pub code: u8,
    pub bits: u8,
    pub lanes: u16,
}

#[repr(C)]
pub struct DLTensor {
    pub data: *mut c_void,
    pub device: DLDevice,
    pub ndim: i32,
    pub dtype: DLDataType,
    pub shape: *mut i64,
    pub strides: *mut i64,
    pub byte_offset: u64,
}

/// The unversioned DLPack structure, which cannot mark data as read-only.
#[repr(C)]
pub struct DLManagedTensor {
    pub dl_tensor: DLTensor,
    pub manager_ctx: *mut c_void,
    pub deleter: Option<unsafe extern "C" fn(*mut DLManagedTensor)>,
}

#[repr(C)]
pub struct DLPackVersion {
    pub major: u32,
    pub minor: u32,
}

/// The DLPack 1.x structure.
#[repr(C)]
pub struct DLManagedTensorVersioned {
    pub version: DLPackVersion,
    pub manager_ctx: *mut c_void,
    pub deleter: Option<unsafe extern "C" fn(*mut DLManagedTensorVersioned)>,
    pub flags: u64,
    pub dl_tensor: DLTensor,
}

/// Everything a tensor points to. `T` keeps the values alive.
struct Owner<T, M> {
    tensor: M,
    shape: [i64; 2],
    strides: [i64; 2],
    _values: T,
}

fn field(frame: &Frame, field: i32) -> MolResult<&[f64]> {
    let (values, name) = match field {
        MOL_FIELD_POSITIONS => (Some(frame.positions()), "positions"),
        MOL_FIELD_VELOCITIES => (frame.velocities(), "velocities"),
        MOL_FIELD_FORCES => (frame.forces(), "forces"),
        _ => return Err(argument("unknown frame field")),
    };
    values.ok_or_else(|| MolError::unsupported(format!("the frame has no {name}")))
}

fn shape(values: &[f64]) -> MolResult<[i64; 2]> {
    i64::try_from(values.len() / 3)
        .map(|count| [count, 3])
        .map_err(|_| MolError::invalid("particle count does not fit a tensor shape"))
}

fn describe(data: *mut f64) -> DLTensor {
    DLTensor {
        data: data.cast(),
        device: DLDevice {
            device_type: DEVICE_CPU,
            device_id: 0,
        },
        ndim: 2,
        dtype: DLDataType {
            code: TYPE_FLOAT,
            bits: 64,
            lanes: 1,
        },
        shape: std::ptr::null_mut(),
        strides: std::ptr::null_mut(),
        byte_offset: 0,
    }
}

unsafe extern "C" fn delete_view(tensor: *mut DLManagedTensorVersioned) {
    if !tensor.is_null() {
        // SAFETY: `manager_ctx` is the box leaked by `mol_frame_dlpack`, and
        // consumers call the deleter exactly once.
        drop(unsafe {
            Box::from_raw(
                (*tensor)
                    .manager_ctx
                    .cast::<Owner<Arc<Frame>, DLManagedTensorVersioned>>(),
            )
        });
    }
}

unsafe extern "C" fn delete_copy(tensor: *mut DLManagedTensor) {
    if !tensor.is_null() {
        // SAFETY: `manager_ctx` is the box leaked by `mol_frame_dlpack_copy`,
        // and consumers call the deleter exactly once.
        drop(unsafe {
            Box::from_raw(
                (*tensor)
                    .manager_ctx
                    .cast::<Owner<Vec<f64>, DLManagedTensor>>(),
            )
        });
    }
}

/// Exports a field without copying. The tensor is flagged read-only and keeps
/// the frame alive after the frame handle and reader are released.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_dlpack(
    frame: *const mol_frame,
    field_id: i32,
    out: *mut *mut DLManagedTensorVersioned,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let frame = Arc::clone(&unsafe { handle(frame, "frame") }?.frame);
        let values = field(&frame, field_id)?;
        let shape = shape(values)?;
        let data = values.as_ptr().cast_mut();
        let owner = Box::into_raw(Box::new(Owner {
            tensor: DLManagedTensorVersioned {
                version: DLPackVersion { major: 1, minor: 0 },
                manager_ctx: std::ptr::null_mut(),
                deleter: Some(delete_view),
                flags: FLAG_READ_ONLY,
                dl_tensor: describe(data),
            },
            shape,
            strides: [3, 1],
            _values: frame,
        }));
        // SAFETY: `owner` was just allocated and is not shared yet; its fields
        // stay in place until the deleter runs. `out` was checked by `clear`.
        unsafe {
            (*owner).tensor.manager_ctx = owner.cast();
            (*owner).tensor.dl_tensor.shape = (&raw mut (*owner).shape).cast();
            (*owner).tensor.dl_tensor.strides = (&raw mut (*owner).strides).cast();
            out.write(&raw mut (*owner).tensor);
        }
        Ok(())
    })
}

/// Exports an independent, writable copy in the unversioned structure that
/// older consumers expect.
#[no_mangle]
pub unsafe extern "C" fn mol_frame_dlpack_copy(
    frame: *const mol_frame,
    field_id: i32,
    out: *mut *mut DLManagedTensor,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let mut values = field(&unsafe { handle(frame, "frame") }?.frame, field_id)?.to_vec();
        let shape = shape(&values)?;
        let data = values.as_mut_ptr();
        let owner = Box::into_raw(Box::new(Owner {
            tensor: DLManagedTensor {
                dl_tensor: describe(data),
                manager_ctx: std::ptr::null_mut(),
                deleter: Some(delete_copy),
            },
            shape,
            strides: [3, 1],
            _values: values,
        }));
        // SAFETY: as in `mol_frame_dlpack`.
        unsafe {
            (*owner).tensor.manager_ctx = owner.cast();
            (*owner).tensor.dl_tensor.shape = (&raw mut (*owner).shape).cast();
            (*owner).tensor.dl_tensor.strides = (&raw mut (*owner).strides).cast();
            out.write(&raw mut (*owner).tensor);
        }
        Ok(())
    })
}
