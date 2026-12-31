//! Superposition and minimum images of coordinate arrays.

use molecular_sdk::{superpose, MinimumImage};

use crate::error::{argument, guard};
use crate::frame::cell_argument;
use crate::{array, vector_length};

#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_superposition {
    /// Row-major; applied as `rotation * x + translation`.
    pub rotation: [f64; 9],
    pub translation_nm: [f64; 3],
    pub rmsd_nm: f64,
    /// False when the coordinates do not determine a single best rotation.
    pub unique: bool,
}

/// Fits `mobile` onto `reference`. Null weights count every atom equally.
#[no_mangle]
pub unsafe extern "C" fn mol_superpose(
    particle_count: usize,
    mobile: *const f64,
    reference: *const f64,
    weights: *const f64,
    out: *mut mol_superposition,
) -> i32 {
    guard(|| {
        if out.is_null() {
            return Err(argument("output pointer must not be null"));
        }
        let length = vector_length(particle_count)?;
        // SAFETY: the header requires three values per particle.
        let mobile = unsafe { array(mobile, length, "mobile") }?;
        // SAFETY: the header requires three values per particle.
        let reference = unsafe { array(reference, length, "reference") }?;
        let weights = if weights.is_null() {
            None
        } else {
            // SAFETY: the header requires one value per particle.
            Some(unsafe { array(weights, particle_count, "weights") }?)
        };
        let fit = superpose(mobile, reference, weights)?;
        let [a, b, c] = fit.transform.rotation;
        // SAFETY: non-null and writable according to the header.
        unsafe {
            out.write(mol_superposition {
                rotation: [a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]],
                translation_nm: fit.transform.translation,
                rmsd_nm: fit.rmsd_nm,
                unique: fit.is_unique(),
            });
        }
        Ok(())
    })
}

/// Shortest periodic image of each displacement. `result` may be the input
/// array and is written only on success.
#[no_mangle]
pub unsafe extern "C" fn mol_minimum_image(
    count: usize,
    displacements: *const f64,
    vectors_nm: *const [f64; 9],
    periodic: *const [i32; 3],
    result: *mut f64,
) -> i32 {
    guard(|| {
        let length = vector_length(count)?;
        // SAFETY: the header requires nine readable values.
        let vectors = unsafe { vectors_nm.as_ref() }
            .ok_or_else(|| argument("vectors_nm must not be null"))?;
        // SAFETY: the header requires null or three readable values.
        let image = MinimumImage::new(&unsafe { cell_argument(vectors, periodic) }?)?;
        // SAFETY: the header requires three values per displacement.
        let displacements = unsafe { array(displacements, length, "displacements") }?;
        if length == 0 {
            return Ok(());
        }
        if result.is_null() {
            return Err(argument("result must not be null"));
        }
        let mut images = Vec::with_capacity(length);
        for displacement in displacements.as_chunks::<3>().0 {
            images.extend(image.apply(*displacement)?);
        }
        // SAFETY: non-null and writable for `length` values according to the
        // header; `images` is a separate allocation.
        unsafe { std::ptr::copy_nonoverlapping(images.as_ptr(), result, length) };
        Ok(())
    })
}
