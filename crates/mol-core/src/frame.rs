//! Trajectory frame buffers with explicit missing-field semantics.

use serde::{Deserialize, Serialize};

use crate::{Cell, MolError, MolResult, Time};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Frame {
    positions: Vec<f64>,
    velocities: Option<Vec<f64>>,
    forces: Option<Vec<f64>>,
    step: Option<i64>,
    time: Option<Time>,
    cell: Option<Cell>,
}

impl Frame {
    pub fn new(positions: Vec<f64>) -> MolResult<Self> {
        let frame = Self {
            positions,
            velocities: None,
            forces: None,
            step: None,
            time: None,
            cell: None,
        };
        frame.validate()?;
        Ok(frame)
    }

    pub fn empty() -> Self {
        Self {
            positions: Vec::new(),
            velocities: None,
            forces: None,
            step: None,
            time: None,
            cell: None,
        }
    }

    pub fn with_particle_count(particle_count: usize) -> MolResult<Self> {
        let value_count = particle_count
            .checked_mul(3)
            .ok_or_else(|| MolError::invalid("particle count overflows coordinate array"))?;
        Self::new(vec![0.0; value_count])
    }

    pub fn particle_count(&self) -> usize {
        self.positions.len() / 3
    }

    pub fn positions(&self) -> &[f64] {
        &self.positions
    }

    pub fn velocities(&self) -> Option<&[f64]> {
        self.velocities.as_deref()
    }

    pub fn forces(&self) -> Option<&[f64]> {
        self.forces.as_deref()
    }

    pub fn step(&self) -> Option<i64> {
        self.step
    }

    pub fn time(&self) -> Option<Time> {
        self.time
    }

    pub fn cell(&self) -> Option<&Cell> {
        self.cell.as_ref()
    }

    pub fn set_positions(&mut self, positions: Vec<f64>) -> MolResult<()> {
        if !positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "position array length must be a multiple of three",
            ));
        }
        if positions.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("positions must all be finite"));
        }
        self.positions = positions;
        self.ensure_optional_lengths()
    }

    /// Copies coordinates into the existing allocation when possible.
    pub fn set_positions_from_slice(&mut self, positions: &[f64]) -> MolResult<()> {
        if !positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "position array length must be a multiple of three",
            ));
        }
        if positions.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("positions must all be finite"));
        }
        self.positions.clear();
        self.positions.extend_from_slice(positions);
        self.ensure_optional_lengths()
    }

    pub fn set_velocities(&mut self, velocities: Option<Vec<f64>>) -> MolResult<()> {
        if let Some(values) = &velocities {
            self.validate_optional_array("velocities", values)?;
        }
        self.velocities = velocities;
        Ok(())
    }

    pub fn set_forces(&mut self, forces: Option<Vec<f64>>) -> MolResult<()> {
        if let Some(values) = &forces {
            self.validate_optional_array("forces", values)?;
        }
        self.forces = forces;
        Ok(())
    }

    pub fn set_step(&mut self, step: Option<i64>) {
        self.step = step;
    }

    pub fn set_time(&mut self, time: Option<Time>) -> MolResult<()> {
        if let Some(value) = time {
            Time::from_ps(value.as_ps())?;
        }
        self.time = time;
        Ok(())
    }

    pub fn set_cell(&mut self, cell: Option<Cell>) -> MolResult<()> {
        if let Some(value) = &cell {
            value.validate()?;
        }
        self.cell = cell;
        Ok(())
    }

    /// Clears fields that are not guaranteed to be present in the next frame.
    pub fn clear_optional_fields(&mut self) {
        self.velocities = None;
        self.forces = None;
        self.step = None;
        self.time = None;
        self.cell = None;
    }

    /// Reuses the coordinate allocation for a fixed particle count.
    pub fn reset_for_particle_count(&mut self, particle_count: usize) -> MolResult<()> {
        let value_count = particle_count
            .checked_mul(3)
            .ok_or_else(|| MolError::invalid("particle count overflows coordinate array"))?;
        self.positions.resize(value_count, 0.0);
        self.clear_optional_fields();
        Ok(())
    }

    pub fn validate(&self) -> MolResult<()> {
        if !self.positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "position array length must be a multiple of three",
            ));
        }
        if self.positions.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("positions must all be finite"));
        }
        if let Some(values) = &self.velocities {
            self.validate_optional_array("velocities", values)?;
        }
        if let Some(values) = &self.forces {
            self.validate_optional_array("forces", values)?;
        }
        if let Some(cell) = &self.cell {
            cell.validate()?;
        }
        if let Some(time) = self.time {
            Time::from_ps(time.as_ps())?;
        }
        Ok(())
    }

    fn validate_optional_array(&self, field: &str, values: &[f64]) -> MolResult<()> {
        if values.len() != self.positions.len() {
            return Err(MolError::invalid(format!(
                "{field} length {} does not match position length {}",
                values.len(),
                self.positions.len()
            )));
        }
        if values.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid(format!("{field} must all be finite")));
        }
        Ok(())
    }

    fn ensure_optional_lengths(&self) -> MolResult<()> {
        if let Some(values) = &self.velocities {
            self.validate_optional_array("velocities", values)?;
        }
        if let Some(values) = &self.forces {
            self.validate_optional_array("forces", values)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cell, Periodicity};

    #[test]
    fn supports_empty_single_and_missing_fields() {
        assert_eq!(Frame::empty().particle_count(), 0);
        let mut frame = Frame::with_particle_count(1).unwrap();
        assert_eq!(frame.positions(), &[0.0, 0.0, 0.0]);
        assert_eq!(frame.time(), None);
        frame.set_step(Some(0));
        assert_eq!(frame.step(), Some(0));
        frame.set_step(None);
        assert_eq!(frame.step(), None);
    }

    #[test]
    fn rejects_bad_lengths_non_finite_values_and_overflow() {
        assert!(Frame::new(vec![0.0, 1.0]).is_err());
        assert!(Frame::new(vec![0.0, f64::NAN, 0.0]).is_err());
        assert!(Frame::with_particle_count(usize::MAX).is_err());
        let mut frame = Frame::with_particle_count(1).unwrap();
        assert!(frame.set_velocities(Some(vec![0.0; 3])).is_ok());
        assert!(frame.set_positions(vec![0.0; 6]).is_err());
    }

    #[test]
    fn resets_optional_fields_between_frames() {
        let mut frame = Frame::with_particle_count(1).unwrap();
        frame.set_velocities(Some(vec![1.0; 3])).unwrap();
        frame.set_step(Some(10));
        frame.set_time(Some(Time::from_ps(1.0).unwrap())).unwrap();
        frame
            .set_cell(Some(
                Cell::orthogonal([1.0; 3], [Periodicity::Periodic; 3]).unwrap(),
            ))
            .unwrap();
        frame.clear_optional_fields();
        assert!(frame.velocities().is_none());
        assert!(frame.step().is_none());
        assert!(frame.time().is_none());
        assert!(frame.cell().is_none());
    }
}
