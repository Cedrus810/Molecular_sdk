//! Periodic bicubic-spline CMAP torsion grids.
//!
//! Grids are stored in canonical `(phi, psi)` row-major order starting at
//! `(-pi, -pi)` with uniform spacing `2*pi / size`, in kJ/mol:
//! `energies_kj_per_mol[i_phi * size + i_psi]`.

use std::f64::consts::{PI, TAU};

use mol_core::{MolError, MolResult};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmapGrid {
    /// Grid resolution `N` for an `N x N` periodic torsion map (`N >= 4`).
    pub size: usize,
    /// Energy values in kJ/mol, row-major in `(phi, psi)` starting at `(-pi, -pi)`.
    pub energies_kj_per_mol: Vec<f64>,
}

impl CmapGrid {
    pub fn new(size: usize, energies_kj_per_mol: Vec<f64>) -> MolResult<Self> {
        let grid = Self {
            size,
            energies_kj_per_mol,
        };
        grid.validate()?;
        Ok(grid)
    }

    pub fn validate(&self) -> MolResult<()> {
        if self.size < 4 {
            return Err(MolError::invalid("CMAP grid resolution must be at least 4"));
        }
        let expected = self
            .size
            .checked_mul(self.size)
            .ok_or_else(|| MolError::invalid("CMAP grid size overflows usize"))?;
        if self.energies_kj_per_mol.len() != expected {
            return Err(MolError::invalid(format!(
                "CMAP grid expects {expected} energy values for resolution {}, found {}",
                self.size,
                self.energies_kj_per_mol.len()
            )));
        }
        if self
            .energies_kj_per_mol
            .iter()
            .any(|value| !value.is_finite())
        {
            return Err(MolError::invalid("CMAP grid energies must be finite"));
        }
        Ok(())
    }

    /// Evaluates `(energy_kj_per_mol, dE_dphi_kj_per_mol_rad, dE_dpsi_kj_per_mol_rad)`
    /// at `(phi_rad, psi_rad)` using a periodic bicubic spline matching AMBER,
    /// GROMACS, and OpenMM.
    pub fn evaluate(&self, phi_rad: f64, psi_rad: f64) -> MolResult<(f64, f64, f64)> {
        self.validate()?;
        if !phi_rad.is_finite() || !psi_rad.is_finite() {
            return Err(MolError::invalid("CMAP dihedral angles must be finite"));
        }
        let n = self.size;
        let h = TAU / (n as f64);

        // Compute periodic cubic-spline derivatives in grid-index coordinates (u, v):
        // eu[i, j] = dE/du, ev[i, j] = dE/dv, euv[i, j] = d^2E/(du dv).
        let mut eu = vec![0.0; n * n];
        let mut ev = vec![0.0; n * n];
        let mut euv = vec![0.0; n * n];

        let mut slice = vec![0.0; n];
        for j in 0..n {
            for i in 0..n {
                slice[i] = self.energies_kj_per_mol[i * n + j];
            }
            let deriv = periodic_cubic_derivatives(&slice);
            for i in 0..n {
                eu[i * n + j] = deriv[i];
            }
        }
        for i in 0..n {
            let row = &self.energies_kj_per_mol[i * n..(i + 1) * n];
            let deriv = periodic_cubic_derivatives(row);
            ev[i * n..(i + 1) * n].copy_from_slice(&deriv);
        }
        for j in 0..n {
            for i in 0..n {
                slice[i] = ev[i * n + j];
            }
            let deriv = periodic_cubic_derivatives(&slice);
            for i in 0..n {
                euv[i * n + j] = deriv[i];
            }
        }

        let wrap = |angle: f64| {
            let shifted = (angle + PI).rem_euclid(TAU);
            let scaled = shifted / h;
            let idx = (scaled.floor() as usize) % n;
            let frac = scaled - scaled.floor();
            (idx, frac)
        };
        let (i0, t) = wrap(phi_rad);
        let (j0, s) = wrap(psi_rad);
        let i1 = (i0 + 1) % n;
        let j1 = (j0 + 1) % n;

        let idx = |i: usize, j: usize| i * n + j;
        let e = &self.energies_kj_per_mol;
        let m = [
            [
                e[idx(i0, j0)],
                e[idx(i0, j1)],
                ev[idx(i0, j0)],
                ev[idx(i0, j1)],
            ],
            [
                e[idx(i1, j0)],
                e[idx(i1, j1)],
                ev[idx(i1, j0)],
                ev[idx(i1, j1)],
            ],
            [
                eu[idx(i0, j0)],
                eu[idx(i0, j1)],
                euv[idx(i0, j0)],
                euv[idx(i0, j1)],
            ],
            [
                eu[idx(i1, j0)],
                eu[idx(i1, j1)],
                euv[idx(i1, j0)],
                euv[idx(i1, j1)],
            ],
        ];

        let ht = hermite(t);
        let dht = hermite_deriv(t);
        let hs = hermite(s);
        let dhs = hermite_deriv(s);

        let mut m_hs = [0.0; 4];
        let mut m_dhs = [0.0; 4];
        for r in 0..4 {
            for c in 0..4 {
                m_hs[r] += m[r][c] * hs[c];
                m_dhs[r] += m[r][c] * dhs[c];
            }
        }
        let mut energy = 0.0;
        let mut de_dt = 0.0;
        let mut de_ds = 0.0;
        for r in 0..4 {
            energy += ht[r] * m_hs[r];
            de_dt += dht[r] * m_hs[r];
            de_ds += ht[r] * m_dhs[r];
        }
        Ok((energy, de_dt / h, de_ds / h))
    }

    /// Converts to OpenMM `CMAPTorsionForce` flat layout: origin `(0, 0)`,
    /// `psi` outer, `phi` inner. Requires an even grid resolution.
    pub fn to_openmm_layout(&self) -> MolResult<Vec<f64>> {
        self.validate()?;
        if !self.size.is_multiple_of(2) {
            return Err(MolError::unsupported(
                "OpenMM CMAP grids require an even resolution for half-period origin shift",
            ));
        }
        let n = self.size;
        let half = n / 2;
        let mut out = vec![0.0; n * n];
        for j_psi in 0..n {
            for j_phi in 0..n {
                let i_phi = (j_phi + half) % n;
                let i_psi = (j_psi + half) % n;
                out[j_psi * n + j_phi] = self.energies_kj_per_mol[i_phi * n + i_psi];
            }
        }
        Ok(out)
    }

    /// Converts from OpenMM `CMAPTorsionForce` flat layout: origin `(0, 0)`,
    /// `psi` outer, `phi` inner. Requires an even grid resolution.
    pub fn from_openmm_layout(size: usize, openmm_values_kj_per_mol: &[f64]) -> MolResult<Self> {
        if size < 4 {
            return Err(MolError::invalid("CMAP grid resolution must be at least 4"));
        }
        if !size.is_multiple_of(2) {
            return Err(MolError::unsupported(
                "OpenMM CMAP grids require an even resolution for half-period origin shift",
            ));
        }
        let expected = size
            .checked_mul(size)
            .ok_or_else(|| MolError::invalid("CMAP grid size overflows usize"))?;
        if openmm_values_kj_per_mol.len() != expected {
            return Err(MolError::invalid(format!(
                "OpenMM CMAP grid expects {expected} values for resolution {size}, found {}",
                openmm_values_kj_per_mol.len()
            )));
        }
        let half = size / 2;
        let mut energies = vec![0.0; expected];
        for j_psi in 0..size {
            for j_phi in 0..size {
                let i_phi = (j_phi + half) % size;
                let i_psi = (j_psi + half) % size;
                energies[i_phi * size + i_psi] = openmm_values_kj_per_mol[j_psi * size + j_phi];
            }
        }
        Self::new(size, energies)
    }
}

fn hermite(t: f64) -> [f64; 4] {
    let t2 = t * t;
    let t3 = t2 * t;
    [
        2.0 * t3 - 3.0 * t2 + 1.0,
        -2.0 * t3 + 3.0 * t2,
        t3 - 2.0 * t2 + t,
        t3 - t2,
    ]
}

fn hermite_deriv(t: f64) -> [f64; 4] {
    let t2 = t * t;
    [
        6.0 * t2 - 6.0 * t,
        -6.0 * t2 + 6.0 * t,
        3.0 * t2 - 4.0 * t + 1.0,
        3.0 * t2 - 2.0 * t,
    ]
}

/// Solves the cyclic tridiagonal system `d[k-1] + 4 d[k] + d[k+1] = 3 (y[k+1] - y[k-1])`
/// for periodic cubic-spline first derivatives in grid-index coordinates.
fn periodic_cubic_derivatives(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    let mut rhs = vec![0.0; n];
    for (k, value) in rhs.iter_mut().enumerate() {
        let prev = (k + n - 1) % n;
        let next = (k + 1) % n;
        *value = 3.0 * (y[next] - y[prev]);
    }
    // Sherman-Morrison decomposition: A = B + u v^T where
    // B has diag [3, 4, ..., 4, 3] and off-diagonals 1,
    // u = [1, 0, ..., 0, 1]^T, v = [1, 0, ..., 0, 1]^T.
    let mut diag = vec![4.0; n];
    diag[0] = 3.0;
    diag[n - 1] = 3.0;
    let mut u = vec![0.0; n];
    u[0] = 1.0;
    u[n - 1] = 1.0;

    let z = solve_tridiagonal(&diag, &rhs);
    let q = solve_tridiagonal(&diag, &u);
    let factor = (z[0] + z[n - 1]) / (1.0 + q[0] + q[n - 1]);
    (0..n).map(|k| z[k] - factor * q[k]).collect()
}

fn solve_tridiagonal(diag: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = diag.len();
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    c[0] = 1.0 / diag[0];
    d[0] = rhs[0] / diag[0];
    for i in 1..n {
        let denom = diag[i] - c[i - 1];
        c[i] = if i + 1 < n { 1.0 / denom } else { 0.0 };
        d[i] = (rhs[i] - d[i - 1]) / denom;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = d[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = d[i] - c[i] * x[i + 1];
    }
    x
}
