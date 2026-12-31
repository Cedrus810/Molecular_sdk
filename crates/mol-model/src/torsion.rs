//! Ryckaert-Bellemans torsions and their Fourier form.

/// One cosine of a Fourier series, with the energy `k (1 + cos(n phi - phase))`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeriodicComponent {
    pub periodicity: u32,
    /// Zero or pi.
    pub phase_rad: f64,
    /// Negative when the constant part of the energy asks for it.
    pub force_constant_kj_per_mol: f64,
}

/// Energy and its derivative with respect to `phi`, which is zero for cis:
/// `sum C_n cos(phi - pi)^n`.
pub(crate) fn ryckaert_bellemans(coefficients: &[f64; 6], phi: f64) -> (f64, f64) {
    let x = -phi.cos();
    let mut energy = 0.0;
    let mut slope = 0.0;
    for coefficient in coefficients.iter().rev() {
        slope = slope * x + energy;
        energy = energy * x + coefficient;
    }
    (energy, slope * phi.sin())
}

/// The same torsion as a sum of periodic terms, for formats that have no
/// Ryckaert-Bellemans function.
///
/// The second value is what the sum is short of the original energy. It does not
/// depend on the angle, so forces are equal.
pub fn ryckaert_bellemans_as_periodic(coefficients: &[f64; 6]) -> (Vec<PeriodicComponent>, f64) {
    let [c0, c1, c2, c3, c4, c5] = *coefficients;
    let constant = c0 + c2 / 2.0 + 3.0 * c4 / 8.0;
    let amplitudes = [
        -(c1 + 3.0 * c3 / 4.0 + 5.0 * c5 / 8.0),
        (c2 + c4) / 2.0,
        -(c3 / 4.0 + 5.0 * c5 / 16.0),
        c4 / 8.0,
        -c5 / 16.0,
    ];
    let used = (0..amplitudes.len())
        .filter(|index| amplitudes[*index] != 0.0)
        .collect::<Vec<_>>();
    // Either sign of k gives the right cosine; together they set the constant.
    let short = |choice: usize| {
        let sum = used
            .iter()
            .enumerate()
            .map(|(bit, index)| {
                if choice >> bit & 1 == 0 {
                    amplitudes[*index]
                } else {
                    -amplitudes[*index]
                }
            })
            .sum::<f64>();
        constant - sum
    };
    let best = (0..1_usize << used.len())
        .min_by(|left, right| short(*left).abs().total_cmp(&short(*right).abs()))
        .unwrap_or(0);
    let components = used
        .iter()
        .enumerate()
        .map(|(bit, index)| {
            let shifted = best >> bit & 1 == 1;
            PeriodicComponent {
                periodicity: *index as u32 + 1,
                phase_rad: if shifted { std::f64::consts::PI } else { 0.0 },
                force_constant_kj_per_mol: if shifted {
                    -amplitudes[*index]
                } else {
                    amplitudes[*index]
                },
            }
        })
        .collect();
    (components, short(best))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_fourier_form_has_the_same_energy_and_slope() {
        for coefficients in [
            [9.28, 12.16, -13.12, -3.06, 26.24, -31.5],
            [0.83680, 2.51040, 0.0, -3.34720, 0.0, 0.0],
            [30.28798, -4.81160, -25.47638, 0.0, 0.0, 0.0],
            [0.0; 6],
        ] {
            let (components, short) = ryckaert_bellemans_as_periodic(&coefficients);
            for step in -12..12 {
                let phi = f64::from(step) * 0.27;
                let (energy, slope) = ryckaert_bellemans(&coefficients, phi);
                let mut sum = [short, 0.0];
                for component in &components {
                    let n = f64::from(component.periodicity);
                    let k = component.force_constant_kj_per_mol;
                    let argument = n * phi - component.phase_rad;
                    sum[0] += k * (1.0 + argument.cos());
                    sum[1] -= k * n * argument.sin();
                }
                assert!((sum[0] - energy).abs() < 1.0e-12, "{coefficients:?}");
                assert!((sum[1] - slope).abs() < 1.0e-12, "{coefficients:?}");
            }
        }
    }

    #[test]
    fn a_torsion_made_from_fourier_terms_keeps_its_constant() {
        // OPLS butane: V1, V2, and V3 only.
        let (components, short) =
            ryckaert_bellemans_as_periodic(&[2.92880, -1.46440, 0.20920, -1.67360, 0.0, 0.0]);
        assert_eq!(components.len(), 3);
        assert!(short.abs() < 1.0e-12, "{short}");
    }
}
