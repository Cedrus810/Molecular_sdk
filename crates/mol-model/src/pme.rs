use mol_core::{MolError, MolResult};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub struct PmeSettings {
    /// Ewald separation parameter beta, in nm^-1.
    #[serde(default)]
    pub beta_per_nm: Option<f64>,
    #[serde(default)]
    pub nx: Option<u32>,
    #[serde(default)]
    pub ny: Option<u32>,
    #[serde(default)]
    pub nz: Option<u32>,
    /// Target reciprocal-grid spacing in nm. GROMACS can derive the grid from
    /// this value when explicit grid dimensions are absent.
    #[serde(default)]
    pub fourier_spacing_nm: Option<f64>,
    #[serde(default)]
    pub interpolation_order: Option<u32>,
}

impl PmeSettings {
    pub fn validate(&self) -> MolResult<()> {
        if self
            .beta_per_nm
            .is_some_and(|beta| !beta.is_finite() || beta <= 0.0)
        {
            return Err(MolError::invalid("PME beta must be positive and finite"));
        }
        for (name, value) in [("nx", self.nx), ("ny", self.ny), ("nz", self.nz)] {
            if let Some(value) = value {
                if value == 0 || value > i32::MAX as u32 {
                    return Err(MolError::invalid(format!(
                        "PME grid dimension {name} must be positive and fit in an OpenMM integer"
                    )));
                }
            }
        }
        if self
            .fourier_spacing_nm
            .is_some_and(|spacing| !spacing.is_finite() || spacing <= 0.0)
        {
            return Err(MolError::invalid(
                "PME Fourier spacing must be positive and finite",
            ));
        }
        if self
            .interpolation_order
            .is_some_and(|order| order == 0 || order > i32::MAX as u32)
        {
            return Err(MolError::invalid(
                "PME interpolation order must be positive and fit in an OpenMM integer",
            ));
        }
        Ok(())
    }

    /// Converts GROMACS `ewald-rtol` to beta using `erfc(beta*cutoff) = rtol`.
    pub fn beta_from_ewald_rtol(relative_tolerance: f64, cutoff_nm: f64) -> MolResult<f64> {
        validate_cutoff(cutoff_nm)?;
        if !relative_tolerance.is_finite() || relative_tolerance <= 0.0 || relative_tolerance >= 1.0
        {
            return Err(MolError::invalid(
                "GROMACS ewald-rtol must be between zero and one",
            ));
        }
        Ok(inverse_erfc(relative_tolerance) / cutoff_nm)
    }

    /// Converts beta to GROMACS `ewald-rtol` using `erfc(beta*cutoff) = rtol`.
    pub fn ewald_rtol_from_beta(beta_per_nm: f64, cutoff_nm: f64) -> MolResult<f64> {
        validate_cutoff(cutoff_nm)?;
        if !beta_per_nm.is_finite() || beta_per_nm <= 0.0 {
            return Err(MolError::invalid("PME beta must be positive and finite"));
        }
        Ok(erfc(beta_per_nm * cutoff_nm))
    }

    /// OpenMM chooses alpha from `alpha = sqrt(-log(2*tolerance))/cutoff`.
    pub fn beta_from_openmm_tolerance(error_tolerance: f64, cutoff_nm: f64) -> MolResult<f64> {
        validate_cutoff(cutoff_nm)?;
        if !error_tolerance.is_finite() || error_tolerance <= 0.0 || error_tolerance >= 0.5 {
            return Err(MolError::invalid(
                "OpenMM ewaldTolerance must be greater than zero and less than 0.5",
            ));
        }
        Ok((-(2.0 * error_tolerance).ln()).sqrt() / cutoff_nm)
    }

    /// Inverse of [`Self::beta_from_openmm_tolerance`].
    pub fn openmm_tolerance_from_beta(beta_per_nm: f64, cutoff_nm: f64) -> MolResult<f64> {
        validate_cutoff(cutoff_nm)?;
        if !beta_per_nm.is_finite() || beta_per_nm <= 0.0 {
            return Err(MolError::invalid("PME beta must be positive and finite"));
        }
        Ok(0.5 * (-(beta_per_nm * cutoff_nm).powi(2)).exp())
    }
}

fn validate_cutoff(cutoff_nm: f64) -> MolResult<()> {
    if !cutoff_nm.is_finite() || cutoff_nm <= 0.0 {
        return Err(MolError::invalid("PME cutoff must be positive and finite"));
    }
    Ok(())
}

fn inverse_erfc(probability: f64) -> f64 {
    let mut lower = 0.0;
    let mut upper = 1.0;
    while erfc(upper) > probability {
        upper *= 2.0;
    }
    for _ in 0..100 {
        let middle = lower + (upper - lower) * 0.5;
        if erfc(middle) > probability {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    lower + (upper - lower) * 0.5
}

// Cephes rational approximations, with double-precision coefficients.
fn erf(value: f64) -> f64 {
    if value.abs() > 1.0 {
        return 1.0 - erfc(value);
    }
    let square = value * value;
    value
        * polevl(
            square,
            &[
                9.604_973_739_870_516,
                90.026_019_720_384_27,
                2_232.005_345_946_843,
                7_003.325_141_128_051,
                55_592.301_301_039_49,
            ],
        )
        / p1evl(
            square,
            &[
                33.561_714_164_750_31,
                521.357_949_780_152_7,
                4_594.323_829_709_801,
                22_629.000_061_389_095,
                49_267.394_260_863_59,
            ],
        )
}

fn erfc(value: f64) -> f64 {
    if value < 1.0 {
        return 1.0 - erf(value);
    }
    let exponential = (-value * value).exp();
    if value < 8.0 {
        exponential
            * polevl(
                value,
                &[
                    2.461_969_814_735_305e-10,
                    0.564_189_564_831_068_9,
                    7.463_210_564_422_699,
                    48.637_197_098_568_14,
                    196.520_832_956_077_1,
                    526.445_194_995_477_3,
                    934.528_527_171_957_6,
                    1_027.551_886_895_157_2,
                    557.535_335_369_399_4,
                ],
            )
            / p1evl(
                value,
                &[
                    13.228_195_115_474_499,
                    86.707_214_088_598_97,
                    354.937_778_887_819_9,
                    975.708_501_743_205_5,
                    1_823.909_166_879_097_3,
                    2_246.337_608_187_109_7,
                    1_656.663_091_941_613_4,
                    557.535_340_817_727_7,
                ],
            )
    } else {
        let inverse_square = 1.0 / (value * value);
        exponential
            * polevl(
                inverse_square,
                &[
                    0.564_189_583_547_755_1,
                    1.275_366_707_599_781,
                    5.019_050_422_511_805,
                    6.160_210_979_930_536,
                    7.409_742_699_504_489_5,
                    2.978_866_653_721_002_2,
                ],
            )
            / (value
                * p1evl(
                    inverse_square,
                    &[
                        2.260_528_632_201_172_6,
                        9.396_035_249_380_015,
                        12.048_953_980_809_666,
                        17.081_445_074_756_59,
                        9.608_968_090_632_859,
                        3.369_076_451_000_815,
                    ],
                ))
    }
}

fn polevl(value: f64, coefficients: &[f64]) -> f64 {
    let mut result = 0.0;
    for coefficient in coefficients {
        result = result * value + coefficient;
    }
    result
}

fn p1evl(value: f64, coefficients: &[f64]) -> f64 {
    let Some((first, rest)) = coefficients.split_first() else {
        return value;
    };
    let mut result = value + first;
    for coefficient in rest {
        result = result * value + coefficient;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ewald_tolerance_round_trips() {
        for beta in [0.5, 1.0, 3.0, 8.0] {
            let tolerance = PmeSettings::ewald_rtol_from_beta(beta, 0.9)
                .unwrap_or_else(|error| panic!("{error}"));
            let recovered = PmeSettings::beta_from_ewald_rtol(tolerance, 0.9)
                .unwrap_or_else(|error| panic!("{error}"));
            assert!((recovered - beta).abs() < 1.0e-12);
        }
    }

    #[test]
    fn openmm_tolerance_round_trips() {
        for beta in [0.5, 1.0, 3.0, 8.0] {
            let tolerance = PmeSettings::openmm_tolerance_from_beta(beta, 0.9)
                .unwrap_or_else(|error| panic!("{error}"));
            let recovered = PmeSettings::beta_from_openmm_tolerance(tolerance, 0.9)
                .unwrap_or_else(|error| panic!("{error}"));
            assert!((recovered - beta).abs() < 1.0e-12);
        }
    }

    #[test]
    fn validates_fourier_spacing() {
        assert!(PmeSettings {
            fourier_spacing_nm: Some(0.125),
            ..PmeSettings::default()
        }
        .validate()
        .is_ok());
        for spacing in [0.0, -0.1, f64::NAN, f64::INFINITY] {
            assert!(PmeSettings {
                fourier_spacing_nm: Some(spacing),
                ..PmeSettings::default()
            }
            .validate()
            .is_err());
        }
    }

    #[test]
    fn error_functions_match_standard_values() {
        assert!((erf(0.5) - 0.520_499_877_813_046_5).abs() < 1.0e-15);
        assert!((erfc(2.7) - 0.000_134_332_739_940_524_2).abs() < 1.0e-18);
        assert!((erfc(1.0) - 0.157_299_207_050_285_13).abs() < 1.0e-15);
    }
}
