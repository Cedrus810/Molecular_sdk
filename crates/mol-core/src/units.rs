//! Unit-aware scalar values using the SDK's internal units.

use serde::{Deserialize, Serialize};

use crate::MolError;

macro_rules! quantity {
    ($name:ident, $unit:literal, $from_base:ident, $as_base:ident) => {
        #[doc = concat!("A quantity stored in ", $unit, ".")]
        #[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
        pub struct $name(pub f64);

        impl $name {
            pub const fn new(value: f64) -> Self {
                Self(value)
            }

            pub fn $from_base(value: f64) -> crate::MolResult<Self> {
                if !value.is_finite() {
                    return Err(MolError::invalid(concat!(
                        stringify!($name),
                        " must be finite"
                    )));
                }
                Ok(Self(value))
            }

            pub const fn $as_base(self) -> f64 {
                self.0
            }
        }
    };
}

quantity!(Length, "nm", from_nm, as_nm);
quantity!(Time, "ps", from_ps, as_ps);
quantity!(Energy, "kJ/mol", from_kj_per_mol, as_kj_per_mol);
quantity!(Angle, "rad", from_rad, as_rad);
quantity!(Mass, "Da", from_da, as_da);
quantity!(
    Charge,
    "elementary charges",
    from_elementary_charge,
    as_elementary_charge
);
quantity!(Velocity, "nm/ps", from_nm_per_ps, as_nm_per_ps);
quantity!(Force, "kJ/(mol nm)", from_kj_per_mol_nm, as_kj_per_mol_nm);

impl Length {
    pub fn from_angstrom(value: f64) -> crate::MolResult<Self> {
        Self::from_nm(value / 10.0)
    }

    pub fn to_angstrom(self) -> f64 {
        self.0 * 10.0
    }
}

impl Angle {
    pub fn from_degrees(value: f64) -> crate::MolResult<Self> {
        Self::from_rad(value.to_radians())
    }

    pub fn to_degrees(self) -> f64 {
        self.0.to_degrees()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_known_physical_values() {
        assert!((Length::from_angstrom(10.0).unwrap().as_nm() - 1.0).abs() < 1e-15);
        assert!((Angle::from_degrees(180.0).unwrap().to_degrees() - 180.0).abs() < 1e-12);
        assert_eq!(Time::from_ps(0.5).unwrap().as_ps(), 0.5);
        assert_eq!(Energy::from_kj_per_mol(2.0).unwrap().as_kj_per_mol(), 2.0);
    }

    #[test]
    fn rejects_non_finite_values() {
        assert!(Length::from_nm(f64::NAN).is_err());
        assert!(Mass::from_da(f64::INFINITY).is_err());
    }
}
