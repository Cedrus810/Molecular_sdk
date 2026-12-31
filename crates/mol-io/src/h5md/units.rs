//! Unit strings of the H5MD `units` module, such as `kJ mol-1 nm-1`.

use hdf5::types::VarLenUnicode;
use mol_core::{MolError, MolResult};

use super::{checked, h5_error};

pub(super) const LENGTH: &str = "nm";
pub(super) const TIME: &str = "ps";
pub(super) const VELOCITY: &str = "nm ps-1";
pub(super) const FORCE: &str = "kJ mol-1 nm-1";

const AVOGADRO: f64 = 6.022_140_76e23;

/// Exponents of length, time, energy, and amount of substance.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Dimension {
    length: i32,
    time: i32,
    energy: i32,
    amount: i32,
}

/// A unit as `multiplier * 10^exponent` in nm, ps, kJ, and mol.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Unit {
    multiplier: f64,
    exponent: i32,
    dimension: Dimension,
}

impl Unit {
    fn factor(self) -> f64 {
        // Dividing by a positive power keeps factors such as 0.1 correctly rounded.
        if self.exponent < 0 {
            self.multiplier / 10_f64.powi(-self.exponent)
        } else {
            self.multiplier * 10_f64.powi(self.exponent)
        }
    }
}

fn base_unit(symbol: &str) -> Option<Unit> {
    let unit = |multiplier, exponent, length, time, energy, amount| Unit {
        multiplier,
        exponent,
        dimension: Dimension {
            length,
            time,
            energy,
            amount,
        },
    };
    Some(match symbol {
        "m" => unit(1.0, 9, 1, 0, 0, 0),
        "Angstrom" | "angstrom" => unit(1.0, -1, 1, 0, 0, 0),
        "s" => unit(1.0, 12, 0, 1, 0, 0),
        "J" => unit(1.0, -3, 0, 0, 1, 0),
        "cal" => unit(4.184, -3, 0, 0, 1, 0),
        "N" => unit(1.0, -12, -1, 0, 1, 0),
        "mol" => unit(1.0, 0, 0, 0, 0, 1),
        _ => return None,
    })
}

fn prefixed_unit(symbol: &str) -> Option<Unit> {
    const PREFIXES: [(&str, i32); 16] = [
        ("da", 1),
        ("E", 18),
        ("P", 15),
        ("T", 12),
        ("G", 9),
        ("M", 6),
        ("k", 3),
        ("h", 2),
        ("d", -1),
        ("c", -2),
        ("m", -3),
        ("u", -6),
        ("n", -9),
        ("p", -12),
        ("f", -15),
        ("a", -18),
    ];
    base_unit(symbol).or_else(|| {
        PREFIXES.iter().find_map(|(prefix, exponent)| {
            let mut unit = base_unit(symbol.strip_prefix(prefix)?)?;
            unit.exponent += exponent;
            Some(unit)
        })
    })
}

fn parse(text: &str) -> Option<Unit> {
    let mut product = Unit {
        multiplier: 1.0,
        exponent: 0,
        dimension: Dimension::default(),
    };
    let mut symbols = 0;
    for (index, token) in text.split_whitespace().enumerate() {
        if index == 0 {
            if let Ok(number) = token.parse::<f64>() {
                if !number.is_finite() || number <= 0.0 {
                    return None;
                }
                product.multiplier = number;
                continue;
            }
        }
        let split = token
            .find(|character: char| {
                character.is_ascii_digit() || character == '+' || character == '-'
            })
            .unwrap_or(token.len());
        let (symbol, power) = token.split_at(split);
        let power = if power.is_empty() {
            1
        } else {
            power.parse::<i32>().ok()?
        };
        if !(-9..=9).contains(&power) {
            return None;
        }
        let unit = prefixed_unit(symbol)?;
        product.multiplier *= unit.multiplier.powi(power);
        product.exponent += unit.exponent * power;
        product.dimension.length += unit.dimension.length * power;
        product.dimension.time += unit.dimension.time * power;
        product.dimension.energy += unit.dimension.energy * power;
        product.dimension.amount += unit.dimension.amount * power;
        symbols += 1;
    }
    (symbols > 0).then_some(product)
}

fn scale(text: &str, quantity: &str, expected: Dimension) -> MolResult<f64> {
    parse(text)
        .filter(|unit| unit.dimension == expected)
        .map(Unit::factor)
        .ok_or_else(|| MolError::unsupported(format!("unsupported H5MD {quantity} unit: {text}")))
}

pub(super) fn length_scale(unit: &str) -> MolResult<f64> {
    let expected = Dimension {
        length: 1,
        ..Dimension::default()
    };
    scale(unit, "length", expected)
}

pub(super) fn time_scale(unit: &str) -> MolResult<f64> {
    let expected = Dimension {
        time: 1,
        ..Dimension::default()
    };
    scale(unit, "time", expected)
}

pub(super) fn velocity_scale(unit: &str) -> MolResult<f64> {
    let expected = Dimension {
        length: 1,
        time: -1,
        ..Dimension::default()
    };
    scale(unit, "velocity", expected)
}

/// Accepts forces per mole and, multiplied by Avogadro's number, per particle.
pub(super) fn force_scale(unit: &str) -> MolResult<f64> {
    let per_particle = Dimension {
        length: -1,
        energy: 1,
        ..Dimension::default()
    };
    if let Some(parsed) = parse(unit).filter(|parsed| parsed.dimension == per_particle) {
        return Ok(parsed.factor() * AVOGADRO);
    }
    let per_mole = Dimension {
        amount: -1,
        ..per_particle
    };
    scale(unit, "force", per_mole)
}

pub(super) fn read_unit(object: &hdf5::Location, path: &str) -> MolResult<String> {
    let attribute = object.attr("unit").map_err(|error| h5_error(error, path))?;
    let value: VarLenUnicode = attribute
        .read_scalar()
        .map_err(|error| h5_error(error, path))?;
    checked(&value, path)
}

/// MDAnalysis compares units with text and so needs variable-length strings.
pub(super) fn write_unit(object: &hdf5::Location, unit: &str) -> MolResult<()> {
    let value: VarLenUnicode = unit
        .parse()
        .map_err(|_| MolError::invalid(format!("invalid H5MD unit {unit:?}")))?;
    object
        .new_attr::<VarLenUnicode>()
        .create("unit")
        .and_then(|attribute| attribute.write_scalar(&value))
        .map_err(|error| h5_error(error, "unit"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scales_known_units_exactly() {
        for (unit, expected) in [
            ("nm", 1.0),
            ("um", 1.0e3),
            ("mm", 1.0e6),
            ("m", 1.0e9),
            ("pm", 1.0e-3),
            ("angstrom", 0.1),
            ("Angstrom", 0.1),
            ("0.5 nm", 0.5),
        ] {
            assert_eq!(length_scale(unit).unwrap(), expected, "{unit}");
        }
        for (unit, expected) in [("fs", 1.0e-3), ("ps", 1.0), ("ns", 1.0e3), ("s", 1.0e12)] {
            assert_eq!(time_scale(unit).unwrap(), expected, "{unit}");
        }
        for (unit, expected) in [
            ("nm ps-1", 1.0),
            ("Angstrom ps-1", 0.1),
            ("Angstrom fs-1", 100.0),
            ("m s-1", 1.0e-3),
            ("ps-1 nm+1", 1.0),
        ] {
            assert_eq!(velocity_scale(unit).unwrap(), expected, "{unit}");
        }
        for (unit, expected) in [
            ("kJ mol-1 nm-1", 1.0),
            ("kJ mol-1 Angstrom-1", 10.0),
            ("kcal mol-1 Angstrom-1", 41.84),
            // 1 pN = 0.602214076 kJ/(mol nm)
            ("pN", 0.602_214_076),
            ("J m-1", 6.022_140_76e11),
        ] {
            let actual = force_scale(unit).unwrap();
            assert!((actual / expected - 1.0).abs() < 1.0e-14, "{unit} {actual}");
        }
    }

    #[test]
    fn rejects_unknown_and_mismatched_units() {
        for unit in ["", "furlong", "ps", "nm2", "nm-1", "2", "nm-", "0 nm"] {
            assert!(length_scale(unit).is_err(), "{unit}");
        }
        assert!(time_scale("min").is_err());
        assert!(velocity_scale("nm").is_err());
        assert!(force_scale("kJ mol-1").is_err());
    }
}
