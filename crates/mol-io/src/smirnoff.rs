//! Reader for SMIRNOFF force fields (`.offxml`).

use std::path::PathBuf;

use mol_core::{MolError, MolResult};
use mol_forcefield::{
    AngleParameters, BondParameters, EnvironmentRule, LjAtomParameters, Pattern,
    SmirnoffForceField, SmirnoffSite, SmirnoffSiteKind, TorsionComponent,
};
use roxmltree::Node;

use crate::force_field_xml::{elements, parse, read_text, File};

/// OpenFF combines files whose 1-4 scales agree this closely.
const SCALE_TOLERANCE: f64 = 1.0e-5;

#[derive(Debug, Clone)]
pub struct SmirnoffReadOptions {
    /// Limit for each file.
    pub max_input_bytes: usize,
}

impl Default for SmirnoffReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct SmirnoffReader;

impl SmirnoffReader {
    /// Reads files into one force field. Rules of later files take precedence.
    pub fn read_paths(
        paths: &[PathBuf],
        options: &SmirnoffReadOptions,
    ) -> MolResult<SmirnoffForceField> {
        if paths.is_empty() {
            return Err(MolError::invalid("no force-field file was given"));
        }
        let mut loader = Loader::default();
        for path in paths {
            let text = read_text(path, options.max_input_bytes)?;
            loader.file(&File::new(path, &text, parse(path, &text, "SMIRNOFF")?))?;
        }
        loader.finish()
    }
}

#[derive(Default)]
struct Loader {
    force_field: SmirnoffForceField,
    lj_scale: Option<f64>,
    charge_scale: Option<f64>,
}

impl Loader {
    fn file(&mut self, file: &File<'_>) -> MolResult<()> {
        let root = file.document.root_element();
        let model = file.text(root, "aromaticity_model")?;
        if model != "OEAroModel_MDL" {
            return Err(file.unsupported(root, format!("aromaticity model {model}")));
        }
        for section in root.children().filter(Node::is_element) {
            match section.tag_name().name() {
                "Author" | "Date" => {}
                "Constraints" => {
                    read_rules(
                        file,
                        section,
                        "Constraint",
                        &mut self.force_field.constraints,
                        |node| {
                            node.attribute("distance")
                                .map(|_| quantity(file, node, "distance", LENGTH))
                                .transpose()
                        },
                    )?;
                }
                "Bonds" => {
                    expect(file, section, "potential", &["harmonic"])?;
                    read_rules(file, section, "Bond", &mut self.force_field.bonds, |node| {
                        Ok(BondParameters {
                            length_nm: quantity(file, node, "length", LENGTH)?,
                            force_constant_kj_per_mol_nm2: quantity(file, node, "k", BOND_K)?,
                        })
                    })?;
                }
                "Angles" => {
                    expect(file, section, "potential", &["harmonic"])?;
                    read_rules(
                        file,
                        section,
                        "Angle",
                        &mut self.force_field.angles,
                        |node| {
                            Ok(AngleParameters {
                                angle_rad: quantity(file, node, "angle", ANGLE)?,
                                force_constant_kj_per_mol_rad2: quantity(file, node, "k", ANGLE_K)?,
                            })
                        },
                    )?;
                }
                "ProperTorsions" => {
                    let divisor = default_divisor(file, section, None)?;
                    read_rules(
                        file,
                        section,
                        "Proper",
                        &mut self.force_field.propers,
                        |node| torsion(file, node, divisor),
                    )?;
                }
                "ImproperTorsions" => {
                    // Each of the three torsions about the center gets a third.
                    let divisor = default_divisor(file, section, Some(3.0))?;
                    read_rules(
                        file,
                        section,
                        "Improper",
                        &mut self.force_field.impropers,
                        |node| torsion(file, node, divisor),
                    )?;
                }
                "vdW" => self.lj(file, section)?,
                "Electrostatics" => {
                    let scale = scales(file, section)?;
                    merge_scale(file, section, &mut self.charge_scale, scale)?;
                }
                "LibraryCharges" => {
                    read_rules(
                        file,
                        section,
                        "LibraryCharge",
                        &mut self.force_field.library_charges,
                        |node| {
                            numbered(node, "charge")
                                .map(|name| quantity(file, node, &name, CHARGE))
                                .collect()
                        },
                    )?;
                }
                "VirtualSites" => {
                    if let Some(policy) = section.attribute("exclusion_policy") {
                        if policy != "parents" {
                            return Err(
                                file.unsupported(section, format!("exclusion_policy=\"{policy}\""))
                            );
                        }
                    }
                    read_rules(
                        file,
                        section,
                        "VirtualSite",
                        &mut self.force_field.sites,
                        |node| virtual_site(file, node),
                    )?;
                }
                "ToolkitAM1BCC" | "NAGLCharges" => {
                    self.force_field.charge_method = Some("AM1-BCC".to_owned());
                }
                other => {
                    return Err(file.unsupported(section, format!("the section <{other}>")));
                }
            }
        }
        Ok(())
    }

    fn lj(&mut self, file: &File<'_>, section: Node<'_, '_>) -> MolResult<()> {
        expect(file, section, "potential", &["Lennard-Jones-12-6"])?;
        expect(file, section, "combining_rules", &["Lorentz-Berthelot"])?;
        let scale = scales(file, section)?;
        merge_scale(file, section, &mut self.lj_scale, scale)?;
        if section.attribute("cutoff").is_some() {
            let cutoff = quantity(file, section, "cutoff", LENGTH)?;
            let switch = section
                .attribute("switch_width")
                .map(|_| quantity(file, section, "switch_width", LENGTH))
                .transpose()?
                .unwrap_or(0.0);
            let warning = format!(
                "the force field states a Lennard-Jones cutoff of {cutoff:.2} nm with a potential switch over the last {switch:.2} nm; run settings are not taken from it"
            );
            if !self.force_field.warnings.contains(&warning) {
                self.force_field.warnings.push(warning);
            }
        }
        read_rules(file, section, "Atom", &mut self.force_field.lj, |node| {
            lj_parameters(file, node)
        })
    }

    fn finish(mut self) -> MolResult<SmirnoffForceField> {
        let missing =
            |section| MolError::invalid(format!("the force field has no <{section}> section"));
        self.force_field.lj_scale_14 = self.lj_scale.ok_or_else(|| missing("vdW"))?;
        self.force_field.charge_scale_14 =
            self.charge_scale.ok_or_else(|| missing("Electrostatics"))?;
        Ok(self.force_field)
    }
}

fn read_rules<P>(
    file: &File<'_>,
    section: Node<'_, '_>,
    name: &'static str,
    rules: &mut Vec<EnvironmentRule<P>>,
    parameters: impl Fn(Node<'_, '_>) -> MolResult<P>,
) -> MolResult<()> {
    if let Some(other) = section
        .children()
        .find(|node| node.is_element() && node.tag_name().name() != name)
    {
        return Err(file.unsupported(other, format!("<{}>", other.tag_name().name())));
    }
    for node in elements(section, name) {
        if let Some(attribute) = node
            .attributes()
            .find(|attribute| attribute.name().contains("bondorder"))
        {
            return Err(file.unsupported(
                node,
                format!(
                    "{}: parameters that depend on fractional bond orders",
                    attribute.name()
                ),
            ));
        }
        let pattern = Pattern::parse(file.text(node, "smirks")?)
            .map_err(|error| file.unsupported(node, error))?;
        rules.push(EnvironmentRule {
            pattern,
            parameters: parameters(node)?,
            id: node.attribute("id").unwrap_or_default().to_owned(),
            source: file.source(node),
        });
    }
    Ok(())
}

fn expect(file: &File<'_>, section: Node<'_, '_>, name: &str, supported: &[&str]) -> MolResult<()> {
    let value = file.text(section, name)?;
    if supported.contains(&value) {
        Ok(())
    } else {
        Err(file.unsupported(section, format!("{name}=\"{value}\"")))
    }
}

/// `name1`, `name2`, and so on, as long as the node has them.
fn numbered<'a>(node: Node<'a, 'a>, name: &'static str) -> impl Iterator<Item = String> + 'a {
    (1..)
        .map(move |index| format!("{name}{index}"))
        .take_while(move |name| node.has_attribute(name.as_str()))
}

/// The divisor for torsions that state none. `automatic` is the meaning of
/// `auto`; without it such torsions fail.
fn default_divisor(
    file: &File<'_>,
    section: Node<'_, '_>,
    automatic: Option<f64>,
) -> MolResult<Option<f64>> {
    expect(
        file,
        section,
        "potential",
        &["k*(1+cos(periodicity*theta-phase))"],
    )?;
    match section.attribute("default_idivf") {
        None | Some("auto") => Ok(automatic),
        Some(_) => file.number(section, "default_idivf").map(Some),
    }
}

fn torsion(
    file: &File<'_>,
    node: Node<'_, '_>,
    default_divisor: Option<f64>,
) -> MolResult<Vec<TorsionComponent>> {
    let components = numbered(node, "k")
        .enumerate()
        .map(|(index, name)| {
            let index = index + 1;
            let divisor = file
                .optional_number(node, &format!("idivf{index}"))?
                .or(default_divisor)
                .ok_or_else(|| file.unsupported(node, format!("no idivf{index}")))?;
            if divisor == 0.0 {
                return Err(file.invalid(node, format!("idivf{index} is zero")));
            }
            let periodicity = format!("periodicity{index}");
            Ok(TorsionComponent {
                periodicity: file.parse_value(
                    node,
                    &periodicity,
                    file.text(node, &periodicity)?,
                )?,
                phase_rad: quantity(file, node, &format!("phase{index}"), ANGLE)?,
                force_constant_kj_per_mol: quantity(file, node, &name, ENERGY)? / divisor,
            })
        })
        .collect::<MolResult<Vec<_>>>()?;
    if components.is_empty() {
        return Err(file.invalid(node, "the torsion has no k1"));
    }
    Ok(components)
}

fn lj_parameters(file: &File<'_>, node: Node<'_, '_>) -> MolResult<LjAtomParameters> {
    let sigma_nm = match (node.attribute("sigma"), node.attribute("rmin_half")) {
        (Some(_), None) => quantity(file, node, "sigma", LENGTH)?,
        (None, Some(_)) => quantity(file, node, "rmin_half", LENGTH)? * 2.0 / 2_f64.powf(1.0 / 6.0),
        _ => {
            return Err(file.invalid(node, "needs either sigma or rmin_half, not both"));
        }
    };
    Ok(LjAtomParameters {
        sigma_nm,
        epsilon_kj_per_mol: quantity(file, node, "epsilon", ENERGY)?,
    })
}

fn virtual_site(file: &File<'_>, node: Node<'_, '_>) -> MolResult<SmirnoffSite> {
    // Files write inPlaneAngle="None" where the type has no such angle.
    let angle = |name: &str| match node.attribute(name) {
        None | Some("None") => Err(file.invalid(node, format!("<VirtualSite> needs {name}"))),
        Some(_) => quantity(file, node, name, ANGLE),
    };
    let kind = match file.text(node, "type")? {
        "BondCharge" => SmirnoffSiteKind::BondCharge,
        "MonovalentLonePair" => SmirnoffSiteKind::MonovalentLonePair {
            out_of_plane_rad: angle("outOfPlaneAngle")?,
            in_plane_rad: angle("inPlaneAngle")?,
        },
        "DivalentLonePair" => SmirnoffSiteKind::DivalentLonePair {
            out_of_plane_rad: angle("outOfPlaneAngle")?,
        },
        "TrivalentLonePair" => SmirnoffSiteKind::TrivalentLonePair,
        other => return Err(file.unsupported(node, format!("type=\"{other}\""))),
    };
    let charge_increments_e = numbered(node, "charge_increment")
        .map(|name| quantity(file, node, &name, CHARGE))
        .collect::<MolResult<Vec<_>>>()?;
    if charge_increments_e.len() != kind.parent_count() {
        return Err(file.invalid(
            node,
            format!(
                "{} charge increment(s) instead of {}",
                charge_increments_e.len(),
                kind.parent_count()
            ),
        ));
    }
    Ok(SmirnoffSite {
        name: node.attribute("name").unwrap_or("EP").to_owned(),
        kind,
        distance_nm: quantity(file, node, "distance", LENGTH)?,
        every_order: match file.text(node, "match")? {
            "all_permutations" => true,
            "once" => false,
            other => return Err(file.unsupported(node, format!("match=\"{other}\""))),
        },
        charge_increments_e,
        lj: lj_parameters(file, node)?,
    })
}

/// Checks the scales that the SDK takes for granted and returns the 1-4 scale.
fn scales(file: &File<'_>, section: Node<'_, '_>) -> MolResult<f64> {
    for (name, usual) in [("scale12", 0.0), ("scale13", 0.0), ("scale15", 1.0)] {
        if let Some(value) = file.optional_number(section, name)? {
            if value != usual {
                return Err(file.unsupported(section, format!("{name}=\"{value}\"")));
            }
        }
    }
    file.number(section, "scale14")
}

fn merge_scale(
    file: &File<'_>,
    section: Node<'_, '_>,
    known: &mut Option<f64>,
    scale: f64,
) -> MolResult<()> {
    match *known {
        Some(earlier) if (earlier - scale).abs() > SCALE_TOLERANCE => Err(file.invalid(
            section,
            format!("the 1-4 scale {scale} differs from {earlier} in an earlier file"),
        )),
        Some(_) => Ok(()),
        None => {
            *known = Some(scale);
            Ok(())
        }
    }
}

/// Exponents of length, energy, amount of substance, angle, and charge.
type Dimension = [i32; 5];

const LENGTH: Dimension = [1, 0, 0, 0, 0];
const ENERGY: Dimension = [0, 1, -1, 0, 0];
const ANGLE: Dimension = [0, 0, 0, 1, 0];
const CHARGE: Dimension = [0, 0, 0, 0, 1];
const BOND_K: Dimension = [-2, 1, -1, 0, 0];
const ANGLE_K: Dimension = [0, 1, -1, -2, 0];

/// Size in nm, kJ, mol, rad, and e.
fn unit(name: &str) -> Option<(f64, Dimension)> {
    let name = name
        .strip_suffix("s_per_mole")
        .map(|name| format!("{name}_per_mole"))
        .unwrap_or_else(|| name.strip_suffix('s').unwrap_or(name).to_owned());
    Some(match name.as_str() {
        "angstrom" => (0.1, LENGTH),
        "nanometer" => (1.0, LENGTH),
        "kilocalorie" => (4.184, [0, 1, 0, 0, 0]),
        "kilojoule" => (1.0, [0, 1, 0, 0, 0]),
        "mole" => (1.0, [0, 0, 1, 0, 0]),
        "kilocalorie_per_mole" => (4.184, ENERGY),
        "kilojoule_per_mole" => (1.0, ENERGY),
        "degree" => (std::f64::consts::PI / 180.0, ANGLE),
        "radian" => (1.0, ANGLE),
        "elementary_charge" => (1.0, CHARGE),
        _ => return None,
    })
}

fn quantity(
    file: &File<'_>,
    node: Node<'_, '_>,
    name: &str,
    expected: Dimension,
) -> MolResult<f64> {
    let text = file.text(node, name)?;
    let (value, dimension) = parse_quantity(text)
        .ok_or_else(|| file.invalid(node, format!("{name}=\"{text}\" is not a quantity")))?;
    if dimension != expected {
        return Err(file.invalid(node, format!("{name}=\"{text}\" has the wrong unit")));
    }
    if !value.is_finite() {
        return Err(file.invalid(node, format!("{name} is not finite")));
    }
    Ok(value)
}

/// Reads a product such as `430.4 * kilocalorie_per_mole ** 1 * angstrom ** -2`.
fn parse_quantity(text: &str) -> Option<(f64, Dimension)> {
    let mut value = 1.0;
    let mut dimension = [0; 5];
    // A private character for powers leaves `*` and `/` as separators.
    let text = text.replace("**", "^");
    let mut rest = text.as_str();
    let mut divide = false;
    loop {
        let end = rest.find(['*', '/']).unwrap_or(rest.len());
        let (base, power) = match rest[..end].split_once('^') {
            Some((base, power)) => (base.trim(), power.trim().parse::<i32>().ok()?),
            None => (rest[..end].trim(), 1),
        };
        let power = if divide { power.checked_neg()? } else { power };
        let (size, unit) = match base.parse::<f64>() {
            Ok(number) => (number, [0; 5]),
            Err(_) => unit(base)?,
        };
        value *= size.powi(power);
        for (total, own) in dimension.iter_mut().zip(unit) {
            *total = own.checked_mul(power)?.checked_add(*total)?;
        }
        let Some(separator) = rest[end..].chars().next() else {
            return value.is_finite().then_some((value, dimension));
        };
        divide = separator == '/';
        rest = &rest[end + 1..];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantities_convert_to_internal_units() {
        let close = |text: &str, expected: f64, dimension: Dimension| {
            let (value, found) = parse_quantity(text).unwrap();
            assert!(
                (value - expected).abs() <= 1.0e-12 * expected.abs(),
                "{text}"
            );
            assert_eq!(found, dimension, "{text}");
        };
        close(
            "430.4 * kilocalorie_per_mole ** 1 * angstrom ** -2",
            430.4 * 418.4,
            BOND_K,
        );
        close(
            "430.4 * angstrom**-2 * mole**-1 * kilocalorie",
            430.4 * 418.4,
            BOND_K,
        );
        close("2 * kilocalories/mole/radians**2", 8.368, ANGLE_K);
        close("-0.834*elementary_charge", -0.834, CHARGE);
        close("180.0 * degree ** 1", std::f64::consts::PI, ANGLE);
        close("1.5e-1 * nanometer ** 1", 0.15, LENGTH);
        for text in [
            "",
            "1.0 * furlong",
            "1.0 *",
            "1.0 * angstrom ** x",
            "angstrom ** 99999999999",
            "nanometer / angstrom ** -2147483648",
            "kilocalorie_per_mole ** 2147483647 * nanometer ** 2",
        ] {
            assert!(parse_quantity(text).is_none(), "{text}");
        }
    }
}
