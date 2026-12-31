//! Reader for OpenMM `ForceField` XML files.

use std::path::{Path, PathBuf};

use mol_core::{MolError, MolResult};
use mol_forcefield::{
    AngleParameters, AtomType, BondParameters, CmapParameters, ForceField, HarmonicImproper,
    ImproperOrder, LjTable, NbfixParameters, NonbondedParameters, Patch, PatchAtom,
    PeriodicImproper, PeriodicTorsion, ResidueTemplate, Rule, TemplateAtom, TemplateSite,
    TorsionComponent, TypeSelector, UreyBradleyParameters,
};
use mol_model::{CmapGrid, VirtualSiteGeometry};
use roxmltree::Node;

use crate::force_field_xml::{elements, parse, read_text, File};

/// OpenMM accepts 1-4 scales from several files when they agree this closely.
const SCALE_TOLERANCE: f64 = 1.0e-5;

const ROOT: &str = "ForceField";

#[derive(Debug, Clone)]
pub struct OpenMMForceFieldReadOptions {
    /// Limit for each file.
    pub max_input_bytes: usize,
}

impl Default for OpenMMForceFieldReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct OpenMMForceFieldReader;

impl OpenMMForceFieldReader {
    /// Reads force-field files into one library. Files named by `<Include>` are
    /// looked up next to the file that includes them.
    pub fn read_paths(
        paths: &[PathBuf],
        options: OpenMMForceFieldReadOptions,
    ) -> MolResult<ForceField> {
        let mut paths = paths.to_vec();
        if paths.is_empty() {
            return Err(MolError::invalid("no force-field file was given"));
        }
        let mut texts = Vec::new();
        while let Some(path) = paths.get(texts.len()).cloned() {
            let text = read_text(&path, options.max_input_bytes)?;
            for include in includes(&path, &text)? {
                if !paths.contains(&include) {
                    paths.push(include);
                }
            }
            texts.push(text);
        }
        let documents = paths
            .iter()
            .zip(&texts)
            .map(|(path, text)| {
                parse(path, text, ROOT).map(|document| File::new(path, text, document))
            })
            .collect::<MolResult<Vec<_>>>()?;

        let mut loader = Loader::default();
        for file in &documents {
            loader.check_sections(file)?;
        }
        // Types come first in every file, then templates, patches, and forces,
        // so that files can refer to each other.
        for file in &documents {
            loader.atom_types(file)?;
        }
        for file in &documents {
            loader.residues(file)?;
        }
        for file in &documents {
            loader.patches(file)?;
        }
        for file in &documents {
            loader.forces(file)?;
        }
        loader.finish()
    }
}

fn includes(path: &Path, text: &str) -> MolResult<Vec<PathBuf>> {
    let document = parse(path, text, ROOT)?;
    let directory = path.parent().unwrap_or_else(|| Path::new(""));
    elements(document.root_element(), "Include")
        .map(|node| {
            node.attribute("file")
                .map(|file| directory.join(file))
                .ok_or_else(|| {
                    MolError::invalid(format!(
                        "{}: <Include> has no file attribute",
                        path.display()
                    ))
                })
        })
        .collect()
}

impl File<'_> {
    fn index(&self, node: Node<'_, '_>, name: &str) -> MolResult<usize> {
        self.parse_value(node, name, self.text(node, name)?)
    }

    fn selector(&self, node: Node<'_, '_>, suffix: &str) -> MolResult<TypeSelector> {
        let by_class = node.attribute(format!("class{suffix}").as_str());
        let by_type = node.attribute(format!("type{suffix}").as_str());
        match (by_type, by_class) {
            (Some(_), Some(_)) => Err(self.invalid(
                node,
                format!("both type{suffix} and class{suffix} are given"),
            )),
            (Some(""), None) | (None, Some("")) => Ok(TypeSelector::Any),
            (Some(name), None) => Ok(TypeSelector::Type(name.to_owned())),
            (None, Some(name)) => Ok(TypeSelector::Class(name.to_owned())),
            (None, None) => Err(self.invalid(
                node,
                format!("neither type{suffix} nor class{suffix} is given"),
            )),
        }
    }

    fn rule<const N: usize, P>(&self, node: Node<'_, '_>, parameters: P) -> MolResult<Rule<N, P>> {
        let mut selectors = std::array::from_fn(|_| TypeSelector::Any);
        for (index, selector) in selectors.iter_mut().enumerate() {
            let suffix = if N == 1 {
                String::new()
            } else {
                (index + 1).to_string()
            };
            *selector = self.selector(node, &suffix)?;
        }
        Ok(Rule {
            selectors,
            parameters,
            source: self.source(node),
        })
    }
}

/// Checks that a section holds only the listed elements.
fn only(file: &File<'_>, parent: Node<'_, '_>, allowed: &[&str]) -> MolResult<()> {
    for node in parent.children().filter(Node::is_element) {
        let name = node.tag_name().name();
        if !allowed.contains(&name) {
            return Err(
                file.unsupported(node, format!("<{name}> in <{}>", parent.tag_name().name()))
            );
        }
    }
    Ok(())
}

fn patch_atom(file: &File<'_>, node: Node<'_, '_>, text: &str) -> MolResult<PatchAtom> {
    let Some((residue, name)) = text.split_once(':') else {
        return Ok(PatchAtom {
            residue: 0,
            name: text.to_owned(),
        });
    };
    Ok(PatchAtom {
        residue: one_based(file, node, residue)?,
        name: name.to_owned(),
    })
}

fn one_based(file: &File<'_>, node: Node<'_, '_>, text: &str) -> MolResult<usize> {
    file.parse_value::<usize>(node, "residue", text)?
        .checked_sub(1)
        .ok_or_else(|| file.invalid(node, "patch residues are counted from 1"))
}

#[derive(Default)]
struct Loader {
    force_field: ForceField,
    has_nonbonded: bool,
}

impl Loader {
    fn check_sections(&mut self, file: &File<'_>) -> MolResult<()> {
        only(
            file,
            file.document.root_element(),
            &[
                "Info",
                "Include",
                "AtomTypes",
                "Residues",
                "Patches",
                "HarmonicBondForce",
                "HarmonicAngleForce",
                "AmoebaUreyBradleyForce",
                "PeriodicTorsionForce",
                "CustomTorsionForce",
                "CMAPTorsionForce",
                "NonbondedForce",
                "LennardJonesForce",
                "InitializationScript",
            ],
        )?;
        for node in file.sections("InitializationScript") {
            self.force_field.warnings.push(format!(
                "{}: the initialization script was not run",
                file.source(node)
            ));
        }
        Ok(())
    }

    fn atom_types(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("AtomTypes") {
            only(file, section, &["Type"])?;
            for node in elements(section, "Type") {
                self.force_field.add_atom_type(AtomType {
                    name: file.text(node, "name")?.to_owned(),
                    class: file.text(node, "class")?.to_owned(),
                    element: node.attribute("element").map(str::to_owned),
                    mass_da: file.number(node, "mass")?,
                    source: file.source(node),
                })?;
            }
        }
        Ok(())
    }

    fn residues(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("Residues") {
            only(file, section, &["Residue"])?;
            for node in elements(section, "Residue") {
                self.residue(file, node)?;
            }
        }
        Ok(())
    }

    fn residue(&mut self, file: &File<'_>, node: Node<'_, '_>) -> MolResult<()> {
        only(
            file,
            node,
            &["Atom", "Bond", "ExternalBond", "VirtualSite", "AllowPatch"],
        )?;
        let name = file.text(node, "name")?.to_owned();
        let atoms = elements(node, "Atom")
            .map(|atom| template_atom(file, atom))
            .collect::<MolResult<Vec<_>>>()?;
        let find = |child: Node<'_, '_>, attribute: &str| {
            let atom = file.text(child, attribute)?;
            atoms
                .iter()
                .position(|candidate| candidate.name == atom)
                .ok_or_else(|| file.invalid(child, format!("residue {name} has no atom {atom}")))
        };
        // Atoms are given by name, or by index in older files.
        let either = |child: Node<'_, '_>, by_name: &str, by_index: &str| {
            if child.has_attribute(by_name) {
                find(child, by_name)
            } else {
                file.index(child, by_index)
            }
        };
        let bonds = elements(node, "Bond")
            .map(|bond| {
                Ok([
                    either(bond, "atomName1", "from")?,
                    either(bond, "atomName2", "to")?,
                ])
            })
            .collect::<MolResult<Vec<_>>>()?;
        let external_bonds = elements(node, "ExternalBond")
            .map(|bond| either(bond, "atomName", "from"))
            .collect::<MolResult<Vec<_>>>()?;
        let sites = elements(node, "VirtualSite")
            .map(|site| {
                let geometry = site_geometry(file, site)?;
                let named = site.has_attribute("siteName");
                let atom = if named {
                    find(site, "siteName")?
                } else {
                    file.index(site, "index")?
                };
                let parents = (1..=geometry.parent_count())
                    .map(|parent| {
                        if named {
                            find(site, &format!("atomName{parent}"))
                        } else {
                            file.index(site, &format!("atom{parent}"))
                        }
                    })
                    .collect::<MolResult<Vec<_>>>()?;
                let exclude_with = if site.has_attribute("excludeWith") {
                    file.index(site, "excludeWith")?
                } else {
                    parents[0]
                };
                Ok(TemplateSite {
                    atom,
                    parents,
                    geometry,
                    exclude_with,
                })
            })
            .collect::<MolResult<Vec<_>>>()?;
        for patch in elements(node, "AllowPatch") {
            let text = file.text(patch, "name")?;
            let (patch_name, position) = match text.split_once(':') {
                Some((patch_name, residue)) => (patch_name, one_based(file, patch, residue)?),
                None => (text, 0),
            };
            self.force_field.allow_patch(&name, patch_name, position);
        }
        let override_level = node
            .attribute("override")
            .map(|text| file.parse_value(node, "override", text))
            .transpose()?
            .unwrap_or(0);
        self.force_field.add_template(ResidueTemplate {
            name,
            override_level,
            atoms,
            bonds,
            external_bonds,
            sites,
            patches: Vec::new(),
            source: file.source(node),
        })
    }

    fn patches(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("Patches") {
            only(file, section, &["Patch"])?;
            for node in elements(section, "Patch") {
                self.patch(file, node)?;
            }
        }
        Ok(())
    }

    fn patch(&mut self, file: &File<'_>, node: Node<'_, '_>) -> MolResult<()> {
        only(
            file,
            node,
            &[
                "AddAtom",
                "ChangeAtom",
                "RemoveAtom",
                "AddBond",
                "RemoveBond",
                "AddExternalBond",
                "RemoveExternalBond",
                "ApplyToResidue",
            ],
        )?;
        let name = file.text(node, "name")?.to_owned();
        let atoms = |tag| {
            elements(node, tag)
                .map(|child| {
                    let place = patch_atom(file, child, file.text(child, "name")?)?;
                    let mut atom = template_atom(file, child)?;
                    atom.name = place.name;
                    Ok((place.residue, atom))
                })
                .collect::<MolResult<Vec<_>>>()
        };
        let named = |tag, attribute| {
            elements(node, tag)
                .map(|child| patch_atom(file, child, file.text(child, attribute)?))
                .collect::<MolResult<Vec<_>>>()
        };
        let bonds = |tag| {
            elements(node, tag)
                .map(|child| {
                    Ok([
                        patch_atom(file, child, file.text(child, "atomName1")?)?,
                        patch_atom(file, child, file.text(child, "atomName2")?)?,
                    ])
                })
                .collect::<MolResult<Vec<_>>>()
        };
        let residue_count = node
            .attribute("residues")
            .map(|text| file.parse_value(node, "residues", text))
            .transpose()?
            .unwrap_or(1);
        let patch = Patch {
            residue_count,
            added: atoms("AddAtom")?,
            changed: atoms("ChangeAtom")?,
            removed: named("RemoveAtom", "name")?,
            added_bonds: bonds("AddBond")?,
            removed_bonds: bonds("RemoveBond")?,
            added_external_bonds: named("AddExternalBond", "atomName")?,
            removed_external_bonds: named("RemoveExternalBond", "atomName")?,
            source: file.source(node),
            name: name.clone(),
        };
        self.force_field.add_patch(patch)?;
        for residue in elements(node, "ApplyToResidue") {
            let place = patch_atom(file, residue, file.text(residue, "name")?)?;
            self.force_field
                .allow_patch(&place.name, &name, place.residue);
        }
        Ok(())
    }

    fn forces(&mut self, file: &File<'_>) -> MolResult<()> {
        self.bonded_forces(file)?;
        self.torsions(file)?;
        self.cmaps(file)?;
        self.nonbonded(file)?;
        self.lennard_jones(file)
    }

    fn bonded_forces(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("HarmonicBondForce") {
            only(file, section, &["Bond"])?;
            for node in elements(section, "Bond") {
                let parameters = BondParameters {
                    length_nm: file.number(node, "length")?,
                    force_constant_kj_per_mol_nm2: file.number(node, "k")?,
                };
                self.force_field.bonds.push(file.rule(node, parameters)?);
            }
        }
        for section in file.sections("HarmonicAngleForce") {
            only(file, section, &["Angle"])?;
            for node in elements(section, "Angle") {
                let parameters = AngleParameters {
                    angle_rad: file.number(node, "angle")?,
                    force_constant_kj_per_mol_rad2: file.number(node, "k")?,
                };
                self.force_field.angles.push(file.rule(node, parameters)?);
            }
        }
        for section in file.sections("AmoebaUreyBradleyForce") {
            only(file, section, &["UreyBradley"])?;
            for node in elements(section, "UreyBradley") {
                let parameters = UreyBradleyParameters {
                    distance_nm: file.number(node, "d")?,
                    // This force is written as k (r - d)^2.
                    force_constant_kj_per_mol_nm2: 2.0 * file.number(node, "k")?,
                };
                self.force_field
                    .urey_bradley
                    .push(file.rule(node, parameters)?);
            }
        }
        Ok(())
    }

    fn torsions(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("PeriodicTorsionForce") {
            only(file, section, &["Proper", "Improper"])?;
            let order = improper_order(file, section, ImproperOrder::Default)?;
            for node in elements(section, "Proper") {
                let components = torsion_components(file, node)?;
                self.force_field
                    .propers
                    .push(file.rule(node, PeriodicTorsion { components })?);
            }
            for node in elements(section, "Improper") {
                let components = torsion_components(file, node)?;
                self.force_field
                    .periodic_impropers
                    .push(file.rule(node, PeriodicImproper { components, order })?);
            }
        }
        for section in file.sections("CustomTorsionForce") {
            only(file, section, &["PerTorsionParameter", "Improper"])?;
            let energy = file
                .text(section, "energy")?
                .split_whitespace()
                .collect::<String>();
            if energy != "k*(theta-theta0)^2" {
                return Err(file.unsupported(section, format!("torsion energy {energy}")));
            }
            let order = improper_order(file, section, ImproperOrder::Charmm)?;
            for node in elements(section, "Improper") {
                let parameters = HarmonicImproper {
                    angle_rad: file.number(node, "theta0")?,
                    force_constant_kj_per_mol_rad2: 2.0 * file.number(node, "k")?,
                    order,
                };
                self.force_field
                    .harmonic_impropers
                    .push(file.rule(node, parameters)?);
            }
        }
        Ok(())
    }

    fn cmaps(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("CMAPTorsionForce") {
            only(file, section, &["Map", "Torsion"])?;
            let offset = self.force_field.cmap_grids.len();
            for node in elements(section, "Map") {
                let values = node
                    .text()
                    .unwrap_or_default()
                    .split_whitespace()
                    .map(|text| file.parse_value(node, "CMAP value", text))
                    .collect::<MolResult<Vec<f64>>>()?;
                let size = values.len().isqrt();
                if size * size != values.len() {
                    return Err(file.invalid(node, "a CMAP grid must be square"));
                }
                let grid = CmapGrid::from_openmm_layout(size, &values)
                    .map_err(|error| file.invalid(node, error))?;
                self.force_field.cmap_grids.push(grid);
            }
            for node in elements(section, "Torsion") {
                let grid = file.index(node, "map")? + offset;
                if grid >= self.force_field.cmap_grids.len() {
                    return Err(file.invalid(node, "the CMAP grid is not defined"));
                }
                self.force_field
                    .cmaps
                    .push(file.rule(node, CmapParameters { grid })?);
            }
        }
        Ok(())
    }

    fn nonbonded(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("NonbondedForce") {
            only(file, section, &["Atom", "UseAttributeFromResidue"])?;
            let scales = [
                file.number(section, "coulomb14scale")?,
                file.number(section, "lj14scale")?,
            ];
            let own = [
                self.force_field.charge_scale_14,
                self.force_field.lj_scale_14,
            ];
            if !self.has_nonbonded {
                self.force_field.charge_scale_14 = scales[0];
                self.force_field.lj_scale_14 = scales[1];
                self.has_nonbonded = true;
            } else if differ(scales[0], own[0]) || differ(scales[1], own[1]) {
                return Err(file.invalid(section, "files disagree on the 1-4 scales"));
            }
            let mut from_residue = false;
            for node in elements(section, "UseAttributeFromResidue") {
                let name = file.text(node, "name")?;
                if name != "charge" {
                    return Err(
                        file.unsupported(node, format!("taking {name} from residue templates"))
                    );
                }
                from_residue = true;
            }
            for node in elements(section, "Atom") {
                let charge_e = file.optional_number(node, "charge")?;
                if from_residue == charge_e.is_some() {
                    return Err(file.invalid(
                        node,
                        if from_residue {
                            "the charge comes from the residue and from the atom type"
                        } else {
                            "the atom has no charge"
                        },
                    ));
                }
                let parameters = nonbonded_parameters(file, node, charge_e)?;
                self.force_field
                    .nonbonded
                    .push(file.rule(node, parameters)?);
            }
        }
        Ok(())
    }

    fn lennard_jones(&mut self, file: &File<'_>) -> MolResult<()> {
        for section in file.sections("LennardJonesForce") {
            only(file, section, &["Atom", "NBFixPair"])?;
            let scale = file.number(section, "lj14scale")?;
            let table = self.force_field.lj_table.get_or_insert_with(|| LjTable {
                scale_14: scale,
                ..LjTable::default()
            });
            if differ(table.scale_14, scale) {
                return Err(file.invalid(section, "files disagree on the 1-4 scale"));
            }
            for node in elements(section, "Atom") {
                let parameters = nonbonded_parameters(file, node, None)?;
                table.atoms.push(file.rule(node, parameters)?);
            }
            for node in elements(section, "NBFixPair") {
                let parameters = NbfixParameters {
                    sigma_nm: file.number(node, "sigma")?,
                    epsilon_kj_per_mol: file.number(node, "epsilon")?,
                };
                table.nbfix.push(file.rule(node, parameters)?);
            }
        }
        Ok(())
    }

    fn finish(self) -> MolResult<ForceField> {
        if !self.has_nonbonded {
            return Err(MolError::invalid("the force field has no <NonbondedForce>"));
        }
        // OpenMM would add both Lennard-Jones forces.
        if self.force_field.lj_table.is_some() {
            if let Some(rule) = self
                .force_field
                .nonbonded
                .iter()
                .find(|rule| rule.parameters.epsilon_kj_per_mol != 0.0)
            {
                return Err(MolError::unsupported(format!(
                    "{}: Lennard-Jones parameters in both <NonbondedForce> and <LennardJonesForce>",
                    rule.source
                )));
            }
        }
        Ok(self.force_field)
    }
}

fn differ(first: f64, second: f64) -> bool {
    (first - second).abs() > SCALE_TOLERANCE
}

fn template_atom(file: &File<'_>, node: Node<'_, '_>) -> MolResult<TemplateAtom> {
    Ok(TemplateAtom {
        name: file.text(node, "name")?.to_owned(),
        atom_type: file.text(node, "type")?.to_owned(),
        charge_e: file.optional_number(node, "charge")?,
    })
}

fn nonbonded_parameters(
    file: &File<'_>,
    node: Node<'_, '_>,
    charge_e: Option<f64>,
) -> MolResult<NonbondedParameters> {
    let parameters = NonbondedParameters {
        charge_e,
        sigma_nm: file.number(node, "sigma")?,
        epsilon_kj_per_mol: file.number(node, "epsilon")?,
        sigma14_nm: file.optional_number(node, "sigma14")?,
        epsilon14_kj_per_mol: file.optional_number(node, "epsilon14")?,
    };
    let negative = [
        Some(parameters.sigma_nm),
        Some(parameters.epsilon_kj_per_mol),
        parameters.sigma14_nm,
        parameters.epsilon14_kj_per_mol,
    ]
    .into_iter()
    .flatten()
    .any(|value| value < 0.0);
    if negative {
        return Err(file.invalid(node, "sigma and epsilon must not be negative"));
    }
    Ok(parameters)
}

fn improper_order(
    file: &File<'_>,
    section: Node<'_, '_>,
    default: ImproperOrder,
) -> MolResult<ImproperOrder> {
    match section.attribute("ordering") {
        None => Ok(default),
        Some("default") => Ok(ImproperOrder::Default),
        Some("charmm") => Ok(ImproperOrder::Charmm),
        Some("amber") => Ok(ImproperOrder::Amber),
        Some("smirnoff") => Ok(ImproperOrder::Smirnoff),
        Some(other) => Err(file.unsupported(section, format!("improper ordering {other}"))),
    }
}

fn torsion_components(file: &File<'_>, node: Node<'_, '_>) -> MolResult<Vec<TorsionComponent>> {
    let mut components = Vec::new();
    for index in 1.. {
        let phase = format!("phase{index}");
        if !node.has_attribute(phase.as_str()) {
            break;
        }
        let periodicity = format!("periodicity{index}");
        let component = TorsionComponent {
            periodicity: file.parse_value(node, &periodicity, file.text(node, &periodicity)?)?,
            phase_rad: file.number(node, &phase)?,
            force_constant_kj_per_mol: file.number(node, &format!("k{index}"))?,
        };
        if component.periodicity == 0 {
            return Err(file.unsupported(node, "torsion periodicity 0"));
        }
        components.push(component);
    }
    if components.is_empty() {
        return Err(file.invalid(node, "the torsion has no phase1"));
    }
    Ok(components)
}

fn site_geometry(file: &File<'_>, node: Node<'_, '_>) -> MolResult<VirtualSiteGeometry> {
    let weights = |names: &[&str]| {
        names
            .iter()
            .map(|name| file.number(node, name))
            .collect::<MolResult<Vec<_>>>()
    };
    match file.text(node, "type")? {
        "average2" => Ok(VirtualSiteGeometry::Linear {
            weights: weights(&["weight1", "weight2"])?,
        }),
        "average3" => Ok(VirtualSiteGeometry::Linear {
            weights: weights(&["weight1", "weight2", "weight3"])?,
        }),
        "outOfPlane" => {
            let [second, third] = [
                file.number(node, "weight12")?,
                file.number(node, "weight13")?,
            ];
            Ok(VirtualSiteGeometry::OutOfPlane {
                weights: [1.0 - second - third, second, third],
                cross_coefficient: file.number(node, "weightCross")?,
            })
        }
        other => Err(file.unsupported(node, format!("virtual site type {other}"))),
    }
}
