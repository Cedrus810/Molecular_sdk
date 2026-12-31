//! Format-neutral description of a force field.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::sync::Arc;

use mol_core::{MolError, MolResult};
use mol_model::{CmapGrid, VirtualSiteGeometry};

/// File and line that define a type, template, or rule.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RuleSource {
    pub file: Arc<str>,
    pub line: u32,
}

impl fmt::Display for RuleSource {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}:{}", self.file, self.line)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct AtomType {
    pub name: String,
    pub class: String,
    /// `None` for virtual sites and other extra particles.
    pub element: Option<String>,
    pub mass_da: f64,
    pub source: RuleSource,
}

/// Atoms a rule accepts at one position.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum TypeSelector {
    Any,
    Type(String),
    Class(String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Rule<const N: usize, P> {
    pub selectors: [TypeSelector; N],
    pub parameters: P,
    pub source: RuleSource,
}

/// Energy `k/2 (r - r0)^2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BondParameters {
    pub length_nm: f64,
    pub force_constant_kj_per_mol_nm2: f64,
}

/// Energy `k/2 (theta - theta0)^2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleParameters {
    pub angle_rad: f64,
    pub force_constant_kj_per_mol_rad2: f64,
}

/// Energy `k/2 (r13 - d)^2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UreyBradleyParameters {
    pub distance_nm: f64,
    pub force_constant_kj_per_mol_nm2: f64,
}

/// Energy `k (1 + cos(n phi - phase))`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorsionComponent {
    pub periodicity: u32,
    pub phase_rad: f64,
    pub force_constant_kj_per_mol: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PeriodicTorsion {
    pub components: Vec<TorsionComponent>,
}

/// How the atoms around an improper center are ordered. The names and the
/// orderings are those of OpenMM's `ForceField`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ImproperOrder {
    Default,
    Charmm,
    Amber,
    Smirnoff,
}

/// Improper rules list the central atom first.
#[derive(Debug, Clone, PartialEq)]
pub struct PeriodicImproper {
    pub components: Vec<TorsionComponent>,
    pub order: ImproperOrder,
}

/// Energy `k/2 (psi - psi0)^2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HarmonicImproper {
    pub angle_rad: f64,
    pub force_constant_kj_per_mol_rad2: f64,
    pub order: ImproperOrder,
}

#[derive(Debug, Clone, PartialEq)]
pub struct CmapParameters {
    /// Index into [`ForceField::cmap_grids`].
    pub grid: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonbondedParameters {
    /// `None` when the residue template carries the charge.
    pub charge_e: Option<f64>,
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
    /// Separate 1-4 values; `None` reuses the ordinary ones.
    pub sigma14_nm: Option<f64>,
    pub epsilon14_kj_per_mol: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NbfixParameters {
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
}

/// Lennard-Jones parameters kept apart from the charges, with pair overrides.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LjTable {
    pub scale_14: f64,
    pub atoms: Vec<Rule<1, NonbondedParameters>>,
    pub nbfix: Vec<Rule<2, NbfixParameters>>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TemplateAtom {
    pub name: String,
    pub atom_type: String,
    pub charge_e: Option<f64>,
}

/// Virtual site of a template; indexes refer to template atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct TemplateSite {
    pub atom: usize,
    pub parents: Vec<usize>,
    pub geometry: VirtualSiteGeometry,
    /// Atom whose exclusions the site shares.
    pub exclude_with: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ResidueTemplate {
    pub name: String,
    pub override_level: i64,
    pub atoms: Vec<TemplateAtom>,
    pub bonds: Vec<[usize; 2]>,
    /// One entry per bond to another residue.
    pub external_bonds: Vec<usize>,
    pub sites: Vec<TemplateSite>,
    /// Patches applied to the original template, in order.
    pub patches: Vec<String>,
    pub source: RuleSource,
}

impl ResidueTemplate {
    pub fn atom_index(&self, name: &str) -> Option<usize> {
        self.atoms.iter().position(|atom| atom.name == name)
    }
}

/// Atom of one of the residues a patch joins, counted from zero.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct PatchAtom {
    pub residue: usize,
    pub name: String,
}

/// Change to one template, or to several bonded ones.
#[derive(Debug, Clone, PartialEq)]
pub struct Patch {
    pub name: String,
    pub residue_count: usize,
    pub added: Vec<(usize, TemplateAtom)>,
    pub changed: Vec<(usize, TemplateAtom)>,
    pub removed: Vec<PatchAtom>,
    pub added_bonds: Vec<[PatchAtom; 2]>,
    pub removed_bonds: Vec<[PatchAtom; 2]>,
    pub added_external_bonds: Vec<PatchAtom>,
    pub removed_external_bonds: Vec<PatchAtom>,
    pub source: RuleSource,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct ForceField {
    pub(crate) atom_types: Vec<AtomType>,
    pub(crate) type_indexes: HashMap<String, usize>,
    pub(crate) templates: Vec<ResidueTemplate>,
    pub(crate) patches: Vec<Patch>,
    /// Template name to the patches it accepts, with its place in each patch.
    pub(crate) allowed_patches: BTreeMap<String, Vec<(String, usize)>>,
    pub bonds: Vec<Rule<2, BondParameters>>,
    pub angles: Vec<Rule<3, AngleParameters>>,
    pub urey_bradley: Vec<Rule<3, UreyBradleyParameters>>,
    pub propers: Vec<Rule<4, PeriodicTorsion>>,
    pub periodic_impropers: Vec<Rule<4, PeriodicImproper>>,
    pub harmonic_impropers: Vec<Rule<4, HarmonicImproper>>,
    pub cmaps: Vec<Rule<5, CmapParameters>>,
    pub cmap_grids: Vec<CmapGrid>,
    pub nonbonded: Vec<Rule<1, NonbondedParameters>>,
    pub charge_scale_14: f64,
    pub lj_scale_14: f64,
    /// Replaces the Lennard-Jones part of `nonbonded` when present.
    pub lj_table: Option<LjTable>,
    pub warnings: Vec<String>,
}

impl ForceField {
    pub fn atom_types(&self) -> &[AtomType] {
        &self.atom_types
    }

    pub fn templates(&self) -> &[ResidueTemplate] {
        &self.templates
    }

    pub fn patches(&self) -> &[Patch] {
        &self.patches
    }

    pub fn atom_type(&self, name: &str) -> Option<&AtomType> {
        self.type_indexes
            .get(name)
            .map(|index| &self.atom_types[*index])
    }

    pub fn template(&self, name: &str) -> Option<&ResidueTemplate> {
        self.templates.iter().find(|template| template.name == name)
    }

    /// Adds an atom type. Repeating an identical definition is allowed.
    pub fn add_atom_type(&mut self, atom_type: AtomType) -> MolResult<()> {
        if !atom_type.mass_da.is_finite() || atom_type.mass_da < 0.0 {
            return Err(MolError::invalid(format!(
                "{}: atom type {} has an invalid mass",
                atom_type.source, atom_type.name
            )));
        }
        if let Some(existing) = self.atom_type(&atom_type.name) {
            if existing.class == atom_type.class
                && existing.element == atom_type.element
                && existing.mass_da == atom_type.mass_da
            {
                return Ok(());
            }
            return Err(MolError::invalid(format!(
                "atom type {} is defined differently at {} and {}",
                atom_type.name, existing.source, atom_type.source
            )));
        }
        self.type_indexes
            .insert(atom_type.name.clone(), self.atom_types.len());
        self.atom_types.push(atom_type);
        Ok(())
    }

    /// Adds a template. Of two templates with one name, the higher override
    /// level stays.
    pub fn add_template(&mut self, template: ResidueTemplate) -> MolResult<()> {
        for (index, atom) in template.atoms.iter().enumerate() {
            if self.atom_type(&atom.atom_type).is_none() {
                return Err(MolError::invalid(format!(
                    "{}: template {} uses the undefined atom type {}",
                    template.source, template.name, atom.atom_type
                )));
            }
            if template.atom_index(&atom.name) != Some(index) {
                return Err(MolError::invalid(format!(
                    "{}: template {} has two atoms named {}",
                    template.source, template.name, atom.name
                )));
            }
        }
        let count = template.atoms.len();
        let mut bonds = std::collections::HashSet::new();
        for [first, second] in &template.bonds {
            if first == second || *first >= count || *second >= count {
                return Err(MolError::invalid(format!(
                    "{}: template {} has an invalid bond",
                    template.source, template.name
                )));
            }
            if !bonds.insert([first.min(second), first.max(second)]) {
                return Err(MolError::invalid(format!(
                    "{}: template {} repeats the bond {}-{}",
                    template.source,
                    template.name,
                    template.atoms[*first].name,
                    template.atoms[*second].name
                )));
            }
        }
        if template.external_bonds.iter().any(|atom| *atom >= count)
            || template.sites.iter().any(|site| {
                site.atom >= count
                    || site.exclude_with >= count
                    || site.parents.iter().any(|parent| *parent >= count)
            })
        {
            return Err(MolError::invalid(format!(
                "{}: template {} refers to an atom it does not have",
                template.source, template.name
            )));
        }
        let Some(position) = self
            .templates
            .iter()
            .position(|existing| existing.name == template.name)
        else {
            self.templates.push(template);
            return Ok(());
        };
        let existing = &self.templates[position];
        match template.override_level.cmp(&existing.override_level) {
            std::cmp::Ordering::Less => Ok(()),
            std::cmp::Ordering::Greater => {
                self.templates.remove(position);
                self.templates.push(template);
                Ok(())
            }
            std::cmp::Ordering::Equal => Err(MolError::invalid(format!(
                "residue template {} is defined at {} and {} with the same override level",
                template.name, existing.source, template.source
            ))),
        }
    }

    /// Adds a patch; a later patch replaces an earlier one with its name.
    pub fn add_patch(&mut self, patch: Patch) -> MolResult<()> {
        if !(1..=2).contains(&patch.residue_count) {
            return Err(MolError::unsupported(format!(
                "{}: patch {} joins {} residues; one or two are supported",
                patch.source, patch.name, patch.residue_count
            )));
        }
        for (_, atom) in patch.added.iter().chain(&patch.changed) {
            if self.atom_type(&atom.atom_type).is_none() {
                return Err(MolError::invalid(format!(
                    "{}: patch {} uses the undefined atom type {}",
                    patch.source, patch.name, atom.atom_type
                )));
            }
        }
        let count = patch.residue_count;
        if patch.atoms().any(|atom| atom.residue >= count) {
            return Err(MolError::invalid(format!(
                "{}: patch {} refers to a residue it does not have",
                patch.source, patch.name
            )));
        }
        self.patches.retain(|existing| existing.name != patch.name);
        self.patches.push(patch);
        Ok(())
    }

    /// Lets a template take part in a patch as its residue `position`.
    pub fn allow_patch(&mut self, template: &str, patch: &str, position: usize) {
        let entry = (patch.to_owned(), position);
        let allowed = self.allowed_patches.entry(template.to_owned()).or_default();
        if !allowed.contains(&entry) {
            allowed.push(entry);
        }
    }
}

impl Patch {
    /// Every atom the patch names.
    pub(crate) fn atoms(&self) -> impl Iterator<Item = PatchAtom> + '_ {
        self.added
            .iter()
            .chain(&self.changed)
            .map(|(residue, atom)| PatchAtom {
                residue: *residue,
                name: atom.name.clone(),
            })
            .chain(self.removed.iter().cloned())
            .chain(self.added_bonds.iter().flatten().cloned())
            .chain(self.removed_bonds.iter().flatten().cloned())
            .chain(self.added_external_bonds.iter().cloned())
            .chain(self.removed_external_bonds.iter().cloned())
    }

    /// Atoms the patch adds, changes, or removes.
    pub(crate) fn altered(&self) -> impl Iterator<Item = &str> {
        self.added
            .iter()
            .chain(&self.changed)
            .map(|(_, atom)| atom.name.as_str())
            .chain(self.removed.iter().map(|atom| atom.name.as_str()))
    }
}
