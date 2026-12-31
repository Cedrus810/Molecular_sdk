//! Assignment by chemical environment: rules are SMARTS patterns, and the last
//! rule that fits wins.

use std::collections::{BTreeMap, HashMap, HashSet};

use mol_core::{
    atomic_weight, Angle, AtomId, Length, Mass, MolError, MolResult, NewAtom, Structure,
};
use mol_model::{DihedralKind, PotentialTerm, TopologyBuilder, VirtualSiteGeometry};

use crate::assign::Assignment;
use crate::chemistry::ChemGraph;
use crate::model::{AngleParameters, BondParameters, RuleSource, TorsionComponent};
use crate::report::{AssignmentReport, AtomAssignment, MissingParameters, TermKind};
use crate::smarts::Pattern;
use crate::system::{adjacency, angles, forward, propers, LjType, Nonbonded, System};

/// Total charge may differ from the formal charge by this much, in elementary
/// charges, before a warning. OpenFF Interchange uses the same limit.
const CHARGE_TOLERANCE_E: f64 = 0.01;

#[derive(Debug, Clone, PartialEq)]
pub struct EnvironmentRule<P> {
    pub pattern: Pattern,
    pub parameters: P,
    /// Name inside the force field, such as `b84`.
    pub id: String,
    pub source: RuleSource,
}

impl<P> EnvironmentRule<P> {
    fn label(&self) -> String {
        if self.id.is_empty() {
            self.source.to_string()
        } else {
            format!("{} {}", self.source, self.id)
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LjAtomParameters {
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
}

/// Where a site lies. Tag 1 is the parent atom; angles are in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SmirnoffSiteKind {
    /// On the line through both atoms, beyond the parent.
    BondCharge,
    /// Like a lone pair of a carbonyl oxygen.
    MonovalentLonePair {
        out_of_plane_rad: f64,
        in_plane_rad: f64,
    },
    /// Like a lone pair of water or pyridine.
    DivalentLonePair { out_of_plane_rad: f64 },
    /// Like the lone pair of an amine.
    TrivalentLonePair,
}

impl SmirnoffSiteKind {
    pub const fn parent_count(self) -> usize {
        match self {
            Self::BondCharge => 2,
            Self::MonovalentLonePair { .. } | Self::DivalentLonePair { .. } => 3,
            Self::TrivalentLonePair => 4,
        }
    }

    /// The axes that OpenFF Interchange gives to OpenMM.
    fn geometry(self, distance_nm: f64) -> VirtualSiteGeometry {
        let (x, y, direction) = match self {
            Self::BondCharge => (vec![-1.0, 1.0], vec![-1.0, 1.0], [-1.0, 0.0, 0.0]),
            Self::MonovalentLonePair {
                out_of_plane_rad: out,
                in_plane_rad: inside,
            } => (
                vec![-1.0, 1.0, 0.0],
                vec![-1.0, 0.0, 1.0],
                [
                    inside.cos() * out.cos(),
                    inside.sin() * out.cos(),
                    out.sin(),
                ],
            ),
            Self::DivalentLonePair {
                out_of_plane_rad: out,
            } => (
                vec![-1.0, 0.5, 0.5],
                vec![-1.0, 1.0, 0.0],
                [-out.cos(), 0.0, out.sin()],
            ),
            Self::TrivalentLonePair => (
                vec![-1.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
                vec![-1.0, 1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
            ),
        };
        let mut origin = vec![0.0; x.len()];
        origin[0] = 1.0;
        VirtualSiteGeometry::LocalFrame {
            origin,
            x,
            y,
            // The sine of 180 degrees is not exactly zero.
            position_nm: direction.map(|value| {
                if value.abs() < 1.0e-15 {
                    0.0
                } else {
                    value * distance_nm
                }
            }),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SmirnoffSite {
    /// An atom gets one rule for each name.
    pub name: String,
    pub kind: SmirnoffSiteKind,
    pub distance_nm: f64,
    /// One site for every order of the other atoms, instead of one in all.
    pub every_order: bool,
    /// Charge that each tagged atom gains and the site loses.
    pub charge_increments_e: Vec<f64>,
    pub lj: LjAtomParameters,
}

/// A force field in the SMIRNOFF scheme. Rules keep their order in the files.
#[derive(Debug, Clone, Default)]
pub struct SmirnoffForceField {
    /// Distance in nm; `None` takes the length of the bond.
    pub constraints: Vec<EnvironmentRule<Option<f64>>>,
    pub bonds: Vec<EnvironmentRule<BondParameters>>,
    pub angles: Vec<EnvironmentRule<AngleParameters>>,
    pub propers: Vec<EnvironmentRule<Vec<TorsionComponent>>>,
    /// Tag 2 is the center. Each of the three torsions gets these constants.
    pub impropers: Vec<EnvironmentRule<Vec<TorsionComponent>>>,
    pub lj: Vec<EnvironmentRule<LjAtomParameters>>,
    /// One charge per tag.
    pub library_charges: Vec<EnvironmentRule<Vec<f64>>>,
    pub sites: Vec<EnvironmentRule<SmirnoffSite>>,
    /// How the authors obtain the remaining charges, such as `AM1-BCC`.
    pub charge_method: Option<String>,
    pub charge_scale_14: f64,
    pub lj_scale_14: f64,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Copy, Default)]
pub struct EnvironmentOptions<'a> {
    /// Partial charges of all atoms. They replace library charges.
    pub charges_e: Option<&'a [f64]>,
    /// Continue when bonds or angles have no parameters, and only report them.
    pub allow_missing: bool,
}

/// The last rule that fits each group of atoms.
type Chosen<const N: usize> = HashMap<[usize; N], usize>;

/// Matches rules with `N` tags in file order. `key` brings equivalent orders of
/// the tagged atoms to one form.
fn choose<const N: usize, P>(
    graph: &ChemGraph,
    rules: &[EnvironmentRule<P>],
    key: impl Fn([usize; N]) -> [usize; N],
) -> MolResult<Chosen<N>> {
    let mut chosen = HashMap::new();
    for (index, rule) in rules.iter().enumerate() {
        for atoms in rule.pattern.matches(graph) {
            let atoms = <[usize; N]>::try_from(atoms).map_err(|atoms| {
                MolError::invalid(format!(
                    "{}: the pattern tags {} atom(s) instead of {N}",
                    rule.label(),
                    atoms.len()
                ))
            })?;
            chosen.insert(key(atoms), index);
        }
    }
    Ok(chosen)
}

impl SmirnoffForceField {
    /// Finds parameters for a structure with all hydrogens, formal charges, and
    /// single, double, and triple bonds.
    pub fn assign(
        &self,
        structure: &Structure,
        options: &EnvironmentOptions<'_>,
    ) -> MolResult<Assignment> {
        structure.validate()?;
        let graph = ChemGraph::new(structure)?;
        graph.require_hydrogens(structure)?;
        let charges_e = self.charges(structure, &graph, options.charges_e)?;
        let mut builder = Builder {
            force_field: self,
            graph: &graph,
            adjacency: adjacency(structure),
            system: System {
                structure: structure.clone(),
                topology: TopologyBuilder::new(),
                terms: Vec::new(),
                cmap_grids: Vec::new(),
                report: AssignmentReport::default(),
            },
        };
        builder.check_total_charge(&charges_e);
        let mut nonbonded = builder.atoms(charges_e)?;
        builder.bonded_terms(options.allow_missing)?;
        let sites = builder.sites(&mut nonbonded)?;
        let mut system = builder.system;
        system.report.warnings.extend(self.warnings.iter().cloned());
        system.finish(&builder.adjacency, &sites, &nonbonded)
    }

    fn charges(
        &self,
        structure: &Structure,
        graph: &ChemGraph,
        given: Option<&[f64]>,
    ) -> MolResult<Vec<f64>> {
        if let Some(given) = given {
            if given.len() != graph.atoms.len() || given.iter().any(|charge| !charge.is_finite()) {
                return Err(MolError::invalid(
                    "partial charges must be finite, one for every atom",
                ));
            }
            return Ok(given.to_vec());
        }
        let mut charges = vec![None; graph.atoms.len()];
        for rule in &self.library_charges {
            for atoms in rule.pattern.matches(graph) {
                if atoms.len() != rule.parameters.len() {
                    return Err(MolError::invalid(format!(
                        "{}: the pattern tags {} atom(s) but has {} charge(s)",
                        rule.label(),
                        atoms.len(),
                        rule.parameters.len()
                    )));
                }
                for (atom, charge) in atoms.into_iter().zip(&rule.parameters) {
                    charges[atom] = Some(*charge);
                }
            }
        }
        if let Some(atom) = charges.iter().position(Option::is_none) {
            return Err(MolError::invalid(format!(
                "atom {atom} ({}) has no partial charge; the force field expects {} charges, which must come with the input",
                structure.atoms[atom].name,
                self.charge_method.as_deref().unwrap_or("precomputed")
            )));
        }
        Ok(charges.into_iter().flatten().collect())
    }
}

struct Builder<'a> {
    force_field: &'a SmirnoffForceField,
    graph: &'a ChemGraph,
    adjacency: Vec<Vec<usize>>,
    system: System,
}

impl Builder<'_> {
    fn ids<const N: usize>(&self, atoms: [usize; N]) -> [AtomId; N] {
        atoms.map(|atom| self.system.structure.atoms[atom].id)
    }

    fn element(&self, atom: usize) -> String {
        self.system.structure.atoms[atom]
            .element
            .clone()
            .unwrap_or_default()
    }

    fn check_total_charge(&mut self, charges_e: &[f64]) {
        let formal = self.graph.atoms.iter().map(|atom| atom.charge).sum::<i32>();
        let total = charges_e.iter().sum::<f64>();
        self.system.report.total_charge_e = total;
        if (total - f64::from(formal)).abs() > CHARGE_TOLERANCE_E {
            self.system.report.warnings.push(format!(
                "the partial charges add up to {total:.4} e, but the formal charges to {formal} e"
            ));
        }
    }

    fn atoms(&mut self, charges_e: Vec<f64>) -> MolResult<Nonbonded> {
        let force_field = self.force_field;
        let chosen = choose(self.graph, &force_field.lj, |atoms: [usize; 1]| atoms)?;
        let mut types = Vec::new();
        let mut known = HashMap::new();
        let mut type_indexes = Vec::with_capacity(charges_e.len());
        for (index, charge_e) in charges_e.iter().enumerate() {
            let name = self.system.structure.atoms[index].name.clone();
            let rule = chosen.get(&[index]).copied().ok_or_else(|| {
                MolError::invalid(format!(
                    "the force field has no Lennard-Jones parameters for atom {index} ({name})"
                ))
            })?;
            type_indexes.push(*known.entry(rule).or_insert_with(|| {
                let own = force_field.lj[rule].parameters;
                types.push(LjType {
                    sigma_nm: own.sigma_nm,
                    epsilon_kj_per_mol: own.epsilon_kj_per_mol,
                    sigma14_nm: own.sigma_nm,
                    epsilon14_kj_per_mol: own.epsilon_kj_per_mol,
                });
                types.len() - 1
            }));
            let atom = &mut self.system.structure.atoms[index];
            let mass = atom
                .mass
                .or_else(|| atomic_weight(self.graph.atoms[index].element).map(Mass::new))
                .ok_or_else(|| MolError::invalid(format!("atom {index} ({name}) has no mass")))?;
            atom.mass = Some(mass);
            let residue = atom.residue.map_or(0, mol_core::ResidueId::index);
            let rule = &force_field.lj[rule];
            self.system.report.atoms.push(AtomAssignment {
                index,
                name,
                residue,
                template_atom: String::new(),
                atom_type: rule.id.clone(),
                mass_da: mass.as_da(),
                charge_e: *charge_e,
                sigma_nm: rule.parameters.sigma_nm,
                epsilon_kj_per_mol: rule.parameters.epsilon_kj_per_mol,
                type_source: rule.label(),
                nonbonded_source: rule.label(),
            });
        }
        Ok(Nonbonded {
            charges_e,
            type_indexes,
            types,
            overrides: HashMap::new(),
            charge_scale_14: force_field.charge_scale_14,
            lj_scale_14: force_field.lj_scale_14,
            source: "force-field environments",
        })
    }

    /// Adds virtual sites after all atoms and moves charge to them. Returns each
    /// with its parent, whose exclusions it shares.
    fn sites(&mut self, nonbonded: &mut Nonbonded) -> MolResult<Vec<(usize, usize)>> {
        let rules = &self.force_field.sites;
        // For every parent and name, the last rule that fits and all its matches.
        let mut chosen = BTreeMap::<(usize, &str), (usize, Vec<Vec<usize>>)>::new();
        for (index, rule) in rules.iter().enumerate() {
            let mut known = HashSet::new();
            for atoms in rule.pattern.matches(self.graph) {
                if atoms.len() != rule.parameters.kind.parent_count() {
                    return Err(MolError::invalid(format!(
                        "{}: the pattern tags {} atom(s) instead of {}",
                        rule.label(),
                        atoms.len(),
                        rule.parameters.kind.parent_count()
                    )));
                }
                if !known.insert(atoms.clone()) {
                    continue;
                }
                let entry = chosen
                    .entry((atoms[0], rule.parameters.name.as_str()))
                    .or_default();
                if entry.0 != index {
                    *entry = (index, Vec::new());
                }
                entry.1.push(atoms);
            }
        }
        let mut sites = Vec::new();
        let mut types = HashMap::new();
        for ((parent, name), (rule, mut matches)) in chosen {
            let rule = &rules[rule];
            let parameters = &rule.parameters;
            matches.sort_unstable();
            if !parameters.every_order {
                matches.truncate(1);
            }
            for parents in matches {
                let own = &self.system.structure.atoms[parent];
                let mut atom = NewAtom::new(name).with_mass(Mass::new(0.0));
                atom.residue = own.residue;
                atom.chain = own.chain;
                let id = self.system.structure.add_atom(atom)?;
                self.system.topology.add_virtual_site_with_geometry(
                    id,
                    parents
                        .iter()
                        .map(|atom| self.system.structure.atoms[*atom].id)
                        .collect(),
                    parameters.kind.geometry(parameters.distance_nm),
                )?;
                for (atom, increment) in parents.iter().zip(&parameters.charge_increments_e) {
                    nonbonded.charges_e[*atom] += increment;
                    self.system.report.atoms[*atom].charge_e += increment;
                }
                let charge_e = -parameters.charge_increments_e.iter().sum::<f64>();
                nonbonded.charges_e.push(charge_e);
                let lj = parameters.lj;
                nonbonded
                    .type_indexes
                    .push(*types.entry(rule.label()).or_insert_with(|| {
                        nonbonded.types.push(LjType {
                            sigma_nm: lj.sigma_nm,
                            epsilon_kj_per_mol: lj.epsilon_kj_per_mol,
                            sigma14_nm: lj.sigma_nm,
                            epsilon14_kj_per_mol: lj.epsilon_kj_per_mol,
                        });
                        nonbonded.types.len() - 1
                    }));
                self.adjacency.push(Vec::new());
                self.system.report.atoms.push(AtomAssignment {
                    index: id.index(),
                    name: name.to_owned(),
                    residue: self.system.report.atoms[parent].residue,
                    template_atom: String::new(),
                    atom_type: rule.id.clone(),
                    mass_da: 0.0,
                    charge_e,
                    sigma_nm: lj.sigma_nm,
                    epsilon_kj_per_mol: lj.epsilon_kj_per_mol,
                    type_source: rule.label(),
                    nonbonded_source: rule.label(),
                });
                sites.push((id.index(), parent));
            }
        }
        Ok(sites)
    }

    fn push(&mut self, kind: TermKind, term: PotentialTerm) {
        *self.system.report.terms.entry(kind).or_insert(0) += 1;
        self.system.terms.push(term);
    }

    fn miss(&mut self, kind: TermKind, atoms: &[usize]) {
        let types = atoms
            .iter()
            .map(|atom| self.element(*atom))
            .collect::<Vec<_>>();
        let missing = &mut self.system.report.missing;
        if let Some(entry) = missing
            .iter_mut()
            .find(|entry| entry.kind == kind && entry.types == types)
        {
            entry.occurrences += 1;
        } else {
            missing.push(MissingParameters {
                kind,
                types,
                atoms: atoms.to_vec(),
                occurrences: 1,
            });
        }
    }

    fn bonded_terms(&mut self, allow_missing: bool) -> MolResult<()> {
        let constrained = self.bonds_and_constraints()?;
        self.angles(&constrained)?;
        let required = self
            .system
            .report
            .missing
            .iter()
            .map(|entry| {
                format!(
                    "{} between atoms {} ({} place(s))",
                    entry.types.join("-"),
                    entry
                        .atoms
                        .iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(", "),
                    entry.occurrences
                )
            })
            .collect::<Vec<_>>();
        if !required.is_empty() && !allow_missing {
            return Err(MolError::invalid(format!(
                "the force field has no bond or angle parameters for {}",
                required.join("; ")
            )));
        }
        self.propers()?;
        self.impropers()
    }

    /// A constrained bond gets no harmonic term. Returns the constrained pairs.
    fn bonds_and_constraints(&mut self) -> MolResult<HashSet<[usize; 2]>> {
        let force_field = self.force_field;
        let chosen = choose(self.graph, &force_field.bonds, forward::<2>)?;
        let mut constraints = choose(self.graph, &force_field.constraints, forward::<2>)?
            .into_iter()
            .collect::<Vec<_>>();
        constraints.sort_unstable();
        let mut constrained = HashSet::new();
        for (pair, rule) in constraints {
            let rule = &force_field.constraints[rule];
            let bond = self
                .graph
                .bond_between(pair[0], pair[1])
                .and_then(|_| chosen.get(&pair))
                .map(|bond| force_field.bonds[*bond].parameters.length_nm);
            let distance = rule.parameters.or(bond).ok_or_else(|| {
                MolError::invalid(format!(
                    "{}: the constraint between atoms {} and {} has neither a distance nor a bond length",
                    rule.label(),
                    pair[0],
                    pair[1]
                ))
            })?;
            let [first, second] = self.ids(pair);
            self.system
                .topology
                .add_constraint(first, second, Length::new(distance))?;
            constrained.insert(pair);
        }
        for bond in &self.graph.bonds {
            let pair = forward(bond.atoms);
            let atoms = self.ids(pair);
            self.system.topology.add_bond(atoms[0], atoms[1])?;
            if constrained.contains(&pair) {
                continue;
            }
            let Some(rule) = chosen.get(&pair) else {
                self.miss(TermKind::Bond, &pair);
                continue;
            };
            let rule = &force_field.bonds[*rule];
            self.push(
                TermKind::Bond,
                PotentialTerm::BondHarmonic {
                    atoms,
                    force_constant_kj_per_mol_nm2: rule.parameters.force_constant_kj_per_mol_nm2,
                    equilibrium: Length::new(rule.parameters.length_nm),
                    source: rule.label(),
                },
            );
        }
        Ok(constrained)
    }

    /// An angle whose three sides are constrained cannot change and is left out.
    fn angles(&mut self, constrained: &HashSet<[usize; 2]>) -> MolResult<()> {
        let force_field = self.force_field;
        let chosen = choose(self.graph, &force_field.angles, forward::<3>)?;
        for angle in angles(&self.adjacency) {
            let [first, center, second] = angle;
            if [[first, center], [center, second], [first, second]]
                .iter()
                .all(|side| constrained.contains(&forward(*side)))
            {
                continue;
            }
            let atoms = self.ids(angle);
            self.system.topology.add_angle(atoms)?;
            let Some(rule) = chosen.get(&angle) else {
                self.miss(TermKind::Angle, &angle);
                continue;
            };
            let rule = &force_field.angles[*rule];
            self.push(
                TermKind::Angle,
                PotentialTerm::AngleHarmonic {
                    atoms,
                    force_constant_kj_per_mol_rad2: rule.parameters.force_constant_kj_per_mol_rad2,
                    equilibrium: Angle::new(rule.parameters.angle_rad),
                    source: rule.label(),
                },
            );
        }
        Ok(())
    }

    fn periodic(
        &mut self,
        kind: TermKind,
        dihedral: DihedralKind,
        atoms: [AtomId; 4],
        rule: &EnvironmentRule<Vec<TorsionComponent>>,
    ) {
        for component in &rule.parameters {
            self.push(
                kind,
                PotentialTerm::DihedralPeriodic {
                    atoms,
                    kind: dihedral,
                    force_constant_kj_per_mol: component.force_constant_kj_per_mol,
                    periodicity: component.periodicity,
                    phase: Angle::new(component.phase_rad),
                    source: rule.label(),
                },
            );
        }
    }

    fn propers(&mut self) -> MolResult<()> {
        let force_field = self.force_field;
        let chosen = choose(self.graph, &force_field.propers, forward::<4>)?;
        for proper in propers(&self.adjacency, &angles(&self.adjacency)) {
            let atoms = self.ids(proper);
            self.system
                .topology
                .add_dihedral(atoms, DihedralKind::Proper)?;
            if let Some(rule) = chosen.get(&proper) {
                self.periodic(
                    TermKind::ProperTorsion,
                    DihedralKind::Proper,
                    atoms,
                    &force_field.propers[*rule],
                );
            } else {
                self.miss(TermKind::ProperTorsion, &proper);
            }
        }
        Ok(())
    }

    fn impropers(&mut self) -> MolResult<()> {
        let force_field = self.force_field;
        // Center first, then the outer atoms in order.
        let mut chosen = choose(
            self.graph,
            &force_field.impropers,
            |[first, center, second, third]| {
                let mut outer = [first, second, third];
                outer.sort_unstable();
                [center, outer[0], outer[1], outer[2]]
            },
        )?
        .into_iter()
        .collect::<Vec<_>>();
        chosen.sort_unstable();
        let mut known = HashSet::new();
        for ([center, a, b, c], rule) in chosen {
            for torsion in [[center, a, b, c], [center, b, c, a], [center, c, a, b]] {
                let atoms = self.ids(torsion);
                if known.insert(forward(torsion)) {
                    self.system
                        .topology
                        .add_dihedral(atoms, DihedralKind::Improper)?;
                }
                self.periodic(
                    TermKind::PeriodicImproper,
                    DihedralKind::Improper,
                    atoms,
                    &force_field.impropers[rule],
                );
            }
        }
        Ok(())
    }
}
