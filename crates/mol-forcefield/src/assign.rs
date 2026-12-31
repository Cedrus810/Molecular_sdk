//! Parameter assignment.

use std::collections::{BTreeMap, HashMap, HashSet};

use mol_core::{Angle, AtomId, Length, Mass, MolError, MolResult, ResidueId, Structure};
use mol_model::{
    CmapGrid, DihedralKind, Hamiltonian, LjParameters, PotentialTerm, Topology, TopologyBuilder,
};

use crate::model::{ForceField, NbfixParameters, NonbondedParameters, Rule, TorsionComponent};
use crate::report::{
    AssignmentReport, AtomAssignment, MissingParameters, ResidueAssignment, TermKind,
};
use crate::rules::{improper_atoms, ImproperAtom, Priority, RuleSet, TypeTable};
use crate::system::{
    adjacency, angles, propers, triples, without_rigidity_bonds, LjType, Nonbonded, System,
};
use crate::template::{choose_templates, describe, residues, Chosen, ResidueAtoms};

#[derive(Debug, Clone, Default)]
pub struct AssignOptions {
    /// Templates to use for particular residues, by name.
    pub templates: BTreeMap<ResidueId, String>,
    /// Continue when bonds or angles have no parameters, and only report them.
    pub allow_missing: bool,
}

/// A parameterized system. Its settings describe a nonperiodic system without
/// cutoffs, because force fields hold no run settings.
#[derive(Debug, Clone)]
pub struct Assignment {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub report: AssignmentReport,
}

struct AtomParameters<'a> {
    atom_type: usize,
    template_index: usize,
    charge_e: f64,
    lj: &'a Rule<1, NonbondedParameters>,
}

impl ForceField {
    /// Matches every residue to a template and collects the parameters of the
    /// whole structure. The structure needs hydrogens and bonds.
    pub fn assign(&self, structure: &Structure, options: &AssignOptions) -> MolResult<Assignment> {
        structure.validate()?;
        let structure = without_rigidity_bonds(structure);
        let adjacency = adjacency(&structure);
        let residues = residues(&structure, &adjacency)?;
        let chosen = choose_templates(self, &structure, &residues, &options.templates)?;
        let table = TypeTable::new(self);
        let atoms = self.atom_parameters(&structure, &table, &residues, &chosen)?;
        let mut builder = Builder {
            force_field: self,
            table: &table,
            structure,
            adjacency,
            atoms,
            topology: TopologyBuilder::new(),
            terms: Vec::new(),
            cmap_grids: Vec::new(),
            report: AssignmentReport::default(),
        };
        builder.describe_atoms(&residues, &chosen);
        builder.bonded_terms(options)?;
        let sites = builder.virtual_sites(&residues, &chosen)?;
        builder.nonbonded(&sites)
    }

    fn atom_parameters(
        &self,
        structure: &Structure,
        table: &TypeTable<'_>,
        residues: &[ResidueAtoms],
        chosen: &[Chosen],
    ) -> MolResult<Vec<AtomParameters<'_>>> {
        let lj_rules = self
            .lj_table
            .as_ref()
            .map_or(self.nonbonded.as_slice(), |lj| lj.atoms.as_slice());
        // Later definitions replace earlier ones, as in OpenMM.
        let find = |rules, atom_type| last_rule::<NonbondedParameters>(table, rules, atom_type);
        let mut cache = HashMap::new();
        let mut parameters = (0..structure.atoms.len()).map(|_| None).collect::<Vec<_>>();
        for (residue, chosen) in residues.iter().zip(chosen) {
            for (position, id) in residue.atoms.iter().enumerate() {
                let template_index = chosen.matched.atoms[position];
                let atom = &chosen.template.atoms[template_index];
                let missing = |what: &str| {
                    MolError::invalid(format!(
                        "atom {} ({}) of {} has type {}, for which the force field has no {what}",
                        id.index(),
                        structure.atoms[id.index()].name,
                        describe(structure, residue.id),
                        atom.atom_type
                    ))
                };
                let atom_type = *self
                    .type_indexes
                    .get(&atom.atom_type)
                    .ok_or_else(|| missing("definition"))?;
                let (charge_rule, lj) = *cache.entry(atom_type).or_insert_with(|| {
                    (find(&self.nonbonded, atom_type), find(lj_rules, atom_type))
                });
                let lj = lj.ok_or_else(|| missing("Lennard-Jones parameters"))?;
                let charge_e = charge_rule
                    .and_then(|rule| rule.parameters.charge_e)
                    .or(atom.charge_e)
                    .ok_or_else(|| missing("charge"))?;
                parameters[id.index()] = Some(AtomParameters {
                    atom_type,
                    template_index,
                    charge_e,
                    lj,
                });
            }
        }
        Ok(parameters.into_iter().flatten().collect())
    }
}

fn last_rule<'a, P: PartialEq>(
    table: &TypeTable<'_>,
    rules: &'a [Rule<1, P>],
    atom_type: usize,
) -> Option<&'a Rule<1, P>> {
    rules
        .iter()
        .rfind(|rule| table.matches(&rule.selectors[0], atom_type))
}

struct Builder<'a> {
    force_field: &'a ForceField,
    table: &'a TypeTable<'a>,
    structure: Structure,
    adjacency: Vec<Vec<usize>>,
    atoms: Vec<AtomParameters<'a>>,
    topology: TopologyBuilder,
    terms: Vec<PotentialTerm>,
    cmap_grids: Vec<CmapGrid>,
    report: AssignmentReport,
}

impl<'a> Builder<'a> {
    fn describe_atoms(&mut self, residues: &[ResidueAtoms], chosen: &[Chosen]) {
        for (residue, chosen) in residues.iter().zip(chosen) {
            let info = &self.structure.residues[residue.id.index()];
            self.report.residues.push(ResidueAssignment {
                index: residue.id.index(),
                name: info.name.clone(),
                number: info.source_number,
                chain: info
                    .chain
                    .map(|chain| self.structure.chains[chain.index()].name.clone()),
                template: chosen.template.name.clone(),
                source: chosen.template.source.to_string(),
                candidates: chosen.candidates.clone(),
            });
            self.warn_about_ambiguous_atoms(residue, chosen);
        }
        for index in 0..self.atoms.len() {
            let parameters = &self.atoms[index];
            let atom_type = &self.force_field.atom_types[parameters.atom_type];
            let atom = &mut self.structure.atoms[index];
            // PDB files spell elements in capitals; the type has the usual spelling.
            atom.element.clone_from(&atom_type.element);
            atom.mass = Some(Mass::new(atom_type.mass_da));
            self.report.total_charge_e += parameters.charge_e;
            let residue = atom.residue.map_or(0, ResidueId::index);
            self.report.atoms.push(AtomAssignment {
                index,
                name: atom.name.clone(),
                residue,
                template_atom: String::new(),
                atom_type: atom_type.name.clone(),
                mass_da: atom_type.mass_da,
                charge_e: parameters.charge_e,
                sigma_nm: parameters.lj.parameters.sigma_nm,
                epsilon_kj_per_mol: parameters.lj.parameters.epsilon_kj_per_mol,
                type_source: atom_type.source.to_string(),
                nonbonded_source: parameters.lj.source.to_string(),
            });
        }
        for (residue, chosen) in residues.iter().zip(chosen) {
            for (atom, target) in residue.atoms.iter().zip(&chosen.matched.atoms) {
                self.report.atoms[atom.index()]
                    .template_atom
                    .clone_from(&chosen.template.atoms[*target].name);
            }
        }
    }

    /// Equivalent atoms can carry different parameters, as the amide hydrogens
    /// of asparagine do in CHARMM. Only their names tell them apart.
    fn warn_about_ambiguous_atoms(&mut self, residue: &ResidueAtoms, chosen: &Chosen) {
        let mut classes = BTreeMap::<usize, Vec<usize>>::new();
        for (position, class) in chosen.matched.classes.iter().enumerate() {
            classes.entry(*class).or_default().push(position);
        }
        for members in classes.values() {
            let target = |position: usize| &chosen.template.atoms[chosen.matched.atoms[position]];
            let first = target(members[0]);
            let alike = members.iter().all(|position| {
                let atom = target(*position);
                atom.atom_type == first.atom_type && atom.charge_e == first.charge_e
            });
            let named = members
                .iter()
                .all(|position| target(*position).name == residue.graph.names[*position]);
            if !alike && !named {
                self.report.warnings.push(format!(
                    "{}: atoms {} are chemically equivalent, but template {} gives them different parameters and their names do not match; they were assigned as {}",
                    describe(&self.structure, residue.id),
                    members
                        .iter()
                        .map(|position| residue.graph.names[*position].as_str())
                        .collect::<Vec<_>>()
                        .join(", "),
                    chosen.template.name,
                    members
                        .iter()
                        .map(|position| target(*position).name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                ));
            }
        }
    }

    fn types<const N: usize>(&self, atoms: [usize; N]) -> [usize; N] {
        atoms.map(|atom| self.atoms[atom].atom_type)
    }

    fn ids<const N: usize>(&self, atoms: [usize; N]) -> [AtomId; N] {
        atoms.map(|atom| self.structure.atoms[atom].id)
    }

    fn push(&mut self, kind: TermKind, term: PotentialTerm) {
        *self.report.terms.entry(kind).or_insert(0) += 1;
        self.terms.push(term);
    }

    fn close<const N: usize, P: PartialEq>(&mut self, rules: RuleSet<'_, N, P>) {
        let (conflicts, missing) = rules.finish();
        self.report.conflicts.extend(conflicts);
        self.report.missing.extend(missing);
    }

    fn bonded_terms(&mut self, options: &AssignOptions) -> MolResult<()> {
        self.bonds()?;
        let angles = self.angles()?;
        let propers = self.propers(&angles)?;
        self.impropers()?;
        self.cmaps(&propers)?;
        let required = self
            .report
            .missing
            .iter()
            .filter(|entry| matches!(entry.kind, TermKind::Bond | TermKind::Angle))
            .collect::<Vec<_>>();
        if !required.is_empty() && !options.allow_missing {
            return Err(MolError::invalid(format!(
                "the force field has no parameters for {}",
                required
                    .iter()
                    .map(|entry| self.explain_missing(entry))
                    .collect::<Vec<_>>()
                    .join("; ")
            )));
        }
        Ok(())
    }

    fn explain_missing(&self, entry: &MissingParameters) -> String {
        let atoms = entry
            .atoms
            .iter()
            .map(|atom| format!("{atom} ({})", self.structure.atoms[*atom].name))
            .collect::<Vec<_>>()
            .join(", ");
        format!(
            "{} {} between atoms {atoms}{}",
            if entry.kind == TermKind::Bond {
                "bond"
            } else {
                "angle"
            },
            entry.types.join("-"),
            if entry.occurrences > 1 {
                format!(" and {} more place(s)", entry.occurrences - 1)
            } else {
                String::new()
            }
        )
    }

    fn bonds(&mut self) -> MolResult<()> {
        let force_field = self.force_field;
        let mut rules = RuleSet::new(
            self.table,
            TermKind::Bond,
            Priority::First,
            &force_field.bonds,
        );
        let bonds = self
            .structure
            .bonds
            .iter()
            .map(|bond| [bond.first.index(), bond.second.index()])
            .collect::<Vec<_>>();
        for bond in bonds {
            let atoms = self.ids(bond);
            self.topology.add_bond(atoms[0], atoms[1])?;
            let Some(choice) = rules.select(self.types(bond), bond) else {
                continue;
            };
            let rule = &force_field.bonds[choice.rule];
            self.push(
                TermKind::Bond,
                PotentialTerm::BondHarmonic {
                    atoms,
                    force_constant_kj_per_mol_nm2: rule.parameters.force_constant_kj_per_mol_nm2,
                    equilibrium: Length::new(rule.parameters.length_nm),
                    source: rule.source.to_string(),
                },
            );
        }
        self.close(rules);
        Ok(())
    }

    fn angles(&mut self) -> MolResult<Vec<[usize; 3]>> {
        let angles = angles(&self.adjacency);
        let force_field = self.force_field;
        let mut rules = RuleSet::new(
            self.table,
            TermKind::Angle,
            Priority::First,
            &force_field.angles,
        );
        let mut urey_bradley = RuleSet::new(
            self.table,
            TermKind::UreyBradley,
            Priority::First,
            &force_field.urey_bradley,
        );
        for angle in &angles {
            let atoms = self.ids(*angle);
            let types = self.types(*angle);
            self.topology.add_angle(atoms)?;
            if let Some(choice) = rules.select(types, *angle) {
                let rule = &force_field.angles[choice.rule];
                self.push(
                    TermKind::Angle,
                    PotentialTerm::AngleHarmonic {
                        atoms,
                        force_constant_kj_per_mol_rad2: rule
                            .parameters
                            .force_constant_kj_per_mol_rad2,
                        equilibrium: Angle::new(rule.parameters.angle_rad),
                        source: rule.source.to_string(),
                    },
                );
            }
            if let Some(choice) = urey_bradley.select(types, *angle) {
                let rule = &force_field.urey_bradley[choice.rule];
                self.push(
                    TermKind::UreyBradley,
                    PotentialTerm::UreyBradley {
                        atoms,
                        force_constant_kj_per_mol_nm2: rule
                            .parameters
                            .force_constant_kj_per_mol_nm2,
                        equilibrium: Length::new(rule.parameters.distance_nm),
                        source: rule.source.to_string(),
                    },
                );
            }
        }
        self.close(rules);
        // Most angles have no Urey-Bradley term, so only conflicts matter.
        self.report.conflicts.extend(urey_bradley.finish().0);
        Ok(angles)
    }

    fn periodic(
        &mut self,
        kind: TermKind,
        dihedral: DihedralKind,
        atoms: [AtomId; 4],
        components: &[TorsionComponent],
        source: &str,
    ) {
        for component in components {
            self.push(
                kind,
                PotentialTerm::DihedralPeriodic {
                    atoms,
                    kind: dihedral,
                    force_constant_kj_per_mol: component.force_constant_kj_per_mol,
                    periodicity: component.periodicity,
                    phase: Angle::new(component.phase_rad),
                    source: source.to_owned(),
                },
            );
        }
    }

    fn propers(&mut self, angles: &[[usize; 3]]) -> MolResult<Vec<[usize; 4]>> {
        let propers = propers(&self.adjacency, angles);
        let force_field = self.force_field;
        let mut rules = RuleSet::new(
            self.table,
            TermKind::ProperTorsion,
            Priority::SpecificFirst,
            &force_field.propers,
        );
        for proper in &propers {
            let atoms = self.ids(*proper);
            self.topology.add_dihedral(atoms, DihedralKind::Proper)?;
            let Some(choice) = rules.select(self.types(*proper), *proper) else {
                continue;
            };
            let rule = &force_field.propers[choice.rule];
            self.periodic(
                TermKind::ProperTorsion,
                DihedralKind::Proper,
                atoms,
                &rule.parameters.components,
                &rule.source.to_string(),
            );
        }
        self.close(rules);
        Ok(propers)
    }

    fn improper_atom(&self, atom: usize) -> ImproperAtom<'a> {
        let force_field = self.force_field;
        let parameters = &self.atoms[atom];
        let atom_type = &force_field.atom_types[parameters.atom_type];
        ImproperAtom {
            atom,
            atom_type: parameters.atom_type,
            residue: self.structure.atoms[atom]
                .residue
                .map_or(0, ResidueId::index),
            template_index: parameters.template_index,
            element: atom_type.element.as_deref(),
            mass_da: atom_type.mass_da,
        }
    }

    fn impropers(&mut self) -> MolResult<()> {
        let force_field = self.force_field;
        let mut periodic = RuleSet::new(
            self.table,
            TermKind::PeriodicImproper,
            Priority::SpecificFirst,
            &force_field.periodic_impropers,
        );
        let mut harmonic = RuleSet::new(
            self.table,
            TermKind::HarmonicImproper,
            Priority::SpecificFirst,
            &force_field.harmonic_impropers,
        );
        let mut known = HashSet::new();
        for center in 0..self.adjacency.len() {
            for [first, second, third] in triples(&self.adjacency[center]) {
                let atoms = [center, first, second, third].map(|atom| self.improper_atom(atom));
                if let Some((index, order)) = periodic.select_improper(atoms) {
                    let rule = &force_field.periodic_impropers[index];
                    let torsion = improper_atoms(
                        rule.parameters.order,
                        periodic.is_wildcard(index),
                        atoms[0],
                        order.map(|position| atoms[position]),
                    );
                    let [a, b, c, d] = torsion;
                    let torsions = if rule.parameters.order == crate::ImproperOrder::Smirnoff {
                        vec![[a, b, c, d], [a, c, d, b], [a, d, b, c]]
                    } else {
                        vec![torsion]
                    };
                    for torsion in torsions {
                        let ids = self.ids(torsion);
                        self.add_improper(&mut known, ids)?;
                        self.periodic(
                            TermKind::PeriodicImproper,
                            DihedralKind::Improper,
                            ids,
                            &rule.parameters.components,
                            &rule.source.to_string(),
                        );
                    }
                }
                if let Some((index, order)) = harmonic.select_improper(atoms) {
                    let rule = &force_field.harmonic_impropers[index];
                    let ids = self.ids(improper_atoms(
                        rule.parameters.order,
                        harmonic.is_wildcard(index),
                        atoms[0],
                        order.map(|position| atoms[position]),
                    ));
                    self.add_improper(&mut known, ids)?;
                    self.push(
                        TermKind::HarmonicImproper,
                        PotentialTerm::ImproperHarmonic {
                            atoms: ids,
                            force_constant_kj_per_mol_rad2: rule
                                .parameters
                                .force_constant_kj_per_mol_rad2,
                            equilibrium: Angle::new(rule.parameters.angle_rad),
                            source: rule.source.to_string(),
                        },
                    );
                }
            }
        }
        // Most centers need no improper term, so only conflicts matter.
        self.report.conflicts.extend(periodic.finish().0);
        self.report.conflicts.extend(harmonic.finish().0);
        Ok(())
    }

    fn add_improper(
        &mut self,
        known: &mut HashSet<[AtomId; 4]>,
        atoms: [AtomId; 4],
    ) -> MolResult<()> {
        let [a, b, c, d] = atoms;
        if known.insert(atoms.min([d, c, b, a])) {
            self.topology.add_dihedral(atoms, DihedralKind::Improper)?;
        }
        Ok(())
    }

    fn cmaps(&mut self, propers: &[[usize; 4]]) -> MolResult<()> {
        let force_field = self.force_field;
        if force_field.cmaps.is_empty() {
            return Ok(());
        }
        let mut chains = HashSet::new();
        for [a, b, c, d] in propers {
            for [first, second, third, fourth] in [[*a, *b, *c, *d], [*d, *c, *b, *a]] {
                for fifth in &self.adjacency[fourth] {
                    if ![first, second, third].contains(fifth) {
                        chains.insert(if first < *fifth {
                            [first, second, third, fourth, *fifth]
                        } else {
                            [*fifth, fourth, third, second, first]
                        });
                    }
                }
            }
        }
        let mut chains = chains.into_iter().collect::<Vec<_>>();
        chains.sort_unstable();
        let mut rules = RuleSet::new(
            self.table,
            TermKind::Cmap,
            Priority::SpecificFirst,
            &force_field.cmaps,
        );
        let mut grids = HashMap::new();
        for mut chain in chains {
            let Some(choice) = rules.select(self.types(chain), chain) else {
                continue;
            };
            // The first four atoms define phi, so the direction matters.
            if choice.reversed {
                chain.reverse();
            }
            let rule = &force_field.cmaps[choice.rule];
            let grid = rule.parameters.grid;
            let values = force_field.cmap_grids.get(grid).ok_or_else(|| {
                MolError::invalid(format!("{}: CMAP {grid} is not defined", rule.source))
            })?;
            let next = self.cmap_grids.len();
            let index = *grids.entry(grid).or_insert(next);
            if index == next {
                self.cmap_grids.push(values.clone());
            }
            let atoms = self.ids(chain);
            self.push(
                TermKind::Cmap,
                PotentialTerm::Cmap {
                    atoms,
                    grid: index,
                    source: rule.source.to_string(),
                },
            );
        }
        self.report.conflicts.extend(rules.finish().0);
        Ok(())
    }

    /// Adds the virtual sites and returns each with the atom whose exclusions it
    /// shares.
    fn virtual_sites(
        &mut self,
        residues: &[ResidueAtoms],
        chosen: &[Chosen],
    ) -> MolResult<Vec<(usize, usize)>> {
        let mut sites = Vec::new();
        for (residue, chosen) in residues.iter().zip(chosen) {
            if chosen.template.sites.is_empty() {
                continue;
            }
            let mut positions = vec![0; residue.atoms.len()];
            for (position, target) in chosen.matched.atoms.iter().enumerate() {
                positions[*target] = position;
            }
            let atom = |target: usize| residue.atoms[positions[target]];
            for site in &chosen.template.sites {
                self.topology.add_virtual_site_with_geometry(
                    atom(site.atom),
                    site.parents.iter().map(|parent| atom(*parent)).collect(),
                    site.geometry.clone(),
                )?;
                sites.push((atom(site.atom).index(), atom(site.exclude_with).index()));
            }
        }
        Ok(sites)
    }

    fn nonbonded(mut self, sites: &[(usize, usize)]) -> MolResult<Assignment> {
        let force_field = self.force_field;
        let mut used = Vec::new();
        let mut known = HashMap::new();
        let type_indexes = self
            .atoms
            .iter()
            .map(|atom| {
                *known.entry(atom.atom_type).or_insert_with(|| {
                    used.push((atom.atom_type, atom.lj.parameters));
                    used.len() - 1
                })
            })
            .collect::<Vec<_>>();
        let mut overrides = HashMap::new();
        for (high, (second, _)) in used.iter().enumerate() {
            for (low, (first, _)) in used.iter().take(high + 1).enumerate() {
                if let Some(pair) = self.nbfix(*first, *second)? {
                    overrides.insert(
                        (low, high),
                        LjParameters::new(Length::new(pair.sigma_nm), pair.epsilon_kj_per_mol),
                    );
                }
            }
        }
        let nonbonded = Nonbonded {
            charges_e: self.atoms.iter().map(|atom| atom.charge_e).collect(),
            type_indexes,
            types: used
                .iter()
                .map(|(_, own)| LjType {
                    sigma_nm: own.sigma_nm,
                    epsilon_kj_per_mol: own.epsilon_kj_per_mol,
                    sigma14_nm: own.sigma14_nm.unwrap_or(own.sigma_nm),
                    epsilon14_kj_per_mol: own
                        .epsilon14_kj_per_mol
                        .unwrap_or(own.epsilon_kj_per_mol),
                })
                .collect(),
            overrides,
            charge_scale_14: force_field.charge_scale_14,
            lj_scale_14: force_field
                .lj_table
                .as_ref()
                .map_or(force_field.lj_scale_14, |table| table.scale_14),
            source: "force-field atom types",
        };
        self.report.warnings.extend(force_field.warnings.clone());
        System {
            structure: self.structure,
            topology: self.topology,
            terms: self.terms,
            cmap_grids: self.cmap_grids,
            report: self.report,
        }
        .finish(&self.adjacency, sites, &nonbonded)
    }

    fn nbfix(&self, first: usize, second: usize) -> MolResult<Option<NbfixParameters>> {
        let Some(table) = &self.force_field.lj_table else {
            return Ok(None);
        };
        let fits = |rule: &&Rule<2, NbfixParameters>| {
            let [left, right] = &rule.selectors;
            (self.table.matches(left, first) && self.table.matches(right, second))
                || (self.table.matches(left, second) && self.table.matches(right, first))
        };
        let mut rules = table.nbfix.iter().filter(fits);
        let Some(rule) = rules.next() else {
            return Ok(None);
        };
        if let Some(other) = rules.next() {
            return Err(MolError::invalid(format!(
                "two Lennard-Jones pair overrides apply to {}-{}: {} and {}",
                self.table.name(first),
                self.table.name(second),
                rule.source,
                other.source
            )));
        }
        Ok(Some(rule.parameters))
    }
}
