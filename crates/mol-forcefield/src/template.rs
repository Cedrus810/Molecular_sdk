//! Choice of a residue template for every residue.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use mol_core::{AtomId, MolError, MolResult, ResidueId, Structure};

use crate::graph::{Match, ResidueGraph};
use crate::model::{ForceField, PatchAtom, ResidueTemplate};
use crate::patch::{apply, single_residue_variants};

type Signature = Vec<(Option<String>, usize)>;

/// Residue of the structure with its bonds.
pub(crate) struct ResidueAtoms {
    pub id: ResidueId,
    pub atoms: Vec<AtomId>,
    pub graph: ResidueGraph,
}

/// Template chosen for a residue. `matched.atoms[i]` is the template atom of the
/// residue's atom `i`.
pub(crate) struct Chosen {
    pub template: ResidueTemplate,
    pub matched: Match,
    /// Names of every template that fits.
    pub candidates: Vec<String>,
}

pub(crate) fn residues(
    structure: &Structure,
    adjacency: &[Vec<usize>],
) -> MolResult<Vec<ResidueAtoms>> {
    let mut members = vec![Vec::new(); structure.residues.len()];
    let mut local = vec![0; structure.atoms.len()];
    for atom in &structure.atoms {
        let residue = atom.residue.ok_or_else(|| {
            MolError::invalid(format!(
                "atom {} ({}) belongs to no residue; templates are matched per residue",
                atom.id.index(),
                atom.name
            ))
        })?;
        local[atom.id.index()] = members[residue.index()].len();
        members[residue.index()].push(atom.id);
    }
    Ok(members
        .into_iter()
        .enumerate()
        .filter(|(_, atoms)| !atoms.is_empty())
        .map(|(index, atoms)| {
            let mut graph = ResidueGraph::default();
            for id in &atoms {
                let atom = &structure.atoms[id.index()];
                graph.names.push(atom.name.clone());
                graph.elements.push(
                    atom.element
                        .as_ref()
                        .filter(|_| atom.mass.is_none_or(|mass| mass.as_da() > 0.0))
                        .map(|element| element.to_ascii_uppercase()),
                );
                let (inside, outside) =
                    adjacency[id.index()]
                        .iter()
                        .partition::<Vec<usize>, _>(|other| {
                            structure.atoms[**other].residue == atom.residue
                        });
                graph
                    .neighbors
                    .push(inside.into_iter().map(|other| local[other]).collect());
                graph.external.push(outside.len());
            }
            ResidueAtoms {
                id: structure.residues[index].id,
                atoms,
                graph,
            }
        })
        .collect())
}

fn template_graph(force_field: &ForceField, template: &ResidueTemplate) -> ResidueGraph {
    let mut graph = ResidueGraph {
        names: template
            .atoms
            .iter()
            .map(|atom| atom.name.clone())
            .collect(),
        elements: template
            .atoms
            .iter()
            .map(|atom| {
                force_field
                    .atom_type(&atom.atom_type)
                    .and_then(|atom_type| atom_type.element.as_ref())
                    .map(|element| element.to_ascii_uppercase())
            })
            .collect(),
        neighbors: vec![Vec::new(); template.atoms.len()],
        external: vec![0; template.atoms.len()],
    };
    for [first, second] in &template.bonds {
        graph.neighbors[*first].push(*second);
        graph.neighbors[*second].push(*first);
    }
    for atom in &template.external_bonds {
        graph.external[*atom] += 1;
    }
    graph
}

struct Entry {
    template: ResidueTemplate,
    /// Name before patches.
    base: String,
    graph: ResidueGraph,
}

/// Templates grouped by element counts.
struct Library {
    entries: Vec<Entry>,
    by_signature: HashMap<Signature, Vec<usize>>,
}

impl Library {
    fn new(
        force_field: &ForceField,
        templates: impl IntoIterator<Item = (String, ResidueTemplate)>,
    ) -> Self {
        let mut library = Self {
            entries: Vec::new(),
            by_signature: HashMap::new(),
        };
        for (base, template) in templates {
            let graph = template_graph(force_field, &template);
            library
                .by_signature
                .entry(graph.signature())
                .or_default()
                .push(library.entries.len());
            library.entries.push(Entry {
                template,
                base,
                graph,
            });
        }
        library
    }

    fn matches(&self, graph: &ResidueGraph) -> Vec<(&Entry, Match)> {
        self.by_signature
            .get(&graph.signature())
            .into_iter()
            .flatten()
            .filter_map(|index| {
                let entry = &self.entries[*index];
                graph
                    .match_template(&entry.graph)
                    .map(|matched| (entry, matched))
            })
            .collect()
    }
}

/// Whether two templates give every residue atom the same type and charge, and
/// the residue the same virtual sites.
fn equivalent(first: (&ResidueTemplate, &Match), second: (&ResidueTemplate, &Match)) -> bool {
    let same_atoms = first
        .1
        .atoms
        .iter()
        .zip(&second.1.atoms)
        .all(|(left, right)| {
            let (left, right) = (&first.0.atoms[*left], &second.0.atoms[*right]);
            left.atom_type == right.atom_type && left.charge_e == right.charge_e
        });
    same_atoms && first.0.sites == second.0.sites
}

fn choose(
    structure: &Structure,
    residue: &ResidueAtoms,
    matches: Vec<(&Entry, Match)>,
) -> MolResult<Option<Chosen>> {
    let Some((first, first_match)) = matches.first() else {
        return Ok(None);
    };
    let candidates = matches
        .iter()
        .map(|(entry, _)| entry.template.name.clone())
        .collect::<Vec<_>>();
    let all_equivalent = |list: &[&(&Entry, Match)]| {
        list.iter().all(|(entry, matched)| {
            equivalent(
                (&list[0].0.template, &list[0].1),
                (&entry.template, matched),
            )
        })
    };
    let chosen = if all_equivalent(&matches.iter().collect::<Vec<_>>()) {
        (*first, first_match)
    } else {
        let name = &structure.residues[residue.id.index()].name;
        let named = matches
            .iter()
            .filter(|(entry, _)| entry.base == *name)
            .collect::<Vec<_>>();
        if named.is_empty() || !all_equivalent(&named) {
            return Err(MolError::invalid(format!(
                "{} fits several templates with different parameters: {}; choose one explicitly",
                describe(structure, residue.id),
                matches
                    .iter()
                    .map(|(entry, _)| format!(
                        "{} ({})",
                        entry.template.name, entry.template.source
                    ))
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
        (named[0].0, &named[0].1)
    };
    Ok(Some(Chosen {
        template: chosen.0.template.clone(),
        matched: chosen.1.clone(),
        candidates,
    }))
}

pub(crate) fn describe(structure: &Structure, id: ResidueId) -> String {
    let residue = &structure.residues[id.index()];
    let number = residue
        .source_number
        .map_or_else(|| "?".to_owned(), |number| number.to_string());
    let chain = residue
        .chain
        .map(|chain| structure.chains[chain.index()].name.as_str())
        .filter(|name| !name.trim().is_empty())
        .map_or_else(String::new, |name| format!(" of chain {name}"));
    format!(
        "residue {} {number}{chain} (index {})",
        residue.name,
        id.index()
    )
}

/// Chooses a template for every residue, in the order of `residues`.
pub(crate) fn choose_templates(
    force_field: &ForceField,
    structure: &Structure,
    residues: &[ResidueAtoms],
    requested: &BTreeMap<ResidueId, String>,
) -> MolResult<Vec<Chosen>> {
    for id in requested.keys() {
        if !residues.iter().any(|residue| residue.id == *id) {
            return Err(MolError::invalid(format!(
                "a template was requested for residue index {}, which has no atoms",
                id.index()
            )));
        }
    }
    let plain = Library::new(
        force_field,
        force_field
            .templates
            .iter()
            .map(|template| (template.name.clone(), template.clone())),
    );
    let mut chosen = Vec::with_capacity(residues.len());
    for residue in residues {
        chosen.push(match requested.get(&residue.id) {
            Some(name) => Some(requested_template(force_field, structure, residue, name)?),
            None => choose(structure, residue, plain.matches(&residue.graph))?,
        });
    }

    let unmatched = |chosen: &[Option<Chosen>]| {
        (0..residues.len())
            .filter(|index| chosen[*index].is_none())
            .collect::<Vec<_>>()
    };
    if !force_field.patches.is_empty() && !unmatched(&chosen).is_empty() {
        let patched = Library::new(force_field, single_residue_variants(force_field));
        for index in unmatched(&chosen) {
            let residue = &residues[index];
            chosen[index] = choose(structure, residue, patched.matches(&residue.graph))?;
        }
        let left = unmatched(&chosen);
        if !left.is_empty() {
            match_pairs(
                force_field,
                structure,
                residues,
                &left,
                &patched,
                &mut chosen,
            )?;
        }
    }

    let left = unmatched(&chosen);
    if !left.is_empty() {
        const LISTED: usize = 10;
        let mut messages = left
            .iter()
            .take(LISTED)
            .map(|index| explain_mismatch(force_field, structure, &residues[*index], &plain))
            .collect::<Vec<_>>();
        if left.len() > LISTED {
            messages.push(format!("and {} more residue(s)", left.len() - LISTED));
        }
        return Err(MolError::invalid(format!(
            "no template fits {} residue(s): {}",
            left.len(),
            messages.join("; ")
        )));
    }
    Ok(chosen.into_iter().flatten().collect())
}

fn requested_template(
    force_field: &ForceField,
    structure: &Structure,
    residue: &ResidueAtoms,
    name: &str,
) -> MolResult<Chosen> {
    let template = force_field
        .template(name)
        .cloned()
        .or_else(|| {
            single_residue_variants(force_field)
                .into_iter()
                .map(|(_, template)| template)
                .find(|template| template.name == name)
        })
        .ok_or_else(|| {
            MolError::invalid(format!("the force field has no residue template {name}"))
        })?;
    let matched = residue
        .graph
        .match_template(&template_graph(force_field, &template))
        .ok_or_else(|| {
            MolError::invalid(format!(
                "the requested template {name} ({}) does not fit {}",
                template.source,
                describe(structure, residue.id)
            ))
        })?;
    Ok(Chosen {
        candidates: vec![template.name.clone()],
        template,
        matched,
    })
}

/// Applies two-residue patches, such as a disulfide bridge, to bonded residues
/// that fit nothing on their own.
fn match_pairs(
    force_field: &ForceField,
    structure: &Structure,
    residues: &[ResidueAtoms],
    left: &[usize],
    patched: &Library,
    chosen: &mut [Option<Chosen>],
) -> MolResult<()> {
    let position = residues
        .iter()
        .enumerate()
        .map(|(index, residue)| (residue.id, index))
        .collect::<HashMap<_, _>>();
    let open = left.iter().copied().collect::<BTreeSet<_>>();
    let mut pairs = BTreeSet::new();
    let mut bonded = BTreeSet::new();
    for bond in &structure.bonds {
        bonded.insert([bond.first.min(bond.second), bond.first.max(bond.second)]);
        let ends = [bond.first, bond.second].map(|atom| {
            structure.atoms[atom.index()]
                .residue
                .and_then(|residue| position.get(&residue).copied())
        });
        if let [Some(first), Some(second)] = ends {
            if first != second && open.contains(&first) && open.contains(&second) {
                pairs.insert((first.min(second), first.max(second)));
            }
        }
    }
    let base_templates = |patch: &str, place: usize| {
        let names = force_field
            .allowed_patches
            .iter()
            .filter(|(_, patches)| {
                patches
                    .iter()
                    .any(|(name, index)| name == patch && *index == place)
            })
            .map(|(name, _)| name.as_str())
            .collect::<BTreeSet<_>>();
        force_field
            .templates
            .iter()
            .filter(|template| names.contains(template.name.as_str()))
            .map(|template| (template.name.clone(), template.clone()))
            .chain(
                patched
                    .entries
                    .iter()
                    .filter(|entry| names.contains(entry.base.as_str()))
                    .map(|entry| (entry.base.clone(), entry.template.clone())),
            )
            .collect::<Vec<_>>()
    };
    for patch in &force_field.patches {
        if patch.residue_count != 2 {
            continue;
        }
        let sides = [
            base_templates(&patch.name, 0),
            base_templates(&patch.name, 1),
        ];
        // Each side of a patch changes only its own template, so the sides can
        // be built and matched separately.
        let libraries = [0, 1].map(|place| {
            Library::new(
                force_field,
                sides[place].iter().filter_map(|(base, template)| {
                    apply(patch, place, template).map(|template| (base.clone(), template))
                }),
            )
        });
        for (first, second) in &pairs {
            if chosen[*first].is_some() || chosen[*second].is_some() {
                continue;
            }
            for sides in [[*first, *second], [*second, *first]] {
                let side = |place: usize| {
                    let residue = &residues[sides[place]];
                    choose(structure, residue, libraries[place].matches(&residue.graph))
                };
                let (Some(zero), Some(one)) = (side(0)?, side(1)?) else {
                    continue;
                };
                // The residues may touch elsewhere, as neighboring cysteines
                // with separate bridges do.
                let atom = |end: &PatchAtom| {
                    let choice = [&zero, &one][end.residue];
                    let target = choice.template.atom_index(&end.name)?;
                    let position = choice.matched.atoms.iter().position(|at| *at == target)?;
                    Some(residues[sides[end.residue]].atoms[position])
                };
                let joined = patch
                    .added_bonds
                    .iter()
                    .filter(|[left, right]| left.residue != right.residue)
                    .all(|[left, right]| match (atom(left), atom(right)) {
                        (Some(left), Some(right)) => {
                            bonded.contains(&[left.min(right), left.max(right)])
                        }
                        _ => false,
                    });
                if joined {
                    chosen[sides[0]] = Some(zero);
                    chosen[sides[1]] = Some(one);
                    break;
                }
            }
        }
    }
    Ok(())
}

/// Compares a residue with the template of its name, or with the closest one.
fn explain_mismatch(
    force_field: &ForceField,
    structure: &Structure,
    residue: &ResidueAtoms,
    library: &Library,
) -> String {
    let counts = |graph: &ResidueGraph| {
        graph
            .signature()
            .into_iter()
            .map(|(element, count)| {
                (
                    element.unwrap_or_else(|| "extra particle".to_owned()),
                    count,
                )
            })
            .collect::<BTreeMap<_, _>>()
    };
    let own = counts(&residue.graph);
    let difference = |entry: &Entry| {
        let other = counts(&entry.graph);
        own.keys()
            .chain(other.keys())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .filter_map(|element| {
                let change = own.get(element).copied().unwrap_or(0) as i64
                    - other.get(element).copied().unwrap_or(0) as i64;
                (change != 0).then(|| (element.clone(), change))
            })
            .collect::<Vec<_>>()
    };
    let name = &structure.residues[residue.id.index()].name;
    let label = describe(structure, residue.id);
    let Some(closest) = library.entries.iter().min_by_key(|entry| {
        (
            entry.base != *name,
            difference(entry)
                .iter()
                .map(|(_, change)| change.abs())
                .sum::<i64>(),
        )
    }) else {
        return format!("{label}: the force field has no residue templates");
    };
    let changes = difference(closest);
    let reason = if changes.is_empty() {
        let external = |graph: &ResidueGraph| graph.external.iter().sum::<usize>();
        let bonds = |graph: &ResidueGraph| graph.neighbors.iter().map(Vec::len).sum::<usize>() / 2;
        format!(
            "same elements but different bonding ({} bond(s) inside and {} to other residues, template has {} and {})",
            bonds(&residue.graph),
            external(&residue.graph),
            bonds(&closest.graph),
            external(&closest.graph)
        )
    } else {
        changes
            .iter()
            .map(|(element, change)| {
                format!(
                    "{} {} {element}",
                    if *change > 0 { "has" } else { "lacks" },
                    change.abs()
                ) + if *change > 0 { " too many" } else { "" }
            })
            .collect::<Vec<_>>()
            .join(", ")
    };
    let patches = if force_field.patches.is_empty() {
        ""
    } else {
        ", and no patch makes it fit"
    };
    format!(
        "{label}: closest template {} ({}): {reason}{patches}",
        closest.template.name, closest.template.source
    )
}
