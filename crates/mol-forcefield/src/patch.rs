//! Patches: templates derived from other templates.

use std::collections::BTreeSet;

use crate::model::{ForceField, Patch, PatchAtom, ResidueTemplate};

/// Applies one side of a patch. Returns `None` when the patch does not fit, for
/// example because another patch already removed an atom it changes.
pub(crate) fn apply(
    patch: &Patch,
    place: usize,
    template: &ResidueTemplate,
) -> Option<ResidueTemplate> {
    let here = |atom: &PatchAtom| atom.residue == place;
    let removed = |name: &str| {
        patch
            .removed
            .iter()
            .any(|atom| here(atom) && atom.name == name)
    };
    let mut atoms = template
        .atoms
        .iter()
        .filter(|atom| !removed(&atom.name))
        .cloned()
        .collect::<Vec<_>>();
    for (_, added) in patch.added.iter().filter(|(residue, _)| *residue == place) {
        if atoms.iter().any(|atom| atom.name == added.name) {
            return None;
        }
        atoms.push(added.clone());
    }
    for (_, changed) in patch
        .changed
        .iter()
        .filter(|(residue, _)| *residue == place)
    {
        *atoms.iter_mut().find(|atom| atom.name == changed.name)? = changed.clone();
    }
    let index = |name: &str| atoms.iter().position(|atom| atom.name == name);
    // Atoms that survive keep their bonds; `None` marks removed atoms.
    let moved = template
        .atoms
        .iter()
        .map(|atom| index(&atom.name).filter(|_| !removed(&atom.name)))
        .collect::<Vec<_>>();

    let cut = |first: usize, second: usize| {
        let names = [
            template.atoms[first].name.as_str(),
            template.atoms[second].name.as_str(),
        ];
        patch.removed_bonds.iter().any(|[left, right]| {
            here(left)
                && here(right)
                && (names == [left.name.as_str(), right.name.as_str()]
                    || names == [right.name.as_str(), left.name.as_str()])
        })
    };
    let mut bonds = template
        .bonds
        .iter()
        .filter(|[first, second]| !cut(*first, *second))
        .filter_map(|[first, second]| Some([moved[*first]?, moved[*second]?]))
        .collect::<Vec<_>>();
    let mut external_bonds = template
        .external_bonds
        .iter()
        .filter(|atom| {
            !patch
                .removed_external_bonds
                .iter()
                .any(|removed| here(removed) && removed.name == template.atoms[**atom].name)
        })
        .filter_map(|atom| moved[*atom])
        .collect::<Vec<_>>();
    for [first, second] in &patch.added_bonds {
        match (here(first), here(second)) {
            (true, true) => bonds.push([index(&first.name)?, index(&second.name)?]),
            (true, false) => external_bonds.push(index(&first.name)?),
            (false, true) => external_bonds.push(index(&second.name)?),
            (false, false) => {}
        }
    }
    for atom in patch.added_external_bonds.iter().filter(|atom| here(atom)) {
        external_bonds.push(index(&atom.name)?);
    }
    let sites = template
        .sites
        .iter()
        .filter_map(|site| {
            let mut site = site.clone();
            site.atom = moved[site.atom]?;
            site.exclude_with = moved[site.exclude_with]?;
            for parent in &mut site.parents {
                *parent = moved[*parent]?;
            }
            Some(site)
        })
        .collect();
    let mut patches = template.patches.clone();
    patches.push(patch.name.clone());
    Some(ResidueTemplate {
        name: format!("{}-{}", template.name, patch.name),
        override_level: template.override_level,
        atoms,
        bonds,
        external_bonds,
        sites,
        patches,
        source: template.source.clone(),
    })
}

/// Every combination of one-residue patches on every template that allows them,
/// paired with the name of the original template.
pub(crate) fn single_residue_variants(force_field: &ForceField) -> Vec<(String, ResidueTemplate)> {
    let mut variants = Vec::new();
    for template in &force_field.templates {
        let Some(allowed) = force_field.allowed_patches.get(&template.name) else {
            continue;
        };
        let patches = force_field
            .patches
            .iter()
            .filter(|patch| {
                patch.residue_count == 1 && allowed.iter().any(|(name, _)| *name == patch.name)
            })
            .collect::<Vec<_>>();
        extend(
            template,
            &patches,
            &BTreeSet::new(),
            &template.name,
            &mut variants,
        );
    }
    variants
}

/// Patches that alter the same atom exclude each other.
fn extend<'a>(
    template: &ResidueTemplate,
    patches: &[&'a Patch],
    altered: &BTreeSet<&'a str>,
    base: &str,
    variants: &mut Vec<(String, ResidueTemplate)>,
) {
    for (index, patch) in patches.iter().enumerate() {
        if patch.altered().any(|name| altered.contains(name)) {
            continue;
        }
        let Some(patched) = apply(patch, 0, template) else {
            continue;
        };
        let altered = altered
            .iter()
            .copied()
            .chain(patch.altered())
            .collect::<BTreeSet<_>>();
        extend(&patched, &patches[index + 1..], &altered, base, variants);
        variants.push((base.to_owned(), patched));
    }
}
