//! Slicing and merging of loaded engine systems.

use std::collections::HashSet;

use mol_convert::SystemFormat;
use mol_core::{AtomId, MolError, MolResult, Structure};
use mol_ops::{
    MergeInput, MergeOptions, MergeReport, SliceInput, SliceOptions, SliceReport, SystemMerger,
    SystemSlicer,
};

use crate::convert::LoadedSystem;

/// prmtop has no chain names; the reader numbers its chains by position, so the
/// labels are rebuilt when an edit changed the positions.
fn relabel_amber_chains(source: SystemFormat, structure: &mut Structure) {
    if source != SystemFormat::AmberPrmtopInpcrd {
        return;
    }
    let mut names = HashSet::new();
    let consistent = structure.chains.iter().enumerate().all(|(index, chain)| {
        chain.source_id.as_deref() == Some(format!("amber-{index}-{}", chain.name).as_str())
            && names.insert(chain.name.as_str())
    });
    if consistent {
        return;
    }
    for (index, chain) in structure.chains.iter_mut().enumerate() {
        chain.name = format!("C{}", index + 1);
        chain.source_id = Some(format!("amber-{index}-{}", chain.name));
    }
}

/// Keeps the listed atoms of a loaded system.
///
/// Atoms are renumbered 1..N, as engine topologies require. The report maps
/// them back to the source.
pub fn slice_system(
    system: &LoadedSystem,
    atoms: &[AtomId],
    options: SliceOptions,
) -> MolResult<(LoadedSystem, SliceReport)> {
    let result = SystemSlicer::slice(
        &SliceInput {
            structure: &system.structure,
            topology: &system.topology,
            hamiltonian: &system.hamiltonian,
            cell: system.cell,
            frame: system.coordinates.as_ref(),
        },
        atoms,
        options,
    )?;
    let mut structure = result.system.structure;
    for (index, atom) in structure.atoms.iter_mut().enumerate() {
        atom.source_number = Some(
            u32::try_from(index + 1)
                .map_err(|_| MolError::invalid("too many atoms to renumber"))?,
        );
    }
    relabel_amber_chains(system.source, &mut structure);
    Ok((
        LoadedSystem {
            source: system.source,
            structure,
            topology: result.system.topology,
            hamiltonian: result.system.hamiltonian,
            cell: result.system.cell,
            coordinates: result.system.frame,
            warnings: system.warnings.clone(),
        },
        result.report,
    ))
}

/// Merges loaded systems in order.
///
/// The result is treated as a system of the first input's format when its
/// conversion is planned.
pub fn merge_systems(
    systems: &[LoadedSystem],
    options: &MergeOptions,
) -> MolResult<(LoadedSystem, MergeReport)> {
    let inputs = systems
        .iter()
        .map(|system| MergeInput {
            structure: &system.structure,
            topology: &system.topology,
            hamiltonian: &system.hamiltonian,
            cell: system.cell,
            frame: system.coordinates.as_ref(),
        })
        .collect::<Vec<_>>();
    let result = SystemMerger::merge(&inputs, options)?;
    let source = systems
        .first()
        .map(|system| system.source)
        .ok_or_else(|| MolError::invalid("merging requires at least one system"))?;
    let mut warnings = Vec::new();
    for (index, system) in systems.iter().enumerate() {
        warnings.extend(
            system
                .warnings
                .iter()
                .map(|warning| format!("input {index}: {warning}")),
        );
    }
    warnings.extend(result.report.warnings.iter().cloned());
    let mut structure = result.system.structure;
    if systems.iter().all(|system| system.source == source) {
        relabel_amber_chains(source, &mut structure);
    }
    Ok((
        LoadedSystem {
            source,
            structure,
            topology: result.system.topology,
            hamiltonian: result.system.hamiltonian,
            cell: result.system.cell,
            coordinates: result.system.frame,
            warnings,
        },
        result.report,
    ))
}
