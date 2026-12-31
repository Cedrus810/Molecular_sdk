#![allow(clippy::unwrap_used, clippy::expect_used)]

//! CMAP through slicing, merging, planning, and multi-grid conversion.

use std::path::{Path, PathBuf};

use molecular_sdk::{
    load_system, merge_systems, prepare_conversion, slice_system, write_prepared_system, AtomId,
    BoundaryPolicy, Cell, CmapGrid, ConversionOptions, ConversionPolicy, GromacsMethod,
    LoadedSystem, LossKind, MergeOptions, Periodicity, PotentialTerm, SliceOptions, SystemFormat,
    SystemLoadOptions,
};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/amber")
        .join(name)
}

fn dipeptide() -> LoadedSystem {
    load_system(
        &fixture("ff19sb-ala.prmtop"),
        Some(&fixture("ff19sb-ala.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap()
}

/// A second dipeptide 2 nm away whose grid differs from the first.
fn shifted_dipeptide() -> LoadedSystem {
    let mut system = dipeptide();
    for value in &mut system.hamiltonian.cmap_grids[0].energies_kj_per_mol {
        *value += 1.0;
    }
    let frame = system.coordinates.as_mut().unwrap();
    let positions = frame.positions().iter().map(|value| value + 2.0).collect();
    frame.set_positions(positions).unwrap();
    system
}

fn cmaps(system: &LoadedSystem) -> Vec<([usize; 5], usize)> {
    system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::Cmap { atoms, grid, .. } => {
                Some((atoms.map(|atom| atom.index()), *grid))
            }
            _ => None,
        })
        .collect()
}

fn atom_range(range: std::ops::Range<u32>) -> Vec<AtomId> {
    range.map(AtomId::from_raw).collect()
}

fn policy() -> ConversionPolicy {
    ConversionPolicy::default().allow_losses([
        LossKind::StructuralMetadata,
        LossKind::BondOrders,
        LossKind::DihedralKind,
        LossKind::CoordinateMetadata,
        LossKind::RunSettings,
    ])
}

#[test]
fn merge_offsets_grids_and_slice_restores_each_part() {
    let (first, second) = (dipeptide(), shifted_dipeptide());
    let (merged, _) =
        merge_systems(&[first.clone(), second.clone()], &MergeOptions::default()).unwrap();
    assert_eq!(merged.hamiltonian.cmap_grids.len(), 2);
    assert_eq!(
        cmaps(&merged),
        vec![([4, 6, 8, 14, 16], 0), ([26, 28, 30, 36, 38], 1)]
    );
    for (range, source) in [(0..22, &first), (22..44, &second)] {
        let (part, report) =
            slice_system(&merged, &atom_range(range), SliceOptions::default()).unwrap();
        assert_eq!(cmaps(&part), vec![([4, 6, 8, 14, 16], 0)]);
        assert_eq!(part.hamiltonian.cmap_grids, source.hamiltonian.cmap_grids);
        assert_eq!(report.dropped.cmap_terms, 1);
        let energy = |system: &LoadedSystem| {
            let positions = system.coordinates.as_ref().unwrap().positions();
            system
                .hamiltonian
                .evaluate_reference(positions)
                .unwrap()
                .energy_kj_per_mol
        };
        assert!((energy(&part) - energy(source)).abs() < 1.0e-9);
    }
}

#[test]
fn slicing_through_a_cmap_needs_permission_and_drops_the_grid() {
    let system = dipeptide();
    let atoms = atom_range(0..16);
    assert!(slice_system(&system, &atoms, SliceOptions::default()).is_err());
    let (part, report) = slice_system(
        &system,
        &atoms,
        SliceOptions {
            boundary: BoundaryPolicy::DropCrossingTerms,
        },
    )
    .unwrap();
    assert!(cmaps(&part).is_empty());
    assert!(part.hamiltonian.cmap_grids.is_empty());
    assert_eq!(report.dropped.cmap_terms, 1);
}

#[test]
fn gromacs_keeps_different_grids_apart() {
    let (mut merged, _) = merge_systems(
        &[dipeptide(), shifted_dipeptide()],
        &MergeOptions::default(),
    )
    .unwrap();
    let cell = Cell::orthogonal([5.0; 3], [Periodicity::Periodic; 3]).unwrap();
    merged.cell = Some(cell);
    merged
        .coordinates
        .as_mut()
        .unwrap()
        .set_cell(Some(cell))
        .unwrap();
    let grids = merged.hamiltonian.cmap_grids.clone();
    let prepared = prepare_conversion(
        merged,
        SystemFormat::GromacsTopology,
        &ConversionOptions {
            policy: policy(),
            gromacs_method: Some(GromacsMethod::Cutoff),
            cutoff_nm: Some(1.0),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(prepared.plan.execution_ready, "{:?}", prepared.plan);
    assert_eq!(prepared.plan.summary.cmap_terms, 2);
    let temp = tempfile::tempdir().unwrap();
    let [top, gro, mdp] = ["out.top", "out.gro", "out.mdp"].map(|name| temp.path().join(name));
    write_prepared_system(&prepared, &top, Some(&gro), Some(&mdp)).unwrap();
    let reread = load_system(
        &top,
        Some(&gro),
        &SystemLoadOptions {
            mdp: Some(mdp),
            ..SystemLoadOptions::default()
        },
    )
    .unwrap();
    let terms = cmaps(&reread);
    assert_eq!(
        terms.iter().map(|(atoms, _)| *atoms).collect::<Vec<_>>(),
        vec![[4, 6, 8, 14, 16], [26, 28, 30, 36, 38]]
    );
    for ((_, grid), expected) in terms.iter().zip(&grids) {
        let actual = &reread.hamiltonian.cmap_grids[*grid].energies_kj_per_mol;
        for (actual, expected) in actual.iter().zip(&expected.energies_kj_per_mol) {
            assert!((actual - expected).abs() < 1.0e-9);
        }
    }
}

#[test]
fn only_the_openmm_plan_blocks_an_odd_grid() {
    let mut system = dipeptide();
    system.hamiltonian.cmap_grids[0] = CmapGrid::new(5, vec![0.5; 25]).unwrap();
    for (target, blocked) in [
        (SystemFormat::OpenMmSystemXml, true),
        (SystemFormat::AmberPrmtopInpcrd, false),
    ] {
        let prepared = prepare_conversion(
            system.clone(),
            target,
            &ConversionOptions {
                policy: policy(),
                coordinates_preserved_separately: true,
                ..ConversionOptions::default()
            },
        )
        .unwrap();
        let found = prepared
            .plan
            .blockers
            .iter()
            .any(|issue| issue.code == "unsupported_cmap_resolution");
        assert_eq!(found, blocked, "{target:?}");
    }
}
