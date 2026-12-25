#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, Length, NewAtom, Structure};
use mol_model::{
    AngleTermId, BondTermId, ConstraintId, DihedralKind, DihedralTermId, ExceptionPairId,
    ExclusionId, Topology, VirtualSiteId,
};

fn structure(atom_count: usize) -> Structure {
    let mut structure = Structure::new();
    for index in 0..atom_count {
        structure
            .add_atom(NewAtom::new(format!("A{index}")))
            .unwrap();
    }
    structure
}

fn atoms(count: usize) -> Vec<AtomId> {
    (0..count)
        .map(|index| AtomId::from_raw(u32::try_from(index).unwrap()))
        .collect()
}

fn complete_topology() -> Topology {
    let atom = atoms(7);
    let mut topology = Topology::new();
    topology.add_bond(atom[0], atom[1]).unwrap();
    topology.add_bond(atom[1], atom[2]).unwrap();
    topology.add_bond(atom[2], atom[3]).unwrap();
    topology.add_bond(atom[4], atom[5]).unwrap();
    topology.add_angle([atom[0], atom[1], atom[2]]).unwrap();
    topology.add_angle([atom[1], atom[2], atom[3]]).unwrap();
    topology
        .add_dihedral([atom[0], atom[1], atom[2], atom[3]], DihedralKind::Proper)
        .unwrap();
    topology.add_exclusion(atom[0], atom[2]).unwrap();
    topology.add_exclusion(atom[1], atom[3]).unwrap();
    topology.add_exception(atom[0], atom[3], 0.5, 0.75).unwrap();
    topology
        .add_constraint(atom[4], atom[5], Length::new(0.15))
        .unwrap();
    topology
        .add_virtual_site(atom[6], vec![atom[4], atom[5]])
        .unwrap();
    topology
}

#[test]
fn validates_complete_topology_across_two_molecules() {
    let structure = structure(7);
    let topology = complete_topology();
    assert!(topology.validate(&structure).is_ok());
    assert_eq!(topology.bonds[0].id, BondTermId::from_raw(0));
    assert_eq!(topology.angles[0].id, AngleTermId::from_raw(0));
    assert_eq!(topology.dihedrals[0].id, DihedralTermId::from_raw(0));
    assert_eq!(topology.exclusions[0].id, ExclusionId::from_raw(0));
    assert_eq!(topology.exceptions[0].id, ExceptionPairId::from_raw(0));
    assert_eq!(topology.constraints[0].id, ConstraintId::from_raw(0));
    assert_eq!(topology.virtual_sites[0].id, VirtualSiteId::from_raw(0));
}

#[test]
fn builders_reject_reversed_duplicates_and_invalid_parameters() {
    let atom = atoms(7);
    let mut topology = complete_topology();
    assert!(topology.add_bond(atom[1], atom[0]).is_err());
    assert!(topology.add_angle([atom[2], atom[1], atom[0]]).is_err());
    assert!(topology
        .add_dihedral([atom[3], atom[2], atom[1], atom[0]], DihedralKind::Proper,)
        .is_err());
    assert!(topology
        .add_dihedral([atom[0], atom[1], atom[2], atom[3]], DihedralKind::Proper,)
        .is_err());
    assert!(topology.add_exclusion(atom[2], atom[0]).is_err());
    assert!(topology.add_exception(atom[3], atom[0], 0.5, 0.75).is_err());
    assert!(topology
        .add_constraint(atom[5], atom[4], Length::new(0.15))
        .is_err());
    assert!(topology.add_bond(atom[0], atom[0]).is_err());
    assert!(topology.add_angle([atom[0], atom[0], atom[1]]).is_err());
    assert!(topology
        .add_dihedral([atom[0], atom[1], atom[2], atom[2]], DihedralKind::Improper)
        .is_err());
    assert!(topology.add_exclusion(atom[0], atom[0]).is_err());
    assert!(topology
        .add_exception(atom[0], atom[1], f64::NAN, 1.0)
        .is_err());
    assert!(topology
        .add_constraint(atom[0], atom[1], Length::new(0.0))
        .is_err());
    assert!(topology
        .add_virtual_site(atom[6], vec![atom[6], atom[4]])
        .is_err());
    assert!(topology
        .add_virtual_site(atom[6], vec![atom[4], atom[4]])
        .is_err());
    assert!(topology.add_virtual_site(atom[6], vec![atom[0]]).is_err());
}

#[test]
fn validate_rejects_mismatched_ids_and_out_of_bounds_references() {
    let structure = structure(7);
    let mut topology = complete_topology();
    topology.bonds[0].id = BondTermId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.angles[0].id = AngleTermId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.dihedrals[0].id = DihedralTermId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.exclusions[0].id = ExclusionId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.exceptions[0].id = ExceptionPairId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.constraints[0].id = ConstraintId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.virtual_sites[0].id = VirtualSiteId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.bonds[0].atoms[1] = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.angles[0].atoms[2] = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.dihedrals[0].atoms[3] = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.exclusions[0].second = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.exceptions[0].second = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.constraints[0].atoms[1] = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    topology.virtual_sites[0].parents[0] = AtomId::from_raw(99);
    assert!(topology.validate(&structure).is_err());
}

#[test]
fn validate_rejects_duplicate_terms_in_public_state() {
    let structure = structure(7);

    let mut topology = complete_topology();
    let mut duplicate = topology.bonds[0].clone();
    duplicate.id = BondTermId::from_index(topology.bonds.len()).unwrap();
    duplicate.atoms = [AtomId::from_raw(1), AtomId::from_raw(0)];
    topology.bonds.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.angles[0].clone();
    duplicate.id = AngleTermId::from_index(topology.angles.len()).unwrap();
    duplicate.atoms = [
        AtomId::from_raw(2),
        AtomId::from_raw(1),
        AtomId::from_raw(0),
    ];
    topology.angles.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.dihedrals[0].clone();
    duplicate.id = DihedralTermId::from_index(topology.dihedrals.len()).unwrap();
    duplicate.atoms = [
        AtomId::from_raw(3),
        AtomId::from_raw(2),
        AtomId::from_raw(1),
        AtomId::from_raw(0),
    ];
    topology.dihedrals.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.exclusions[0].clone();
    duplicate.id = ExclusionId::from_index(topology.exclusions.len()).unwrap();
    duplicate.first = AtomId::from_raw(2);
    duplicate.second = AtomId::from_raw(0);
    topology.exclusions.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.exceptions[0].clone();
    duplicate.id = ExceptionPairId::from_index(topology.exceptions.len()).unwrap();
    duplicate.first = AtomId::from_raw(3);
    duplicate.second = AtomId::from_raw(0);
    topology.exceptions.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.constraints[0].clone();
    duplicate.id = ConstraintId::from_index(topology.constraints.len()).unwrap();
    duplicate.atoms = [AtomId::from_raw(5), AtomId::from_raw(4)];
    topology.constraints.push(duplicate);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut duplicate = topology.virtual_sites[0].clone();
    duplicate.id = VirtualSiteId::from_index(topology.virtual_sites.len()).unwrap();
    duplicate.parents = vec![AtomId::from_raw(5), AtomId::from_raw(4)];
    topology.virtual_sites.push(duplicate);
    assert!(topology.validate(&structure).is_err());
}

#[test]
fn validate_rejects_exclusion_exception_overlap_and_virtual_site_cycles() {
    let structure = structure(7);
    let mut topology = complete_topology();
    topology.exceptions[0].first = AtomId::from_raw(0);
    topology.exceptions[0].second = AtomId::from_raw(2);
    assert!(topology.validate(&structure).is_err());

    let mut topology = complete_topology();
    let mut second = topology.virtual_sites[0].clone();
    second.id = VirtualSiteId::from_index(topology.virtual_sites.len()).unwrap();
    second.atom = AtomId::from_raw(5);
    second.parents = vec![AtomId::from_raw(6)];
    topology.virtual_sites.push(second);
    topology.virtual_sites[0].parents = vec![AtomId::from_raw(5)];
    assert!(topology.validate(&structure).is_err());
}

#[test]
fn exception_builder_validates_explicit_lj_overrides() {
    let atom = atoms(2);
    let mut topology = Topology::new();
    let id = topology
        .add_exception_with_lj(
            atom[0],
            atom[1],
            0.5,
            1.0,
            Some(Length::new(0.31)),
            Some(0.08),
        )
        .unwrap();
    assert_eq!(id.index(), 0);
    assert_eq!(topology.exceptions[0].lj_sigma, Some(Length::new(0.31)));
    assert_eq!(topology.exceptions[0].lj_epsilon_kj_per_mol, Some(0.08));
    assert!(topology
        .add_exception_with_lj(atom[0], atom[1], 0.5, 1.0, Some(Length::new(0.31)), None)
        .is_err());
    assert!(topology
        .add_exception_with_lj(
            atom[0],
            atom[1],
            0.5,
            1.0,
            Some(Length::new(0.0)),
            Some(0.08),
        )
        .is_err());
    assert!(topology
        .add_exception_with_lj(
            atom[0],
            atom[1],
            0.5,
            1.0,
            Some(Length::new(0.31)),
            Some(-0.1),
        )
        .is_err());

    let mut topology = Topology::new();
    let id = topology
        .add_exception_with_parameters(
            atom[0],
            atom[1],
            1.0,
            1.0,
            Some(0.005),
            Some(Length::new(0.31)),
            Some(0.08),
        )
        .unwrap();
    assert_eq!(id.index(), 0);
    assert_eq!(topology.exceptions[0].charge_product_e2, Some(0.005));
    assert!(topology
        .add_exception_with_parameters(
            atom[0],
            atom[1],
            1.0,
            1.0,
            Some(f64::NAN),
            Some(Length::new(0.31)),
            Some(0.08),
        )
        .is_err());
}
