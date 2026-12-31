#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, Length, NewAtom, Structure};
use mol_model::{
    AngleTermId, BondTermId, ConstraintId, DihedralKind, DihedralTermId, ExceptionPairId,
    ExclusionId, FixedDistanceSite, Topology, VirtualSiteGeometry, VirtualSiteId,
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

#[test]
fn reconstructs_linear_and_out_of_plane_virtual_sites() {
    let atom = atoms(5);
    let mut topology = Topology::new();
    topology
        .add_virtual_site_with_geometry(
            atom[3],
            vec![atom[0], atom[1]],
            VirtualSiteGeometry::Linear {
                weights: vec![0.25, 0.75],
            },
        )
        .unwrap();
    topology
        .add_virtual_site_with_geometry(
            atom[4],
            vec![atom[0], atom[1], atom[2]],
            VirtualSiteGeometry::OutOfPlane {
                weights: [0.2, 0.3, 0.5],
                cross_coefficient: 2.0,
            },
        )
        .unwrap();
    let mut positions = [
        0.0, 0.0, 0.0, //
        1.0, 0.0, 0.0, //
        0.0, 1.0, 0.0, //
        9.0, 9.0, 9.0, //
        9.0, 9.0, 9.0,
    ];
    topology.reconstruct_virtual_sites(&mut positions).unwrap();
    assert_eq!(positions[9..12], [0.75, 0.0, 0.0]);
    assert_eq!(positions[12..15], [0.3, 0.5, 2.0]);
}

#[test]
fn propagates_nested_virtual_site_forces_and_zeroes_site_forces() {
    let atom = atoms(4);
    let mut topology = Topology::new();
    topology
        .add_virtual_site_with_geometry(
            atom[2],
            vec![atom[0], atom[1]],
            VirtualSiteGeometry::Linear {
                weights: vec![0.5, 0.5],
            },
        )
        .unwrap();
    topology
        .add_virtual_site_with_geometry(
            atom[3],
            vec![atom[2], atom[1]],
            VirtualSiteGeometry::Linear {
                weights: vec![0.25, 0.75],
            },
        )
        .unwrap();
    let positions = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 1.0, 0.0, 0.0, 9.0, 9.0, 9.0];
    let mut forces = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 8.0, 12.0];
    topology
        .propagate_virtual_site_forces(&positions, &mut forces)
        .unwrap();
    assert_eq!(forces[6..9], [0.0, 0.0, 0.0]);
    assert_eq!(forces[9..12], [0.0, 0.0, 0.0]);
    assert_eq!(forces[0..3], [0.5, 1.0, 1.5]);
    assert_eq!(forces[3..6], [3.5, 7.0, 10.5]);
}

const PARENTS: [[f64; 3]; 4] = [
    [0.02, -0.01, 0.03],
    [0.14, 0.02, -0.01],
    [-0.03, 0.12, 0.05],
    [0.01, -0.06, 0.13],
];

fn frame(x: &[f64], y: &[f64], position_nm: [f64; 3]) -> VirtualSiteGeometry {
    let mut origin = vec![0.0; x.len()];
    origin[0] = 1.0;
    VirtualSiteGeometry::LocalFrame {
        origin,
        x: x.to_vec(),
        y: y.to_vec(),
        position_nm,
    }
}

#[test]
fn local_frame_forces_are_the_gradient_of_the_position() {
    let third = 1.0 / 3.0;
    let sites = [
        frame(&[-1.0, 1.0], &[-1.0, 1.0], [-0.05, 0.0, 0.0]),
        frame(&[-1.0, 1.0, 0.0], &[-1.0, 0.0, 1.0], [0.03, 0.04, -0.02]),
        frame(&[-1.0, 0.5, 0.5], &[-1.0, 1.0, 0.0], [-0.02, 0.0, 0.05]),
        frame(
            &[-1.0, third, third, third],
            &[-1.0, 1.0, 0.0, 0.0],
            [-0.04, 0.0, 0.0],
        ),
        VirtualSiteGeometry::LocalFrame {
            origin: vec![0.2, 0.5, 0.3],
            x: vec![0.4, -1.0, 0.6],
            y: vec![-0.7, 0.1, 0.6],
            position_nm: [0.01, -0.03, 0.06],
        },
    ];
    let force = [3.0, -5.0, 7.0];
    let work = |site: &VirtualSiteGeometry, parents: &[[f64; 3]]| {
        let place = site.position(parents).unwrap();
        (0..3).map(|axis| place[axis] * force[axis]).sum::<f64>()
    };
    for site in sites {
        let parents = PARENTS[..site.parent_count()].to_vec();
        let spread = site.distribute_force(&parents, force).unwrap();
        for parent in 0..parents.len() {
            for axis in 0..3 {
                let step = 1.0e-5;
                let mut moved = parents.clone();
                moved[parent][axis] += step;
                let after = work(&site, &moved);
                moved[parent][axis] -= 2.0 * step;
                let slope = (after - work(&site, &moved)) / (2.0 * step);
                assert!(
                    (spread[parent][axis] - slope).abs() < 1.0e-6,
                    "{site:?} {parent} {axis}: {} {slope}",
                    spread[parent][axis]
                );
            }
        }
    }
}

#[test]
fn fixed_distance_sites_follow_the_gromacs_definitions() {
    let [i, j, k, _] = PARENTS;
    let minus = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let along = |start: [f64; 3], direction: [f64; 3], distance: f64| {
        let scale = distance / dot(direction, direction).sqrt();
        std::array::from_fn::<f64, 3, _>(|axis| start[axis] + scale * direction[axis])
    };
    let (ij, jk) = (minus(j, i), minus(k, j));
    let angle = 100.0_f64.to_radians();
    let side = dot(ij, jk) / dot(ij, ij);
    let across = std::array::from_fn(|axis| jk[axis] - side * ij[axis]);
    for (site, expected) in [
        (
            FixedDistanceSite::Line { distance_nm: -0.06 },
            along(i, ij, -0.06),
        ),
        (
            FixedDistanceSite::Plane {
                fraction: 0.3,
                distance_nm: 0.05,
            },
            along(
                i,
                std::array::from_fn(|axis| ij[axis] + 0.3 * jk[axis]),
                0.05,
            ),
        ),
        (
            FixedDistanceSite::Angle {
                angle_rad: angle,
                distance_nm: 0.04,
            },
            along(along(i, ij, 0.04 * angle.cos()), across, 0.04 * angle.sin()),
        ),
    ] {
        let geometry = VirtualSiteGeometry::from_fixed_distance(site);
        let place = geometry
            .position(&PARENTS[..geometry.parent_count()])
            .unwrap();
        for axis in 0..3 {
            assert!((place[axis] - expected[axis]).abs() < 1.0e-14, "{site:?}");
        }
        let numbers = |site: FixedDistanceSite| match site {
            FixedDistanceSite::Line { distance_nm } => [0.0, distance_nm],
            FixedDistanceSite::Plane {
                fraction,
                distance_nm,
            } => [fraction, distance_nm],
            FixedDistanceSite::Angle {
                angle_rad,
                distance_nm,
            } => [angle_rad, distance_nm],
        };
        let back = geometry.fixed_distance().unwrap();
        assert_eq!(std::mem::discriminant(&back), std::mem::discriminant(&site));
        for (actual, expected) in numbers(back).iter().zip(numbers(site)) {
            assert!((actual - expected).abs() < 1.0e-14);
        }
    }
    // Out of the plane, or with a shared origin, GROMACS has no such form.
    assert!(
        frame(&[-1.0, 0.5, 0.5], &[-1.0, 1.0, 0.0], [-0.02, 0.0, 0.05])
            .fixed_distance()
            .is_none()
    );
}

#[test]
fn local_frames_of_rigid_molecules_become_plain_weights() {
    let atom = atoms(6);
    let water = [[0.1, 0.2, 0.3], [0.15, 0.27, 0.34], [0.03, 0.26, 0.28]];
    let distance = |first: usize, second: usize| {
        (0..3)
            .map(|axis| {
                let difference: f64 = water[first][axis] - water[second][axis];
                difference.powi(2)
            })
            .sum::<f64>()
            .sqrt()
    };
    let sites = [
        frame(&[-1.0, 0.5, 0.5], &[-1.0, 1.0, 0.0], [0.015, 0.0, 0.0]),
        frame(&[-1.0, 0.5, 0.5], &[-1.0, 1.0, 0.0], [-0.04, 0.0, 0.057]),
    ];
    let mut topology = Topology::new();
    for (index, site) in sites.iter().enumerate() {
        topology
            .add_virtual_site_with_geometry(atom[3 + index], atom[..3].to_vec(), site.clone())
            .unwrap();
    }
    assert_eq!(topology.simplify_rigid_virtual_sites(), 0);
    for (first, second) in [(0, 1), (0, 2), (2, 1)] {
        topology
            .add_constraint(
                atom[first],
                atom[second],
                Length::new(distance(first, second)),
            )
            .unwrap();
    }
    assert_eq!(topology.simplify_rigid_virtual_sites(), 2);
    assert!(matches!(
        topology.virtual_sites[0].geometry,
        VirtualSiteGeometry::Linear { .. }
    ));
    assert!(matches!(
        topology.virtual_sites[1].geometry,
        VirtualSiteGeometry::OutOfPlane { .. }
    ));
    for (site, original) in topology.virtual_sites.iter().zip(&sites) {
        let actual = site.geometry.position(&water).unwrap();
        let expected = original.position(&water).unwrap();
        for axis in 0..3 {
            assert!((actual[axis] - expected[axis]).abs() < 1.0e-14);
        }
    }
}

#[test]
fn local_frames_need_consistent_weights_and_a_plane() {
    assert!(frame(&[-1.0, 0.9], &[-1.0, 1.0], [0.1, 0.0, 0.0])
        .validate()
        .is_err());
    let line = [[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]];
    let site = frame(&[-1.0, 1.0, 0.0], &[-1.0, 0.0, 1.0], [0.03, 0.04, 0.0]);
    assert!(site.position(&line).is_err());
    assert!(site.position(&[[0.0; 3]; 3]).is_err());
}
