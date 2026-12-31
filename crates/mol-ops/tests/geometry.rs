#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, Cell, Frame, NewAtom, Periodicity, Structure};
use mol_ops::{
    center_of_geometry, center_of_mass, make_whole, perceive_bonds, rmsd, superpose,
    wrap_molecules, Connectivity, FrameUnwrapper, MoleculeCenter, RigidTransform,
};

fn atom(index: usize) -> AtomId {
    AtomId::from_index(index).unwrap()
}

fn links(count: usize, pairs: &[(usize, usize)]) -> Connectivity {
    Connectivity::from_pairs(count, pairs.iter().map(|(a, b)| (atom(*a), atom(*b)))).unwrap()
}

fn cube(length: f64) -> Cell {
    Cell::orthogonal([length; 3], [Periodicity::Periodic; 3]).unwrap()
}

fn triclinic() -> Cell {
    Cell::new(
        [[3.0, 0.0, 0.0], [1.4, 2.8, 0.0], [-1.3, 1.2, 2.5]],
        [Periodicity::Periodic; 3],
    )
    .unwrap()
}

/// Deterministic values in [-0.5, 0.5).
struct Noise(u64);

impl Noise {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64 - 0.5
    }
}

fn distance(positions: &[f64], first: usize, second: usize) -> f64 {
    (0..3)
        .map(|axis| (positions[first * 3 + axis] - positions[second * 3 + axis]).powi(2))
        .sum::<f64>()
        .sqrt()
}

fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(actual.len(), expected.len());
    for (index, (left, right)) in actual.iter().zip(expected).enumerate() {
        assert!(
            (left - right).abs() <= tolerance,
            "component {index}: {left} vs {right}"
        );
    }
}

#[test]
fn molecules_are_connected_components_in_atom_order() {
    let connectivity = links(6, &[(4, 0), (0, 2), (3, 5), (2, 0)]);
    assert_eq!(
        connectivity.molecules(),
        vec![
            vec![atom(0), atom(2), atom(4)],
            vec![atom(1)],
            vec![atom(3), atom(5)]
        ]
    );
    assert_eq!(connectivity.neighbors(atom(0)), &[atom(2), atom(4)]);
    assert!(Connectivity::from_pairs(2, [(atom(0), atom(2))]).is_err());
    assert!(Connectivity::from_pairs(2, [(atom(1), atom(1))]).is_err());
}

#[test]
fn a_ring_across_the_boundary_is_rebuilt_and_other_molecules_stay_identical() {
    // A square ring around the corner of a 2 nm box and an untouched pair.
    let mut positions = vec![
        1.95, 1.95, 1.0, 0.05, 1.95, 1.0, 0.05, 0.05, 1.0, 1.95, 0.05, 1.0, //
        0.7, 0.7, 0.7, 0.8, 0.7, 0.7,
    ];
    let untouched = positions[12..].to_vec();
    let connectivity = links(6, &[(0, 1), (1, 2), (2, 3), (3, 0), (4, 5)]);
    let report = make_whole(&mut positions, &cube(2.0), &connectivity).unwrap();
    assert_eq!(
        (
            report.molecules,
            report.repaired_molecules,
            report.moved_atoms
        ),
        (2, 1, 3)
    );
    assert_close(
        &positions[..12],
        &[
            1.95, 1.95, 1.0, 2.05, 1.95, 1.0, 2.05, 2.05, 1.0, 1.95, 2.05, 1.0,
        ],
        1.0e-12,
    );
    assert_eq!(&positions[12..], untouched);
    let again = make_whole(&mut positions, &cube(2.0), &connectivity).unwrap();
    assert_eq!(again.moved_atoms, 0);
}

#[test]
fn a_chain_longer_than_the_cell_is_rebuilt_in_a_triclinic_box() {
    let cell = triclinic();
    let mut noise = Noise(7);
    let mut whole = vec![0.3, 0.4, 0.5];
    for index in 1..60 {
        for axis in 0..3 {
            let previous = whole[(index - 1) * 3 + axis];
            whole.push(previous + 0.1 + 0.05 * noise.next());
        }
    }
    let mut wrapped = whole
        .as_chunks::<3>()
        .0
        .iter()
        .flat_map(|point| cell.wrap_position(*point).unwrap())
        .collect::<Vec<_>>();
    let first = [
        whole[0] - wrapped[0],
        whole[1] - wrapped[1],
        whole[2] - wrapped[2],
    ];
    let bonds = (1..60).map(|index| (index - 1, index)).collect::<Vec<_>>();
    make_whole(&mut wrapped, &cell, &links(60, &bonds)).unwrap();
    for point in wrapped.as_chunks_mut::<3>().0 {
        for axis in 0..3 {
            point[axis] += first[axis];
        }
    }
    assert_close(&wrapped, &whole, 1.0e-12);
}

#[test]
fn a_molecule_bonded_to_its_own_image_is_rejected_without_changes() {
    let mut positions = vec![0.1, 0.0, 0.0, 0.5, 0.0, 0.0, 0.8, 0.0, 0.0];
    let original = positions.clone();
    let ring = links(3, &[(0, 1), (1, 2), (2, 0)]);
    let error = make_whole(&mut positions, &cube(1.0), &ring).unwrap_err();
    assert!(error.to_string().contains("periodic image"));
    assert_eq!(positions, original);
}

#[test]
fn non_periodic_directions_are_never_translated() {
    let slab = Cell::orthogonal(
        [2.0; 3],
        [
            Periodicity::Periodic,
            Periodicity::Periodic,
            Periodicity::NonPeriodic,
        ],
    )
    .unwrap();
    let mut positions = vec![0.1, 0.1, 0.1, 1.9, 0.1, 1.9];
    make_whole(&mut positions, &slab, &links(2, &[(0, 1)])).unwrap();
    assert_close(&positions, &[0.1, 0.1, 0.1, -0.1, 0.1, 1.9], 1.0e-12);
    let unknown = Cell::orthogonal([2.0; 3], [Periodicity::Unknown; 3]).unwrap();
    assert!(make_whole(&mut positions, &unknown, &links(2, &[(0, 1)])).is_err());
}

#[test]
fn wrapping_moves_whole_molecules_by_their_chosen_center() {
    let connectivity = links(3, &[(0, 1)]);
    let molecules = connectivity.molecules();
    let original = vec![1.9, 0.5, 0.5, 2.3, 0.5, 0.5, 0.4, -0.2, 0.5];
    let mut positions = original.clone();
    let moved = wrap_molecules(
        &mut positions,
        &cube(2.0),
        &molecules,
        MoleculeCenter::Geometry,
    )
    .unwrap();
    assert_eq!(moved, 2);
    assert_close(
        &positions,
        &[-0.1, 0.5, 0.5, 0.3, 0.5, 0.5, 0.4, 1.8, 0.5],
        1.0e-12,
    );
    // The heavy first atom keeps the center of mass inside the cell.
    let mut positions = original;
    let masses = [100.0, 1.0, 1.0];
    let moved = wrap_molecules(
        &mut positions,
        &cube(2.0),
        &molecules,
        MoleculeCenter::Mass(&masses),
    )
    .unwrap();
    assert_eq!(moved, 1);
    assert_eq!(&positions[..3], &[1.9, 0.5, 0.5]);
}

fn frame(position: [f64; 3], cell: Cell, step: i64) -> Frame {
    let mut frame = Frame::new(position.to_vec()).unwrap();
    frame.set_cell(Some(cell)).unwrap();
    frame.set_step(Some(step));
    frame
}

#[test]
fn unwrapping_recovers_a_path_through_many_cells() {
    let cell = triclinic();
    let mut noise = Noise(99);
    let mut unwrapper = FrameUnwrapper::new();
    let mut truth = [0.2, 0.3, 0.4];
    for step in 0..400 {
        let mut current = frame(cell.wrap_position(truth).unwrap(), cell, step * 10);
        let report = unwrapper.unwrap(&mut current).unwrap();
        assert!(report.is_certain() && !report.skipped_frames);
        assert_close(current.positions(), &truth, 1.0e-10);
        for value in &mut truth {
            *value += 0.15 + 0.2 * noise.next();
        }
    }
    assert!(truth[0] > 10.0 * 3.0);
}

#[test]
fn unwrapping_reports_skipped_frames_and_uncertain_jumps() {
    let cell = cube(2.0);
    let mut unwrapper = FrameUnwrapper::new();
    unwrapper.unwrap(&mut frame([0.1; 3], cell, 0)).unwrap();
    let normal = unwrapper.unwrap(&mut frame([0.2; 3], cell, 10)).unwrap();
    assert!(!normal.skipped_frames);
    let gap = unwrapper
        .unwrap(&mut frame([1.1, 1.1, 0.2], cell, 40))
        .unwrap();
    assert!(gap.skipped_frames);
    assert!(!gap.is_certain());
    assert_eq!(gap.safe_displacement_nm, Some(1.0));

    let mut no_cell = Frame::new(vec![0.0; 3]).unwrap();
    assert!(unwrapper.unwrap(&mut no_cell).is_err());
    let mut more = Frame::new(vec![0.0; 6]).unwrap();
    more.set_cell(Some(cell)).unwrap();
    assert!(unwrapper.unwrap(&mut more).is_err());
}

#[test]
fn unwrapping_does_not_drift_when_the_cell_fluctuates() {
    // A resting particle near the upper face of a breathing box.
    let mut unwrapper = FrameUnwrapper::new();
    let mut last = Vec::new();
    for step in 0..200 {
        let length = 2.0 + if step % 2 == 0 { 0.0 } else { 0.05 };
        let mut current = frame([1.0, 1.0, 1.0], cube(length), step);
        unwrapper.unwrap(&mut current).unwrap();
        last = current.positions().to_vec();
    }
    assert_close(&last, &[1.0; 3], 1.0e-12);
}

#[test]
fn centers_weight_atoms_and_reject_undefined_cases() {
    let positions = [0.0, 0.0, 0.0, 4.0, 0.0, 0.0];
    let atoms = [atom(0), atom(1)];
    assert_eq!(
        center_of_geometry(&positions, &atoms).unwrap(),
        [2.0, 0.0, 0.0]
    );
    assert_eq!(
        center_of_mass(&positions, &[1.0, 3.0], &atoms).unwrap(),
        [3.0, 0.0, 0.0]
    );
    // A massless virtual site is fine next to a real atom.
    assert_eq!(
        center_of_mass(&positions, &[0.0, 3.0], &atoms).unwrap(),
        [4.0, 0.0, 0.0]
    );
    assert!(center_of_mass(&positions, &[0.0, 0.0], &atoms).is_err());
    assert!(center_of_mass(&positions, &[-1.0, 3.0], &atoms).is_err());
    assert!(center_of_mass(&positions, &[1.0], &atoms).is_err());
    assert!(center_of_geometry(&positions, &[]).is_err());
    assert!(center_of_geometry(&positions, &[atom(2)]).is_err());
}

fn rotation(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let length = axis.iter().map(|value| value * value).sum::<f64>().sqrt();
    let [x, y, z] = axis.map(|value| value / length);
    let (sine, cosine) = angle.sin_cos();
    let rest = 1.0 - cosine;
    [
        [
            cosine + x * x * rest,
            x * y * rest - z * sine,
            x * z * rest + y * sine,
        ],
        [
            y * x * rest + z * sine,
            cosine + y * y * rest,
            y * z * rest - x * sine,
        ],
        [
            z * x * rest - y * sine,
            z * y * rest + x * sine,
            cosine + z * z * rest,
        ],
    ]
}

fn determinant(matrix: [[f64; 3]; 3]) -> f64 {
    let [a, b, c] = matrix;
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn cloud(count: usize, seed: u64) -> Vec<f64> {
    let mut noise = Noise(seed);
    (0..count * 3).map(|_| 3.0 * noise.next()).collect()
}

#[test]
fn superposition_recovers_known_rotations() {
    let mobile = cloud(20, 3);
    for (axis, angle) in [
        ([0.0, 0.0, 1.0], 0.0),
        ([1.0, 2.0, 3.0], 0.7),
        ([-1.0, 0.5, 0.2], 3.0),
        ([1.0, 0.0, 0.0], std::f64::consts::PI),
    ] {
        let expected = RigidTransform {
            rotation: rotation(axis, angle),
            translation: [1.0, -2.0, 30.0],
        };
        let mut reference = mobile.clone();
        expected.apply_to_positions(&mut reference).unwrap();
        let fit = superpose(&mobile, &reference, None).unwrap();
        assert!(fit.is_unique());
        assert!(fit.rmsd_nm < 1.0e-12, "{}", fit.rmsd_nm);
        assert_close(
            fit.transform.rotation.as_flattened(),
            expected.rotation.as_flattened(),
            1.0e-12,
        );
        assert_close(&fit.transform.translation, &expected.translation, 1.0e-11);
    }
}

#[test]
fn superposition_is_the_minimum_over_nearby_rotations() {
    let mobile = cloud(12, 5);
    let reference = cloud(12, 6);
    let weights = (1..=12).map(f64::from).collect::<Vec<_>>();
    let fit = superpose(&mobile, &reference, Some(&weights)).unwrap();
    assert!((determinant(fit.transform.rotation) - 1.0).abs() < 1.0e-12);
    let mut fitted = mobile.clone();
    fit.transform.apply_to_positions(&mut fitted).unwrap();
    let center = center_of_mass(&fitted, &weights, &(0..12).map(atom).collect::<Vec<_>>()).unwrap();
    for axis in [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, -1.0],
    ] {
        for angle in [-0.5, -0.01, 0.01, 0.5, 2.0] {
            let turn = RigidTransform {
                rotation: rotation(axis, angle),
                translation: [0.0; 3],
            };
            let moved = turn.rotate(center);
            let turn = RigidTransform {
                translation: [0, 1, 2].map(|axis| center[axis] - moved[axis]),
                ..turn
            };
            let mut trial = fitted.clone();
            turn.apply_to_positions(&mut trial).unwrap();
            assert!(rmsd(&trial, &reference, Some(&weights)).unwrap() > fit.rmsd_nm);
        }
    }
}

#[test]
fn mirror_images_are_not_superposed_by_reflection() {
    let mobile = cloud(10, 11);
    let mut mirrored = mobile.clone();
    for point in mirrored.as_chunks_mut::<3>().0 {
        point[0] = -point[0];
    }
    let fit = superpose(&mobile, &mirrored, None).unwrap();
    assert!((determinant(fit.transform.rotation) - 1.0).abs() < 1.0e-12);
    assert!(fit.rmsd_nm > 0.1);
}

#[test]
fn collinear_and_single_points_report_an_arbitrary_rotation() {
    let line = [0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.2, 0.0, 0.0];
    let turned = [0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.2, 0.0];
    let fit = superpose(&line, &turned, None).unwrap();
    assert!(!fit.is_unique());
    assert!(fit.rmsd_nm < 1.0e-12);
    let point = superpose(&[1.0, 2.0, 3.0], &[0.0, 0.0, 1.0], None).unwrap();
    assert!(!point.is_unique());
    assert!(point.rmsd_nm < 1.0e-12);
    // Coplanar points still determine a proper rotation.
    let plane = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0];
    assert!(superpose(&plane, &plane, None).unwrap().is_unique());
    assert!(superpose(&line, &line[..6], None).is_err());
    assert!(superpose(&line, &line, Some(&[0.0; 3])).is_err());
}

#[test]
fn distances_survive_every_rigid_operation() {
    let mut positions = cloud(5, 21);
    let before = distance(&positions, 0, 4);
    let transform = RigidTransform {
        rotation: rotation([0.3, 0.1, 0.9], 1.1),
        translation: [5.0, 0.0, -1.0],
    };
    transform.apply_to_positions(&mut positions).unwrap();
    assert!((distance(&positions, 0, 4) - before).abs() < 1.0e-12);
    let mut vectors = vec![1.0, 0.0, 0.0];
    transform.rotate_vectors(&mut vectors).unwrap();
    assert!((vectors.iter().map(|value| value * value).sum::<f64>() - 1.0).abs() < 1.0e-12);
    assert!(transform.rotate_vectors(&mut [0.0; 4]).is_err());
}

fn atoms_with_elements(residues: &[&[&str]]) -> Structure {
    let mut structure = Structure::new();
    for (number, elements) in residues.iter().enumerate() {
        let residue = structure
            .add_residue("RES", Some(number as i32 + 1), None)
            .unwrap();
        for element in *elements {
            structure
                .add_atom(
                    NewAtom::new(*element)
                        .with_element(*element)
                        .with_residue(residue, None),
                )
                .unwrap();
        }
    }
    structure
}

fn perceived(
    structure: &Structure,
    positions: &[[f64; 3]],
    cell: Option<&Cell>,
) -> Vec<[usize; 2]> {
    perceive_bonds(structure, positions.as_flattened(), cell)
        .unwrap()
        .into_iter()
        .map(|bond| bond.map(|atom| atom.index()))
        .collect()
}

#[test]
fn bonds_from_distances_keep_hydrogens_single_and_ions_alone() {
    let structure = atoms_with_elements(&[&["O", "H", "H"], &["O", "H", "H"], &["Na"]]);
    // The second water touches the first: its oxygen is 0.09 nm from a hydrogen
    // that sits 0.096 nm from its own oxygen. Sodium is 0.2 nm away.
    let positions = [
        [0.0, 0.0, 0.0],
        [0.096, 0.0, 0.0],
        [-0.024, 0.093, 0.0],
        [0.186, 0.0, 0.0],
        [0.21, 0.093, 0.0],
        [0.21, -0.093, 0.0],
        [0.0, -0.2, 0.0],
    ];
    assert_eq!(
        perceived(&structure, &positions, None),
        [[0, 1], [0, 2], [3, 4], [3, 5]]
    );
}

#[test]
fn bonds_from_distances_cross_periodic_boundaries() {
    let structure = atoms_with_elements(&[&["C", "C", "N"]]);
    let cell = Cell::new(
        [[2.0, 0.0, 0.0], [0.5, 1.9, 0.0], [0.3, 0.4, 1.8]],
        [Periodicity::Periodic; 3],
    )
    .unwrap();
    let wrap = |position: [f64; 3]| cell.wrap_position(position).unwrap();
    let positions = [
        wrap([0.01, 0.01, 0.01]),
        wrap([-0.14, 0.01, 0.01]),
        wrap([-0.14, -0.13, 0.01]),
    ];
    assert_eq!(
        perceived(&structure, &positions, Some(&cell)),
        [[0, 1], [1, 2]]
    );
    assert!(perceived(&structure, &positions, None).is_empty());
}

/// The grid must find the same pairs as a comparison of all pairs.
#[test]
fn bond_grid_agrees_with_all_pairs() {
    let count = 400;
    let elements = vec!["C"; count];
    let structure = atoms_with_elements(&[&elements]);
    let mut state = 1_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as f64 / (1_u64 << 31) as f64
    };
    for vectors in [
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
        [[1.5, 0.0, 0.0], [0.7, 1.4, 0.0], [-0.6, 0.5, 1.3]],
        [[0.5, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 0.45]],
    ] {
        let cell = Cell::new(vectors, [Periodicity::Periodic; 3]).unwrap();
        let positions = (0..count)
            .map(|_| {
                cell.cartesian_coordinates([random() * 3.0 - 1.0, random(), random()])
                    .unwrap()
            })
            .collect::<Vec<_>>();
        for cell in [Some(&cell), None] {
            let mut expected = Vec::new();
            for first in 0..count {
                for second in first + 1..count {
                    let distance = match cell {
                        Some(cell) => cell
                            .minimum_image_distance(positions[first], positions[second])
                            .unwrap(),
                        None => (0..3)
                            .map(|axis| (positions[first][axis] - positions[second][axis]).powi(2))
                            .sum::<f64>()
                            .sqrt(),
                    };
                    if distance < 2.0 * 0.076 + 0.045 {
                        expected.push([first, second]);
                    }
                }
            }
            assert!(!expected.is_empty());
            assert_eq!(perceived(&structure, &positions, cell), expected);
        }
    }
}
