#![allow(clippy::unwrap_used)]

use std::path::Path;

use mol_io::{AmberSystemReader, OpenMMSystemReader};

#[test]
fn debug_compare_amber_openmm() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures");
    let amber = AmberSystemReader::read_paths(
        root.join("amber/solvated.prmtop"),
        root.join("amber/solvated.inpcrd"),
        Default::default(),
    )
    .unwrap();
    let openmm =
        OpenMMSystemReader::read_path(root.join("openmm/solvated-system.xml"), Default::default())
            .unwrap();
    let ap = amber.topology.hamiltonian.pairwise.as_ref().unwrap();
    let op = openmm.hamiltonian.pairwise.as_ref().unwrap();
    eprintln!(
        "atoms {} {}",
        amber.topology.structure.atoms.len(),
        openmm.structure.atoms.len()
    );
    eprintln!(
        "charges max diff {}",
        ap.charges_e
            .iter()
            .zip(&op.charges_e)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max)
    );
    eprintln!("lj lens {} {}", ap.lj.len(), op.lj.len());
    eprintln!(
        "lj max diff {}",
        ap.lj
            .iter()
            .zip(&op.lj)
            .map(|(a, b)| (
                (a.sigma.as_nm() - b.sigma.as_nm()).abs(),
                (a.epsilon_kj_per_mol - b.epsilon_kj_per_mol).abs()
            ))
            .map(|(a, b)| a.max(b))
            .fold(0.0, f64::max)
    );
    eprintln!(
        "exclusions {} {}",
        amber.topology.topology.exclusions.len(),
        openmm.topology.exclusions.len()
    );
    eprintln!(
        "exceptions {} {}",
        amber.topology.topology.exceptions.len(),
        openmm.topology.exceptions.len()
    );
    for (i, (a, o)) in amber
        .topology
        .topology
        .exceptions
        .iter()
        .zip(&openmm.topology.exceptions)
        .enumerate()
    {
        if a.first != o.first
            || a.second != o.second
            || a.charge_scale != o.charge_scale
            || a.lj_scale != o.lj_scale
        {
            eprintln!("exception {i} differs: {a:?} {o:?}");
        }
    }
    let aq: f64 = ap.charges_e.iter().sum();
    let oq: f64 = op.charges_e.iter().sum();
    eprintln!("charge sums {aq} {oq}");
}
