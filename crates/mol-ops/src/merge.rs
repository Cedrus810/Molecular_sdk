//! Merging of complete systems with explicit provenance and cross terms.

use std::collections::HashSet;

use mol_core::{
    AtomId, Cell, ChainId, Frame, Length, MolError, MolResult, NewAtom, ResidueId, Structure,
    StructureBuilder, Time,
};
use mol_model::{
    CombinationRule, Hamiltonian, LjParameters, NonbondedRules, PairwiseNonbonded, PotentialTerm,
    SimulationSettings, Topology, TopologyBuilder, TorsionTable,
};
use serde::{Deserialize, Serialize};

pub use mol_core::CELL_MATCH_TOLERANCE_NM;

/// Relative deviation that marks a type pair as an explicit LJ override.
///
/// AMBER stores A/B coefficients with nine significant digits, which limits
/// how well mixed parameters can be reproduced from the diagonal.
const LJ_OVERRIDE_TOLERANCE: f64 = 1.0e-6;

/// One borrowed input system.
#[derive(Debug, Clone, Copy)]
pub struct MergeInput<'a> {
    pub structure: &'a Structure,
    pub topology: &'a Topology,
    pub hamiltonian: &'a Hamiltonian,
    pub cell: Option<Cell>,
    pub frame: Option<&'a Frame>,
}

/// How to resolve a property that every input may define differently.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConflictPolicy {
    /// Fail when the inputs disagree.
    #[default]
    RequireEqual,
    /// Take the value of the first input.
    UseFirst,
}

/// LJ parameters for one type pair across two inputs, replacing the
/// combination rule.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CrossLjOverride {
    /// Input position and atom type within that input.
    pub first: (usize, usize),
    pub second: (usize, usize),
    pub parameters: LjParameters,
}

/// Options for [`SystemMerger`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MergeOptions {
    pub cell: ConflictPolicy,
    /// Step and physical time of the coordinate frames.
    pub time: ConflictPolicy,
    /// Boundary, cutoff, and electrostatics settings.
    pub settings: ConflictPolicy,
    pub cross_lj: Vec<CrossLjOverride>,
}

/// The merged system; indexes are consistent across all components.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MergedSystem {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    pub frame: Option<Frame>,
}

/// Where one input ended up in the merged system.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MergeOrigin {
    pub first_atom: usize,
    pub atom_count: usize,
    pub first_residue: usize,
    pub residue_count: usize,
    pub first_chain: usize,
    pub chain_count: usize,
    /// Offset added to this input's LJ type indexes.
    pub first_lj_type: usize,
    /// An earlier input with an identical LJ table whose types are reused.
    pub shares_lj_types_with: Option<usize>,
}

/// How interactions between atoms of different inputs were generated.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossInteractions {
    pub combination_rule: CombinationRule,
    /// Atom pairs that now interact and did not exist in any input.
    pub atom_pairs: u64,
    pub lj_type_pairs_from_rule: usize,
    pub lj_type_pairs_overridden: usize,
}

/// Machine-readable provenance of a merge.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MergeReport {
    pub origins: Vec<MergeOrigin>,
    pub cross_interactions: Option<CrossInteractions>,
    /// Source atom numbers were replaced by 1..N to keep them unique.
    pub atoms_renumbered: bool,
    /// Inputs whose chainless residues were shifted to unused numbers.
    pub residues_renumbered: Vec<usize>,
    /// Chains whose source identifier was replaced to keep it unique.
    pub renamed_chains: Vec<ChainId>,
    pub warnings: Vec<String>,
}

impl MergeReport {
    /// Input position and original atom of a merged atom.
    pub fn source_of(&self, atom: AtomId) -> Option<(usize, AtomId)> {
        self.origins.iter().enumerate().find_map(|(input, origin)| {
            let local = atom.index().checked_sub(origin.first_atom)?;
            (local < origin.atom_count).then(|| Some((input, AtomId::from_index(local)?)))?
        })
    }

    /// Merged atom of an atom in one of the inputs.
    pub fn merged_atom(&self, input: usize, atom: AtomId) -> Option<AtomId> {
        let origin = self.origins.get(input)?;
        (atom.index() < origin.atom_count)
            .then(|| AtomId::from_index(origin.first_atom + atom.index()))?
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MergeResult {
    pub system: MergedSystem,
    pub report: MergeReport,
}

/// Stateless merger that concatenates systems in input order.
#[derive(Debug, Clone, Copy, Default)]
pub struct SystemMerger;

impl SystemMerger {
    /// Merges the inputs without modifying them.
    ///
    /// Terms inside each input are copied unchanged. Atoms of different inputs
    /// interact through ordinary nonbonded terms only, with LJ parameters from
    /// the shared combination rule or from `options.cross_lj`.
    pub fn merge(inputs: &[MergeInput<'_>], options: &MergeOptions) -> MolResult<MergeResult> {
        if inputs.is_empty() {
            return Err(MolError::invalid("merging requires at least one system"));
        }
        for (index, input) in inputs.iter().enumerate() {
            validate_input(input)
                .map_err(|error| MolError::invalid(format!("merge input {index}: {error}")))?;
        }
        let mut report = MergeReport {
            origins: Vec::with_capacity(inputs.len()),
            cross_interactions: None,
            atoms_renumbered: false,
            residues_renumbered: Vec::new(),
            renamed_chains: Vec::new(),
            warnings: Vec::new(),
        };
        let cell = merge_cell(inputs, options.cell, &mut report.warnings)?;
        let structure = merge_structure(inputs, &mut report)?;
        let topology = merge_topology(inputs, &report.origins)?;
        let hamiltonian = merge_hamiltonian(inputs, options, &topology, &mut report)?;
        let frame = merge_frame(inputs, options.time, cell, &mut report.warnings)?;
        structure.validate()?;
        topology.validate(&structure)?;
        hamiltonian.validate(&structure)?;
        Ok(MergeResult {
            system: MergedSystem {
                structure,
                topology,
                hamiltonian,
                cell,
                frame,
            },
            report,
        })
    }
}

fn validate_input(input: &MergeInput<'_>) -> MolResult<()> {
    input.topology.validate(input.structure)?;
    input.hamiltonian.validate(input.structure)?;
    if let Some(cell) = input.cell {
        cell.validate()?;
    }
    if let Some(frame) = input.frame {
        frame.validate()?;
        if frame.particle_count() != input.structure.atoms.len() {
            return Err(MolError::invalid(
                "frame and structure atom counts disagree",
            ));
        }
    }
    Ok(())
}

fn cells_match(first: Option<Cell>, second: Option<Cell>) -> bool {
    match (first, second) {
        (None, None) => true,
        (Some(first), Some(second)) => {
            first.periodicity == second.periodicity
                && first
                    .vectors
                    .iter()
                    .flatten()
                    .zip(second.vectors.iter().flatten())
                    .all(|(left, right)| (left - right).abs() <= CELL_MATCH_TOLERANCE_NM)
        }
        _ => false,
    }
}

fn merge_cell(
    inputs: &[MergeInput<'_>],
    policy: ConflictPolicy,
    warnings: &mut Vec<String>,
) -> MolResult<Option<Cell>> {
    let first = inputs[0].cell;
    for (index, input) in inputs.iter().enumerate().skip(1) {
        if !cells_match(first, input.cell) {
            conflict(policy, "cell", index, warnings)?;
        }
    }
    Ok(first)
}

fn conflict(
    policy: ConflictPolicy,
    property: &str,
    index: usize,
    warnings: &mut Vec<String>,
) -> MolResult<()> {
    match policy {
        ConflictPolicy::RequireEqual => Err(MolError::invalid(format!(
            "merge input {index} has a different {property} than input 0; choose ConflictPolicy::UseFirst to keep the first"
        ))),
        ConflictPolicy::UseFirst => {
            warnings.push(format!(
                "{property} of input {index} differs and was replaced by that of input 0"
            ));
            Ok(())
        }
    }
}

fn merge_structure(inputs: &[MergeInput<'_>], report: &mut MergeReport) -> MolResult<Structure> {
    let mut atom_numbers = HashSet::new();
    report.atoms_renumbered = !inputs
        .iter()
        .flat_map(|input| &input.structure.atoms)
        .filter_map(|atom| atom.source_number)
        .all(|number| atom_numbers.insert(number));

    let mut builder = StructureBuilder::new();
    let mut chain_ids = inputs
        .iter()
        .flat_map(|input| &input.structure.chains)
        .filter_map(|chain| chain.source_id.clone())
        .collect::<HashSet<_>>();
    let mut used_chain_ids = HashSet::new();
    let mut highest_chainless_residue = None::<i32>;
    for (index, input) in inputs.iter().enumerate() {
        let source = input.structure;
        let origin = MergeOrigin {
            first_atom: builder.atoms.len(),
            atom_count: source.atoms.len(),
            first_residue: builder.residues.len(),
            residue_count: source.residues.len(),
            first_chain: builder.chains.len(),
            chain_count: source.chains.len(),
            first_lj_type: 0,
            shares_lj_types_with: None,
        };
        for chain in &source.chains {
            let mut name = chain.name.clone();
            let mut source_id = chain.source_id.clone();
            if let Some(id) = &chain.source_id {
                if !used_chain_ids.insert(id.clone()) {
                    let unique = unused_chain_id(id, &chain_ids);
                    chain_ids.insert(unique.clone());
                    used_chain_ids.insert(unique.clone());
                    // The visible name follows the identifier only when both
                    // were the same label.
                    if name == *id {
                        name.clone_from(&unique);
                    }
                    source_id = Some(unique);
                    report.renamed_chains.push(chain_at(builder.chains.len())?);
                }
            }
            builder.add_chain(name, source_id)?;
        }
        let shift = chainless_residue_shift(source, highest_chainless_residue)?;
        if shift != 0 {
            report.residues_renumbered.push(index);
        }
        for residue in &source.residues {
            let number = match (residue.source_number, residue.chain) {
                (Some(number), None) => {
                    let number = i32::try_from(i64::from(number) + shift)
                        .map_err(|_| MolError::invalid("merged residue number exceeds i32"))?;
                    highest_chainless_residue =
                        Some(highest_chainless_residue.map_or(number, |high| high.max(number)));
                    Some(number)
                }
                (number, _) => number,
            };
            let chain = residue
                .chain
                .map(|chain| chain_at(origin.first_chain + chain.index()))
                .transpose()?;
            builder.add_residue(residue.name.clone(), number, chain)?;
        }
        for atom in &source.atoms {
            let source_number = if report.atoms_renumbered {
                let number = u32::try_from(builder.atoms.len() + 1)
                    .map_err(|_| MolError::invalid("too many merged atoms"))?;
                Some(number)
            } else {
                atom.source_number
            };
            builder.add_atom(NewAtom {
                name: atom.name.clone(),
                element: atom.element.clone(),
                residue: atom
                    .residue
                    .map(|residue| residue_at(origin.first_residue + residue.index()))
                    .transpose()?,
                chain: atom
                    .chain
                    .map(|chain| chain_at(origin.first_chain + chain.index()))
                    .transpose()?,
                source_number,
                formal_charge: atom.formal_charge,
                mass: atom.mass,
            })?;
        }
        for bond in &source.bonds {
            builder.add_bond(
                shift_atom(bond.first, origin.first_atom)?,
                shift_atom(bond.second, origin.first_atom)?,
                bond.order,
            )?;
        }
        report.origins.push(origin);
    }
    Ok(builder.build())
}

/// Offset that moves chainless residues above every number already used.
fn chainless_residue_shift(source: &Structure, highest: Option<i32>) -> MolResult<i64> {
    let lowest = source
        .residues
        .iter()
        .filter(|residue| residue.chain.is_none())
        .filter_map(|residue| residue.source_number)
        .min();
    Ok(match (lowest, highest) {
        (Some(lowest), Some(highest)) if lowest <= highest => {
            i64::from(highest) - i64::from(lowest) + 1
        }
        _ => 0,
    })
}

/// Prefers an unused single character, which PDB can store.
fn unused_chain_id(taken: &str, used: &HashSet<String>) -> String {
    if taken.chars().count() == 1 {
        let free = ('A'..='Z')
            .chain('a'..='z')
            .chain('0'..='9')
            .map(String::from)
            .find(|candidate| !used.contains(candidate));
        if let Some(free) = free {
            return free;
        }
    }
    (2_u64..)
        .map(|suffix| format!("{taken}-{suffix}"))
        .find(|candidate| !used.contains(candidate))
        .unwrap_or_else(|| taken.to_owned())
}

fn merge_topology(inputs: &[MergeInput<'_>], origins: &[MergeOrigin]) -> MolResult<Topology> {
    let mut builder = TopologyBuilder::new();
    for (input, origin) in inputs.iter().zip(origins) {
        let offset = origin.first_atom;
        let source = input.topology;
        for term in &source.bonds {
            let [first, second] = shift_atoms(term.atoms, offset)?;
            builder.add_bond(first, second)?;
        }
        for term in &source.angles {
            builder.add_angle(shift_atoms(term.atoms, offset)?)?;
        }
        for term in &source.dihedrals {
            builder.add_dihedral(shift_atoms(term.atoms, offset)?, term.kind)?;
        }
        for term in &source.exclusions {
            let [first, second] = shift_atoms([term.first, term.second], offset)?;
            builder.add_exclusion(first, second)?;
        }
        for term in &source.exceptions {
            let [first, second] = shift_atoms([term.first, term.second], offset)?;
            builder.add_exception_with_parameters(
                first,
                second,
                term.charge_scale,
                term.lj_scale,
                term.charge_product_e2,
                term.lj_sigma,
                term.lj_epsilon_kj_per_mol,
            )?;
        }
        for term in &source.constraints {
            let [first, second] = shift_atoms(term.atoms, offset)?;
            builder.add_constraint(first, second, term.distance)?;
        }
        for site in &source.virtual_sites {
            let parents = site
                .parents
                .iter()
                .map(|parent| shift_atom(*parent, offset))
                .collect::<MolResult<Vec<_>>>()?;
            builder.add_virtual_site_with_geometry(
                shift_atom(site.atom, offset)?,
                parents,
                site.geometry.clone(),
            )?;
        }
    }
    Ok(builder.build())
}

fn merge_hamiltonian(
    inputs: &[MergeInput<'_>],
    options: &MergeOptions,
    topology: &Topology,
    report: &mut MergeReport,
) -> MolResult<Hamiltonian> {
    let settings = merge_settings(inputs, options.settings, &mut report.warnings)?;
    let nonbonded = merge_rules(inputs, &mut report.warnings)?;
    let mut terms = Vec::with_capacity(
        inputs
            .iter()
            .map(|input| input.hamiltonian.terms.len())
            .sum(),
    );
    let mut cmap_grids = Vec::new();
    let mut torsion_tables = Vec::<TorsionTable>::new();
    for (input, origin) in inputs.iter().zip(&report.origins) {
        let grid_offset = cmap_grids.len();
        cmap_grids.extend(input.hamiltonian.cmap_grids.iter().cloned());
        // Copies of one system share their tables.
        let tables = input
            .hamiltonian
            .torsion_tables
            .iter()
            .map(|table| {
                torsion_tables
                    .iter()
                    .position(|known| known == table)
                    .unwrap_or_else(|| {
                        torsion_tables.push(table.clone());
                        torsion_tables.len() - 1
                    })
            })
            .collect::<Vec<_>>();
        for term in &input.hamiltonian.terms {
            let mut term = shift_term(term, origin.first_atom, grid_offset)?;
            if let PotentialTerm::DihedralTabulated { table, .. } = &mut term {
                *table = tables[*table];
            }
            terms.push(term);
        }
    }
    let pairwise = merge_pairwise(
        inputs,
        options,
        topology,
        nonbonded.combination_rule,
        report,
    )?;
    Ok(Hamiltonian {
        terms,
        cmap_grids,
        torsion_tables,
        pairwise,
        nonbonded,
        settings,
    })
}

fn merge_settings(
    inputs: &[MergeInput<'_>],
    policy: ConflictPolicy,
    warnings: &mut Vec<String>,
) -> MolResult<SimulationSettings> {
    let first = &inputs[0].hamiltonian.settings;
    for (index, input) in inputs.iter().enumerate().skip(1) {
        if input.hamiltonian.settings != *first {
            conflict(policy, "set of run settings", index, warnings)?;
        }
    }
    Ok(first.clone())
}

/// The combination rule must agree. The default 1-4 scales are descriptive,
/// because every scaled pair is already an explicit exception; they come from
/// the first input that has such pairs.
fn merge_rules(inputs: &[MergeInput<'_>], warnings: &mut Vec<String>) -> MolResult<NonbondedRules> {
    let first = &inputs[0].hamiltonian.nonbonded;
    for (index, input) in inputs.iter().enumerate().skip(1) {
        let rule = input.hamiltonian.nonbonded.combination_rule;
        if rule != first.combination_rule {
            return Err(MolError::invalid(format!(
                "merge input {index} uses combination rule {rule:?} but input 0 uses {:?}; interactions between them are undefined",
                first.combination_rule
            )));
        }
    }
    let mut scaled = inputs
        .iter()
        .enumerate()
        .filter(|(_, input)| !input.topology.exceptions.is_empty());
    let Some((reference_index, reference)) = scaled.next() else {
        return Ok(first.clone());
    };
    let reference = &reference.hamiltonian.nonbonded;
    for (index, input) in scaled {
        if input.hamiltonian.nonbonded != *reference {
            warnings.push(format!(
                "inputs {reference_index} and {index} have different default 1-4 scales; every exception keeps its own values and the defaults of input {reference_index} are recorded"
            ));
        }
    }
    Ok(reference.clone())
}

fn merge_pairwise(
    inputs: &[MergeInput<'_>],
    options: &MergeOptions,
    topology: &Topology,
    rule: CombinationRule,
    report: &mut MergeReport,
) -> MolResult<Option<PairwiseNonbonded>> {
    let sources = inputs
        .iter()
        .map(|input| input.hamiltonian.pairwise.as_ref())
        .collect::<Vec<_>>();
    if sources.iter().all(Option::is_none) {
        if !options.cross_lj.is_empty() {
            return Err(MolError::invalid(
                "cross LJ overrides require pairwise nonbonded parameters",
            ));
        }
        return Ok(None);
    }
    let sources = sources
        .into_iter()
        .enumerate()
        .map(|(index, source)| {
            source.ok_or_else(|| {
                MolError::invalid(format!(
                    "merge input {index} has no pairwise nonbonded parameters, so its interactions with the other inputs are undefined"
                ))
            })
        })
        .collect::<MolResult<Vec<_>>>()?;

    // Each distinct table becomes one block of types. Types are never matched
    // by name or by value alone, so equal names with different parameters
    // cannot overwrite each other.
    let mut blocks = Vec::<(usize, usize)>::new();
    let mut type_owner = Vec::<(usize, usize)>::new();
    for (index, source) in sources.iter().enumerate() {
        let shared = blocks.iter().copied().find(|(owner, _)| {
            sources[*owner].type_count == source.type_count && sources[*owner].lj == source.lj
        });
        let offset = match shared {
            Some((owner, offset)) => {
                report.origins[index].shares_lj_types_with = Some(owner);
                offset
            }
            None => {
                let offset = type_owner.len();
                blocks.push((index, offset));
                type_owner.extend((0..source.type_count).map(|local| (index, local)));
                offset
            }
        };
        report.origins[index].first_lj_type = offset;
    }

    let type_count = type_owner.len();
    let mut lj = PairwiseNonbonded::build_table(type_count, |low, high| {
        let (low_input, low_type) = type_owner[low];
        let (high_input, high_type) = type_owner[high];
        if low_input == high_input {
            return table_entry(sources[low_input], low_type, high_type);
        }
        Ok(combine(
            rule,
            table_entry(sources[low_input], low_type, low_type)?,
            table_entry(sources[high_input], high_type, high_type)?,
        ))
    })?;
    let cross_type_pairs = (0..type_count)
        .map(|high| {
            (0..high)
                .filter(|low| type_owner[*low].0 != type_owner[high].0)
                .count()
        })
        .sum::<usize>();

    let mut overridden = HashSet::new();
    for item in &options.cross_lj {
        let first = global_type(item.first, &sources, &report.origins)?;
        let second = global_type(item.second, &sources, &report.origins)?;
        if type_owner[first].0 == type_owner[second].0 {
            return Err(MolError::invalid(
                "a cross LJ override must name types of two inputs with different LJ tables",
            ));
        }
        let entry = PairwiseNonbonded::table_index(first, second);
        if !overridden.insert(entry) {
            return Err(MolError::invalid("duplicate cross LJ override"));
        }
        lj[entry] = item.parameters;
    }
    for (index, _) in &blocks {
        if blocks.len() > 1 && has_type_pair_overrides(sources[*index], rule)? {
            report.warnings.push(format!(
                "input {index} overrides the combination rule for some of its own type pairs; those stay unchanged, but its pairs with other inputs follow the rule unless listed in cross_lj"
            ));
        }
    }

    let mut charges_e = Vec::new();
    let mut type_indexes = Vec::new();
    for (source, origin) in sources.iter().zip(&report.origins) {
        charges_e.extend_from_slice(&source.charges_e);
        type_indexes.extend(
            source
                .type_indexes
                .iter()
                .map(|index| index + origin.first_lj_type),
        );
    }
    let mut excluded = PairwiseNonbonded::excluded_pairs(topology);
    for (source, origin) in sources.iter().zip(&report.origins) {
        for pair in &source.excluded {
            excluded.push(shift_atoms(*pair, origin.first_atom)?);
        }
    }
    excluded.sort_unstable();
    excluded.dedup();

    let mut atoms_before = 0_u64;
    let mut atom_pairs = 0_u64;
    for origin in &report.origins {
        let atoms = origin.atom_count as u64;
        atom_pairs += atoms_before * atoms;
        atoms_before += atoms;
    }
    report.cross_interactions = Some(CrossInteractions {
        combination_rule: rule,
        atom_pairs,
        lj_type_pairs_from_rule: cross_type_pairs - overridden.len(),
        lj_type_pairs_overridden: overridden.len(),
    });
    let mut names = Vec::<&str>::new();
    for source in &sources {
        if !names.contains(&source.source.as_str()) {
            names.push(&source.source);
        }
    }
    Ok(Some(PairwiseNonbonded {
        charges_e,
        type_indexes,
        type_count,
        lj,
        excluded,
        source: names.join("; "),
    }))
}

fn global_type(
    (input, local): (usize, usize),
    sources: &[&PairwiseNonbonded],
    origins: &[MergeOrigin],
) -> MolResult<usize> {
    match sources.get(input) {
        Some(source) if local < source.type_count => Ok(origins[input].first_lj_type + local),
        _ => Err(MolError::invalid(
            "cross LJ override names an unknown input or atom type",
        )),
    }
}

fn table_entry(source: &PairwiseNonbonded, first: usize, second: usize) -> MolResult<LjParameters> {
    source
        .lj_parameters(first, second)
        .ok_or_else(|| MolError::invalid("LJ type is out of bounds"))
}

/// In sigma/epsilon form, mixing C6 and C12 geometrically equals mixing sigma
/// and epsilon geometrically.
fn combine(rule: CombinationRule, first: LjParameters, second: LjParameters) -> LjParameters {
    let (left, right) = (first.sigma.as_nm(), second.sigma.as_nm());
    let sigma = match rule {
        CombinationRule::LorentzBerthelot => 0.5 * (left + right),
        CombinationRule::Geometric | CombinationRule::C6C12Geometric => (left * right).sqrt(),
    };
    LjParameters::new(
        Length::new(sigma),
        (first.epsilon_kj_per_mol * second.epsilon_kj_per_mol).sqrt(),
    )
}

fn has_type_pair_overrides(source: &PairwiseNonbonded, rule: CombinationRule) -> MolResult<bool> {
    for high in 0..source.type_count {
        for low in 0..high {
            let actual = table_entry(source, low, high)?;
            let mixed = combine(
                rule,
                table_entry(source, low, low)?,
                table_entry(source, high, high)?,
            );
            let differs = |left: f64, right: f64| {
                (left - right).abs() > LJ_OVERRIDE_TOLERANCE * left.abs().max(right.abs())
            };
            if differs(actual.epsilon_kj_per_mol, mixed.epsilon_kj_per_mol)
                || (actual.epsilon_kj_per_mol != 0.0
                    && differs(actual.sigma.as_nm(), mixed.sigma.as_nm()))
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn merge_frame(
    inputs: &[MergeInput<'_>],
    policy: ConflictPolicy,
    cell: Option<Cell>,
    warnings: &mut Vec<String>,
) -> MolResult<Option<Frame>> {
    let frames = inputs
        .iter()
        .filter_map(|input| input.frame)
        .collect::<Vec<_>>();
    if frames.is_empty() {
        return Ok(None);
    }
    if frames.len() != inputs.len() {
        return Err(MolError::invalid(
            "either every merge input or none must provide coordinates",
        ));
    }
    let time_of = |frame: &Frame| (frame.step(), frame.time().map(Time::as_ps));
    for (index, frame) in frames.iter().enumerate().skip(1) {
        if time_of(frame) != time_of(frames[0]) {
            conflict(policy, "step or time", index, warnings)?;
        }
    }
    let mut merged = Frame::new(
        frames
            .iter()
            .flat_map(|frame| frame.positions())
            .copied()
            .collect(),
    )?;
    let velocities = frames
        .iter()
        .map(|frame| frame.velocities())
        .collect::<Option<Vec<_>>>();
    if velocities.is_none() && frames.iter().any(|frame| frame.velocities().is_some()) {
        warnings.push("velocities were dropped because some inputs have none".to_owned());
    }
    merged.set_velocities(velocities.map(|parts| parts.concat()))?;
    if frames.iter().any(|frame| frame.forces().is_some()) {
        if let [frame] = frames.as_slice() {
            merged.set_forces(frame.forces().map(<[f64]>::to_vec))?;
        } else {
            warnings.push(
                "forces were dropped because they lack the interactions between inputs".to_owned(),
            );
        }
    }
    merged.set_step(frames[0].step());
    merged.set_time(frames[0].time())?;
    merged.set_cell(cell.or_else(|| frames[0].cell().copied()))?;
    Ok(Some(merged))
}

fn shift_term(term: &PotentialTerm, offset: usize, grid_offset: usize) -> MolResult<PotentialTerm> {
    let mut shifted = term.clone();
    for atom in shifted.atoms_mut() {
        *atom = shift_atom(*atom, offset)?;
    }
    if let PotentialTerm::Cmap { grid, .. } = &mut shifted {
        *grid += grid_offset;
    }
    Ok(shifted)
}

fn shift_atoms<const N: usize>(atoms: [AtomId; N], offset: usize) -> MolResult<[AtomId; N]> {
    let mut shifted = atoms;
    for atom in &mut shifted {
        *atom = shift_atom(*atom, offset)?;
    }
    Ok(shifted)
}

fn shift_atom(atom: AtomId, offset: usize) -> MolResult<AtomId> {
    AtomId::from_index(atom.index() + offset)
        .ok_or_else(|| MolError::invalid("too many merged atoms"))
}

fn residue_at(index: usize) -> MolResult<ResidueId> {
    ResidueId::from_index(index).ok_or_else(|| MolError::invalid("too many merged residues"))
}

fn chain_at(index: usize) -> MolResult<ChainId> {
    ChainId::from_index(index).ok_or_else(|| MolError::invalid("too many merged chains"))
}
