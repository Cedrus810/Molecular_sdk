//! mmCIF coordinate reader for the declared `_atom_site` subset.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Read;

use mol_core::{
    BondOrder, Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity,
};

use crate::mmcif::tokenizer::{parse, CifDocument, CifValue, CifValueKind};
use crate::{
    altloc, AltLocChoice, AltLocPolicy, CanonicalParticleIds, Capabilities, Format, MetadataBond,
    ParticleMetadata, ReadStatus, StructureMetadata, TrajectoryReader,
};

#[derive(Debug, Clone)]
pub struct MmcifReadOptions {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for MmcifReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_atoms: 1_000_000,
        }
    }
}

pub struct MmcifReader<R> {
    reader: Option<R>,
    options: MmcifReadOptions,
    alternate_locations: AltLocPolicy,
    frames: Vec<Frame>,
    metadata: Option<StructureMetadata>,
    names: Vec<String>,
    choices: Vec<AltLocChoice>,
    choices_by_frame: Vec<Vec<AltLocChoice>>,
    extra_warnings: Vec<String>,
    frame_index: usize,
    loaded: bool,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: Read> MmcifReader<R> {
    pub fn new(reader: R) -> Self {
        Self::with_options(reader, MmcifReadOptions::default())
    }

    pub fn with_options(reader: R, options: MmcifReadOptions) -> Self {
        Self {
            reader: Some(reader),
            options,
            alternate_locations: AltLocPolicy::default(),
            frames: Vec::new(),
            metadata: None,
            names: Vec::new(),
            choices: Vec::new(),
            choices_by_frame: Vec::new(),
            extra_warnings: Vec::new(),
            frame_index: 0,
            loaded: false,
            terminated: false,
            diagnostic: None,
        }
    }

    pub fn with_alternate_locations(mut self, policy: AltLocPolicy) -> Self {
        self.alternate_locations = policy;
        self
    }

    pub fn frame_index(&self) -> u64 {
        self.frame_index as u64
    }

    pub fn alternate_location_choices(&self) -> &[AltLocChoice] {
        &self.choices
    }

    fn load(&mut self) -> MolResult<()> {
        let reader = self
            .reader
            .take()
            .ok_or_else(|| MolError::io("mmCIF reader has already consumed its input"))?;
        let mut text = String::new();
        reader
            .take((self.options.max_input_bytes as u64).saturating_add(1))
            .read_to_string(&mut text)
            .map_err(|error| MolError::invalid(format!("cannot read mmCIF input: {error}")))?;
        if text.len() > self.options.max_input_bytes {
            return Err(MolError::invalid("mmCIF input exceeds the size limit"));
        }
        let document = parse(&text)?;
        let parsed = ParsedMmcif::read(document, &self.options, self.alternate_locations)?;
        self.frames = parsed.frames;
        self.metadata = Some(parsed.metadata);
        self.names = parsed.names;
        self.choices_by_frame = parsed.choices;
        self.extra_warnings = parsed.warnings;
        self.loaded = true;
        Ok(())
    }
}

impl<R: Read> TrajectoryReader for MmcifReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Mmcif.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        if !self.loaded {
            if let Err(error) = self.load() {
                self.terminated = true;
                if let MolError::Diagnostic { diagnostic } = &error {
                    self.diagnostic = Some((**diagnostic).clone());
                }
                *frame = Frame::empty();
                return Err(error);
            }
        }
        let Some(next) = self.frames.get(self.frame_index) else {
            self.terminated = true;
            return Ok(ReadStatus::End);
        };
        *frame = next.clone();
        self.choices = self.choices_by_frame[self.frame_index].clone();
        self.frame_index += 1;
        self.diagnostic = None;
        Ok(ReadStatus::Ready)
    }

    fn particle_names(&self) -> Option<&[String]> {
        self.loaded.then_some(self.names.as_slice())
    }

    fn structure_metadata(&self) -> Option<&StructureMetadata> {
        self.metadata.as_ref()
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        self.extra_warnings
            .iter()
            .cloned()
            .chain(altloc::warnings(&self.choices))
            .collect()
    }
}

struct ParsedMmcif {
    frames: Vec<Frame>,
    metadata: StructureMetadata,
    names: Vec<String>,
    choices: Vec<Vec<AltLocChoice>>,
    warnings: Vec<String>,
}

type Row<'a> = [(&'a str, &'a CifValue)];
type AtomKey = (Option<String>, Option<i32>, String);

impl ParsedMmcif {
    fn read(
        document: CifDocument,
        options: &MmcifReadOptions,
        alternate_locations: AltLocPolicy,
    ) -> MolResult<Self> {
        let atom_rows = document.category("atom_site");
        if atom_rows.is_empty() {
            return Err(invalid("mmCIF contains no _atom_site rows", 1, 1));
        }
        let cell = read_cell(&document)?;
        let mut raw_frames = Vec::new();
        let mut current = RawFrame::default();
        let mut current_model = None;
        for row in &atom_rows {
            let model = optional_number::<u64>(row, "_atom_site.pdbx_pdb_model_num", 1)?;
            if current_model.is_some_and(|previous| previous != model) {
                if current.particles.is_empty() {
                    return Err(invalid(
                        "mmCIF model contains no atoms",
                        row[0].1.line,
                        row[0].1.column,
                    ));
                }
                raw_frames.push(std::mem::take(&mut current));
            }
            current_model = Some(model);
            let particle = read_particle(row)?;
            let xyz = [
                required_number::<f64>(row, "_atom_site.cartn_x")? / 10.0,
                required_number::<f64>(row, "_atom_site.cartn_y")? / 10.0,
                required_number::<f64>(row, "_atom_site.cartn_z")? / 10.0,
            ];
            let occupancy = optional_number::<f64>(row, "_atom_site.occupancy", 1.0)?;
            if !occupancy.is_finite() {
                return Err(invalid(
                    "mmCIF occupancy is not finite",
                    row[0].1.line,
                    row[0].1.column,
                ));
            }
            let label = optional_char(row, "_atom_site.label_alt_id")?;
            if label.is_some() && alternate_locations == AltLocPolicy::Reject {
                return Err(invalid(
                    "mmCIF atom has alternate locations; choose a conformer with an AltLocPolicy (CLI: --altloc)",
                    row[0].1.line,
                    row[0].1.column,
                ));
            }
            current.positions.extend_from_slice(&xyz);
            current.alternates.push((label, occupancy));
            current.particles.push(particle);
            current.lines.push((row[0].1.line, row[0].1.column));
            if current.particles.len() > options.max_atoms {
                return Err(invalid(
                    "mmCIF atom count exceeds the limit",
                    row[0].1.line,
                    row[0].1.column,
                ));
            }
        }
        if current.particles.is_empty() {
            return Err(invalid("mmCIF contains no atoms", 1, 1));
        }
        raw_frames.push(current);

        let mut frames = Vec::with_capacity(raw_frames.len());
        let mut choices_by_frame = Vec::with_capacity(raw_frames.len());
        let mut metadata: Option<StructureMetadata> = None;
        let mut aliases = HashMap::<AtomKey, HashSet<usize>>::new();
        for mut raw in raw_frames {
            let mut source_numbers = HashSet::new();
            for (particle, (line, column)) in raw.particles.iter().zip(&raw.lines) {
                if let Some(source) = particle.source_number {
                    if !source_numbers.insert(source) {
                        return Err(invalid(
                            format!("duplicate mmCIF atom id {source}"),
                            *line,
                            *column,
                        ));
                    }
                }
            }
            let mut choices = Vec::new();
            if raw.alternates.iter().any(|(label, _)| label.is_some()) {
                altloc::select_alternates(
                    &mut raw.positions,
                    &raw.alternates,
                    &mut raw.particles,
                    alternate_locations,
                    &mut choices,
                );
            }
            let mut frame = Frame::empty();
            frame.set_positions(raw.positions)?;
            frame.set_cell(cell)?;
            let frame_metadata = StructureMetadata {
                particles: raw.particles,
                bonds: Vec::new(),
            };
            if metadata.as_ref().is_some_and(|previous| {
                !same_particles(&previous.particles, &frame_metadata.particles)
            }) {
                return Err(invalid(
                    "mmCIF particle metadata changed between models",
                    1,
                    1,
                ));
            }
            if metadata.is_none() {
                metadata = Some(frame_metadata.clone());
                collect_aliases(&frame_metadata, &mut aliases);
            }
            frames.push(frame);
            choices_by_frame.push(choices);
        }
        let mut metadata = metadata.ok_or_else(|| MolError::invalid("mmCIF contains no atoms"))?;
        let (bonds, warnings) = read_connections(&document, &aliases)?;
        metadata.bonds = bonds;
        let names = metadata
            .particles
            .iter()
            .map(|atom| atom.name.clone())
            .collect();
        Ok(Self {
            frames,
            metadata,
            names,
            choices: choices_by_frame,
            warnings,
        })
    }
}

#[derive(Default)]
struct RawFrame {
    positions: Vec<f64>,
    alternates: Vec<(Option<char>, f64)>,
    particles: Vec<ParticleMetadata>,
    lines: Vec<(usize, usize)>,
}

fn invalid(message: impl Into<String>, line: usize, column: usize) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_text_position(line.max(1), column.max(1))
            .with_field("mmcif"),
    )
}

fn value<'a>(row: &'a Row<'_>, tag: &str) -> Option<&'a CifValue> {
    row.iter()
        .find_map(|(name, value)| (*name == tag).then_some(*value))
}

fn optional_text<'a>(row: &'a Row<'_>, tag: &str) -> Option<&'a str> {
    value(row, tag)
        .filter(|value| !value.is_missing() && !value.text.is_empty())
        .map(|value| value.text.as_str())
}

fn required_text<'a>(row: &'a Row<'_>, tag: &str) -> MolResult<&'a str> {
    optional_text(row, tag).ok_or_else(|| {
        let (line, column) = row
            .first()
            .map_or((1, 1), |(_, value)| (value.line, value.column));
        invalid(format!("mmCIF requires non-missing {tag}"), line, column)
    })
}

fn optional_number<T: std::str::FromStr>(row: &Row<'_>, tag: &str, default: T) -> MolResult<T> {
    let Some(text) = optional_text(row, tag) else {
        return Ok(default);
    };
    let value = value(row, tag).unwrap_or_else(|| unreachable!());
    text.parse::<T>().map_err(|_| {
        invalid(
            format!("invalid mmCIF numeric value for {tag}: {text}"),
            value.line,
            value.column,
        )
    })
}

fn optional_number_value<T: std::str::FromStr>(row: &Row<'_>, tag: &str) -> MolResult<Option<T>> {
    let Some(text) = optional_text(row, tag) else {
        return Ok(None);
    };
    let value = value(row, tag).unwrap_or_else(|| unreachable!());
    text.parse::<T>().map(Some).map_err(|_| {
        invalid(
            format!("invalid mmCIF numeric value for {tag}: {text}"),
            value.line,
            value.column,
        )
    })
}

fn required_number<T: std::str::FromStr>(row: &Row<'_>, tag: &str) -> MolResult<T> {
    let text = required_text(row, tag)?;
    let value = value(row, tag).unwrap_or_else(|| unreachable!());
    text.parse::<T>().map_err(|_| {
        invalid(
            format!("invalid mmCIF numeric value for {tag}: {text}"),
            value.line,
            value.column,
        )
    })
}

fn optional_char(row: &Row<'_>, tag: &str) -> MolResult<Option<char>> {
    let Some(text) = optional_text(row, tag) else {
        return Ok(None);
    };
    let mut chars = text.chars();
    let first = chars.next().unwrap_or(' ');
    if chars.next().is_some() || first.is_whitespace() || first.is_control() {
        let value = value(row, tag).unwrap_or_else(|| unreachable!());
        return Err(invalid(
            format!("mmCIF {tag} must be one non-whitespace character"),
            value.line,
            value.column,
        ));
    }
    Ok(Some(first))
}

fn same_particles(first: &[ParticleMetadata], second: &[ParticleMetadata]) -> bool {
    first.len() == second.len()
        && first.iter().zip(second).all(|(left, right)| {
            left.name == right.name
                && left.element == right.element
                && left.residue_name == right.residue_name
                && left.residue_number == right.residue_number
                && left.insertion_code == right.insertion_code
                && left.chain_id == right.chain_id
                && left.formal_charge == right.formal_charge
                && left.canonical == right.canonical
        })
}

fn read_particle(row: &Row<'_>) -> MolResult<ParticleMetadata> {
    let name = optional_text(row, "_atom_site.auth_atom_id")
        .or_else(|| optional_text(row, "_atom_site.label_atom_id"))
        .ok_or_else(|| {
            let (line, column) = row
                .first()
                .map_or((1, 1), |(_, value)| (value.line, value.column));
            invalid("mmCIF atom name is missing", line, column)
        })?
        .to_owned();
    let residue_name = optional_text(row, "_atom_site.auth_comp_id")
        .or_else(|| optional_text(row, "_atom_site.label_comp_id"))
        .map(str::to_owned);
    let chain_id = optional_text(row, "_atom_site.auth_asym_id")
        .or_else(|| optional_text(row, "_atom_site.label_asym_id"))
        .map(str::to_owned);
    let residue_number = match optional_text(row, "_atom_site.auth_seq_id") {
        Some(text) => Some(parse_residue_number(row, "_atom_site.auth_seq_id", text)?),
        None => optional_text(row, "_atom_site.label_seq_id")
            .map(|text| parse_residue_number(row, "_atom_site.label_seq_id", text))
            .transpose()?,
    };
    let source_number = optional_number_value::<u32>(row, "_atom_site.id")?;
    let element = optional_text(row, "_atom_site.type_symbol")
        .map(|text| text.to_ascii_lowercase())
        .or_else(|| infer_element(&name));
    let insertion_code = optional_char(row, "_atom_site.pdbx_pdb_ins_code")?;
    let formal_charge = optional_number_value::<f64>(row, "_atom_site.pdbx_formal_charge")?;
    if formal_charge.is_some_and(|value| !value.is_finite()) {
        let (line, column) = row
            .first()
            .map_or((1, 1), |(_, value)| (value.line, value.column));
        return Err(invalid("mmCIF formal charge is not finite", line, column));
    }
    let canonical = match (
        optional_text(row, "_atom_site.label_asym_id"),
        optional_text(row, "_atom_site.label_seq_id"),
        optional_text(row, "_atom_site.label_entity_id"),
    ) {
        (Some(asym_id), seq_id, Some(entity_id)) => Some(CanonicalParticleIds {
            atom_id: optional_text(row, "_atom_site.label_atom_id")
                .unwrap_or(name.as_str())
                .to_owned(),
            asym_id: asym_id.to_owned(),
            seq_id: seq_id
                .map(|text| parse_residue_number(row, "_atom_site.label_seq_id", text))
                .transpose()?,
            entity_id: entity_id.to_owned(),
        }),
        _ => None,
    };
    Ok(ParticleMetadata {
        name,
        element,
        residue_name,
        residue_number,
        insertion_code,
        chain_id,
        source_number,
        formal_charge,
        canonical,
    })
}

fn parse_residue_number(row: &Row<'_>, tag: &str, text: &str) -> MolResult<i32> {
    text.parse::<i32>().map_err(|_| {
        let value = value(row, tag).unwrap_or_else(|| unreachable!());
        invalid(
            format!("invalid mmCIF residue number for {tag}: {text}"),
            value.line,
            value.column,
        )
    })
}

fn infer_element(name: &str) -> Option<String> {
    let trimmed = name.trim_start_matches(|character: char| character.is_ascii_digit());
    trimmed
        .chars()
        .next()
        .map(|value| value.to_ascii_lowercase().to_string())
}

fn read_cell(document: &CifDocument) -> MolResult<Option<Cell>> {
    let rows = document.category("cell");
    if rows.is_empty() {
        return Ok(None);
    }
    let get = |tag: &str| -> MolResult<Option<&CifValue>> {
        for row in &rows {
            if let Some(value) = value(row, tag) {
                return Ok(Some(value));
            }
        }
        Ok(None)
    };
    let tags = [
        "_cell.length_a",
        "_cell.length_b",
        "_cell.length_c",
        "_cell.angle_alpha",
        "_cell.angle_beta",
        "_cell.angle_gamma",
    ];
    let values = tags
        .iter()
        .map(|tag| get(tag))
        .collect::<MolResult<Vec<_>>>()?;
    if values.iter().all(Option::is_none) {
        return Ok(None);
    }
    if values.iter().any(Option::is_none) {
        return Err(invalid("mmCIF _cell is partially missing", 1, 1));
    }
    if values.iter().flatten().all(|value| {
        matches!(
            value.kind,
            CifValueKind::Unknown | CifValueKind::NotApplicable
        )
    }) {
        return Ok(None);
    }
    let number = |index: usize| -> MolResult<f64> {
        let value = values[index].unwrap_or_else(|| unreachable!());
        value.text.parse::<f64>().map_err(|_| {
            invalid(
                format!("invalid mmCIF cell value for {}", tags[index]),
                value.line,
                value.column,
            )
        })
    };
    let lengths = [number(0)?, number(1)?, number(2)?];
    let angles = [
        number(3)?.to_radians(),
        number(4)?.to_radians(),
        number(5)?.to_radians(),
    ];
    if lengths == [1.0, 1.0, 1.0]
        && angles
            .iter()
            .zip([90.0_f64.to_radians(); 3])
            .all(|(left, right)| (left - right).abs() < 1.0e-12)
    {
        return Ok(None);
    }
    if lengths.iter().any(|value| *value <= 0.0)
        || angles
            .iter()
            .any(|angle| !(0.0..std::f64::consts::PI).contains(angle))
    {
        return Err(invalid("invalid mmCIF cell lengths or angles", 1, 1));
    }
    let [a, b, c] = lengths.map(|value| value / 10.0);
    let [alpha, beta, gamma] = angles;
    let sin_gamma = gamma.sin();
    let cx = c * beta.cos();
    let cy = c * (alpha.cos() - beta.cos() * gamma.cos()) / sin_gamma;
    let cz_squared = c * c - cx * cx - cy * cy;
    if cz_squared <= 0.0 {
        return Err(invalid("mmCIF defines a degenerate cell", 1, 1));
    }
    Cell::new(
        [
            [a, 0.0, 0.0],
            [b * gamma.cos(), b * sin_gamma, 0.0],
            [cx, cy, cz_squared.sqrt()],
        ],
        [Periodicity::Periodic; 3],
    )
    .map(Some)
    .map_err(|error| invalid(error.to_string(), 1, 1))
}

fn collect_aliases(metadata: &StructureMetadata, aliases: &mut HashMap<AtomKey, HashSet<usize>>) {
    for (index, particle) in metadata.particles.iter().enumerate() {
        aliases
            .entry((
                particle.chain_id.clone(),
                particle.residue_number,
                particle.name.clone(),
            ))
            .or_default()
            .insert(index);
        if let Some(canonical) = &particle.canonical {
            aliases
                .entry((
                    Some(canonical.asym_id.clone()),
                    canonical.seq_id,
                    canonical.atom_id.clone(),
                ))
                .or_default()
                .insert(index);
        }
    }
}

fn read_connections(
    document: &CifDocument,
    aliases: &HashMap<AtomKey, HashSet<usize>>,
) -> MolResult<(Vec<MetadataBond>, Vec<String>)> {
    let rows = document.category("struct_conn");
    if rows.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let resolve = |row: &Row<'_>, partner: &str| -> MolResult<Option<usize>> {
        let label = (
            optional_text(row, &format!("_struct_conn.{partner}_label_asym_id")),
            optional_text(row, &format!("_struct_conn.{partner}_label_seq_id")),
            optional_text(row, &format!("_struct_conn.{partner}_label_atom_id")),
        );
        let author = (
            optional_text(row, &format!("_struct_conn.{partner}_auth_asym_id")),
            optional_text(row, &format!("_struct_conn.{partner}_auth_seq_id")),
            optional_text(row, &format!("_struct_conn.{partner}_auth_atom_id")),
        );
        let key =
            |parts: (Option<&str>, Option<&str>, Option<&str>)| -> MolResult<Option<AtomKey>> {
                match (parts.0, parts.1, parts.2) {
                    (Some(chain), sequence, Some(name)) => {
                        let sequence = sequence
                            .map(|text| {
                                text.parse::<i32>().map_err(|_| {
                                    invalid(
                                        "invalid mmCIF struct_conn residue number",
                                        row[0].1.line,
                                        row[0].1.column,
                                    )
                                })
                            })
                            .transpose()?;
                        Ok(Some((Some(chain.to_owned()), sequence, name.to_owned())))
                    }
                    _ => Ok(None),
                }
            };
        if let Some(key) = key(label)? {
            if let Some(index) = resolve_key(key, aliases)? {
                return Ok(Some(index));
            }
        }
        if let Some(key) = key(author)? {
            return resolve_key(key, aliases);
        }
        Err(invalid(
            format!("mmCIF struct_conn cannot identify {partner}"),
            row[0].1.line,
            row[0].1.column,
        ))
    };
    let mut bonds = Vec::new();
    let mut skipped_types = BTreeMap::<String, usize>::new();
    let mut symmetry_skipped = 0;
    for row in &rows {
        let kind = required_text(row, "_struct_conn.conn_type_id")?.to_ascii_lowercase();
        if !kind.starts_with("covale") && kind != "disulf" {
            *skipped_types.entry(kind).or_default() += 1;
            continue;
        }
        let first_symmetry = optional_text(row, "_struct_conn.ptnr1_symmetry");
        let second_symmetry = optional_text(row, "_struct_conn.ptnr2_symmetry");
        if first_symmetry != second_symmetry {
            symmetry_skipped += 1;
            continue;
        }
        let Some(first) = resolve(row, "ptnr1")? else {
            return Err(invalid(
                "mmCIF struct_conn endpoint is unknown",
                row[0].1.line,
                row[0].1.column,
            ));
        };
        let Some(second) = resolve(row, "ptnr2")? else {
            return Err(invalid(
                "mmCIF struct_conn endpoint is unknown",
                row[0].1.line,
                row[0].1.column,
            ));
        };
        if first == second {
            return Err(invalid(
                "mmCIF struct_conn connects an atom to itself",
                row[0].1.line,
                row[0].1.column,
            ));
        }
        bonds.push(MetadataBond {
            first,
            second,
            order: if kind == "disulf" {
                BondOrder::Single
            } else {
                BondOrder::Unknown
            },
        });
    }
    bonds.sort_by_key(|bond| (bond.first.min(bond.second), bond.first.max(bond.second)));
    bonds.dedup_by_key(|bond| (bond.first.min(bond.second), bond.first.max(bond.second)));
    let mut warnings = Vec::new();
    for (kind, count) in skipped_types {
        warnings.push(format!(
            "mmCIF struct_conn: skipped {count} connection(s) of unsupported type {kind}"
        ));
    }
    if symmetry_skipped > 0 {
        warnings.push(format!(
            "mmCIF struct_conn: skipped {symmetry_skipped} bond(s) between different symmetry images"
        ));
    }
    Ok((bonds, warnings))
}

fn resolve_key(
    key: AtomKey,
    aliases: &HashMap<AtomKey, HashSet<usize>>,
) -> MolResult<Option<usize>> {
    let Some(sources) = aliases.get(&key) else {
        return Ok(None);
    };
    let indexes = sources;
    match indexes.len() {
        0 => Ok(None),
        1 => Ok(indexes.iter().next().copied()),
        _ => Err(invalid("mmCIF struct_conn endpoint is ambiguous", 1, 1)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const BASIC: &str = concat!(
        "data_test\n",
        "_cell.length_a 10\n_cell.length_b 11\n_cell.length_c 12\n",
        "_cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90\n",
        "loop_\n",
        "_atom_site.label_atom_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n",
        "_atom_site.label_entity_id\n_atom_site.auth_atom_id\n_atom_site.auth_comp_id\n",
        "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.id\n_atom_site.type_symbol\n",
        "_atom_site.cartn_x\n_atom_site.cartn_y\n_atom_site.cartn_z\n",
        "CA A 1 1 CA GLY A 7 10 C 1.0 2.0 3.0\n",
        "O A 1 1 O GLY A 7 20 O 2.0 2.0 3.0\n",
        "loop_\n_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n",
        "_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n",
        "_struct_conn.ptnr1_symmetry\n_struct_conn.ptnr2_label_asym_id\n",
        "_struct_conn.ptnr2_label_seq_id\n_struct_conn.ptnr2_label_atom_id\n",
        "_struct_conn.ptnr2_symmetry\n",
        "covale A 1 CA 1_555 A 1 O 1_555\n",
        "metalc A 1 CA 1_555 A 1 O 1_555\n",
        "covale A 1 CA 1_555 A 1 O 2_555\n",
    );

    #[test]
    fn reads_author_and_canonical_ids_cell_and_connections() {
        let mut reader = MmcifReader::new(Cursor::new(BASIC));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.positions(), &[0.1, 0.2, 0.3, 0.2, 0.2, 0.3]);
        assert_eq!(frame.cell().unwrap().vectors[0], [1.0, 0.0, 0.0]);
        let metadata = reader.structure_metadata().unwrap();
        assert_eq!(metadata.particles[0].chain_id.as_deref(), Some("A"));
        assert_eq!(metadata.particles[0].residue_number, Some(7));
        assert_eq!(metadata.particles[0].source_number, Some(10));
        let canonical = metadata.particles[0].canonical.as_ref().unwrap();
        assert_eq!(
            (canonical.asym_id.as_str(), canonical.seq_id),
            ("A", Some(1))
        );
        assert_eq!(canonical.atom_id, "CA");
        assert_eq!(metadata.bonds.len(), 1);
        assert_eq!((metadata.bonds[0].first, metadata.bonds[0].second), (0, 1));
        let warnings = reader.warnings().join("\n");
        assert!(warnings.contains("metalc"));
        assert!(warnings.contains("symmetry images"));
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn reads_multiple_models_and_rejects_changed_metadata() {
        let input = concat!(
            "data_x\nloop_\n_atom_site.id\n_atom_site.auth_atom_id\n",
            "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.pdbx_PDB_model_num\n",
            "_atom_site.cartn_x\n_atom_site.cartn_y\n_atom_site.cartn_z\n",
            "1 C A 1 1 0 0 0\n1 C A 1 2 1 0 0\n",
        );
        let mut reader = MmcifReader::new(Cursor::new(input));
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.positions(), &[0.0, 0.0, 0.0]);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.positions(), &[0.1, 0.0, 0.0]);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);

        let changed = input.replace("1 C A 1 2", "1 O A 1 2");
        let mut reader = MmcifReader::new(Cursor::new(changed));
        assert!(reader.read_into(&mut frame).is_err());
    }

    #[test]
    fn selects_alternate_locations_and_keeps_author_residue_numbers() {
        let input = concat!(
            "data_x\nloop_\n_atom_site.id\n_atom_site.auth_atom_id\n",
            "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.label_alt_id\n",
            "_atom_site.occupancy\n_atom_site.cartn_x\n_atom_site.cartn_y\n_atom_site.cartn_z\n",
            "1 N A -3 . 1.0 0 0 0\n2 CA A -3 A 0.4 1 0 0\n",
            "3 CA A -3 B 0.6 2 0 0\n",
        );
        let mut rejected = MmcifReader::new(Cursor::new(input));
        assert!(rejected.read_into(&mut Frame::empty()).is_err());
        let read = |policy| {
            let mut reader = MmcifReader::new(Cursor::new(input)).with_alternate_locations(policy);
            let mut frame = Frame::empty();
            reader.read_into(&mut frame).unwrap();
            (frame, reader)
        };
        let (frame, reader) = read(AltLocPolicy::HighestOccupancy);
        assert_eq!(frame.positions(), &[0.0, 0.0, 0.0, 0.2, 0.0, 0.0]);
        assert_eq!(reader.alternate_location_choices()[0].label, 'B');
        assert_eq!(
            reader.structure_metadata().unwrap().particles[1].residue_number,
            Some(-3)
        );

        let (frame, _) = read(AltLocPolicy::Label('A'));
        assert_eq!(frame.positions(), &[0.0, 0.0, 0.0, 0.1, 0.0, 0.0]);
    }

    #[test]
    fn rejects_duplicate_ids_and_multi_character_altloc() {
        let duplicate = concat!(
            "data_x\nloop_\n_atom_site.id\n_atom_site.auth_atom_id\n",
            "_atom_site.cartn_x\n_atom_site.cartn_y\n_atom_site.cartn_z\n",
            "1 C 0 0 0\n1 O 1 0 0\n",
        );
        assert!(MmcifReader::new(Cursor::new(duplicate))
            .read_into(&mut Frame::empty())
            .is_err());
        let altloc = duplicate.replace("1 O 1 0 0", "2 O 1 0 0").replace(
            "_atom_site.cartn_x",
            "_atom_site.label_alt_id\n_atom_site.cartn_x",
        );
        assert!(MmcifReader::new(Cursor::new(altloc))
            .read_into(&mut Frame::empty())
            .is_err());
    }
}
