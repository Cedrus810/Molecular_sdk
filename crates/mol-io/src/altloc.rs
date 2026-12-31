//! Alternate-conformer selection shared by structured coordinate formats.

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::ParticleMetadata;

/// How atoms with alternate locations are read.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum AltLocPolicy {
    /// Fail rather than pick a conformer silently.
    #[default]
    Reject,
    /// Keep the conformer with the highest mean occupancy in each residue; the
    /// first label wins a tie.
    HighestOccupancy,
    /// Keep this label, or the highest occupancy in residues that lack it.
    Label(char),
}

/// The conformer kept for one residue.
#[derive(Debug, Clone, PartialEq)]
pub struct AltLocChoice {
    pub chain_id: Option<String>,
    pub residue_number: Option<i32>,
    pub insertion_code: Option<char>,
    pub label: char,
    /// Mean occupancy of the atoms with this label.
    pub occupancy: f64,
    pub rejected: Vec<char>,
}

type ResidueKey = (Option<String>, Option<i32>, Option<char>);

fn residue_key(particle: &ParticleMetadata) -> ResidueKey {
    (
        particle.chain_id.clone(),
        particle.residue_number,
        particle.insertion_code,
    )
}

/// Keeps one conformer per residue and returns the source numbers of dropped atoms.
pub(crate) fn select_alternates(
    positions: &mut Vec<f64>,
    alternates: &[(Option<char>, f64)],
    particles: &mut Vec<ParticleMetadata>,
    policy: AltLocPolicy,
    choices: &mut Vec<AltLocChoice>,
) -> HashSet<u32> {
    let mut residues = HashMap::<ResidueKey, BTreeMap<char, (f64, usize)>>::new();
    let mut order = Vec::new();
    for (particle, (label, occupancy)) in particles.iter().zip(alternates) {
        if let Some(label) = label {
            let labels = residues.entry(residue_key(particle)).or_insert_with(|| {
                order.push(residue_key(particle));
                BTreeMap::new()
            });
            let total = labels.entry(*label).or_default();
            total.0 += occupancy;
            total.1 += 1;
        }
    }
    let mut chosen = HashMap::new();
    choices.clear();
    for residue in order {
        let mut labels = residues[&residue]
            .iter()
            .map(|(label, (sum, count))| (*label, sum / *count as f64))
            .collect::<Vec<_>>();
        labels.sort_by(|first, second| second.1.total_cmp(&first.1));
        let requested = match policy {
            AltLocPolicy::Label(wanted) => labels.iter().find(|(label, _)| *label == wanted),
            _ => None,
        };
        let (label, occupancy) = *requested.unwrap_or(&labels[0]);
        choices.push(AltLocChoice {
            chain_id: residue.0.clone(),
            residue_number: residue.1,
            insertion_code: residue.2,
            label,
            occupancy,
            rejected: labels
                .iter()
                .map(|(other, _)| *other)
                .filter(|other| *other != label)
                .collect(),
        });
        chosen.insert(residue, label);
    }

    let mut dropped = HashSet::new();
    let mut kept_particles = Vec::with_capacity(particles.len());
    let mut kept_positions = Vec::with_capacity(positions.len());
    for (index, particle) in particles.drain(..).enumerate() {
        let label = alternates[index].0;
        if label.is_none() || label == chosen.get(&residue_key(&particle)).copied() {
            kept_positions.extend_from_slice(&positions[index * 3..index * 3 + 3]);
            kept_particles.push(particle);
        } else if let Some(source) = particle.source_number {
            dropped.insert(source);
        }
    }
    *particles = kept_particles;
    *positions = kept_positions;
    dropped
}

pub(crate) fn warnings(choices: &[AltLocChoice]) -> Vec<String> {
    choices
        .iter()
        .map(|choice| {
            let rejected = choice
                .rejected
                .iter()
                .map(char::to_string)
                .collect::<Vec<_>>();
            format!(
                "alternate locations: chain {} residue {}{} kept {} (occupancy {:.2}), dropped {}",
                choice.chain_id.as_deref().unwrap_or("-"),
                choice
                    .residue_number
                    .map_or_else(|| "-".to_owned(), |number| number.to_string()),
                choice
                    .insertion_code
                    .map_or_else(String::new, |code| code.to_string()),
                choice.label,
                choice.occupancy,
                if rejected.is_empty() {
                    "none".to_owned()
                } else {
                    rejected.join(", ")
                }
            )
        })
        .collect()
}
