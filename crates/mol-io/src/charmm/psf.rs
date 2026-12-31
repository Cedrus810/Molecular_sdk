//! CHARMM PSF parser for the XPLOR/EXT/CMAP subset.

use std::collections::HashMap;

use mol_core::{MolError, MolResult};

#[derive(Debug, Clone)]
pub(crate) struct CharmmAtom {
    pub serial: usize,
    pub segment: String,
    pub residue_number: i32,
    pub residue_name: String,
    pub name: String,
    pub atom_type: String,
    pub charge: f64,
    pub mass: f64,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct CharmmPsf {
    pub atoms: Vec<CharmmAtom>,
    pub bonds: Vec<[usize; 2]>,
    pub angles: Vec<[usize; 3]>,
    pub dihedrals: Vec<[usize; 4]>,
    pub impropers: Vec<[usize; 4]>,
    pub cmap_terms: Vec<[usize; 8]>,
}

pub(crate) fn parse(text: &str, max_atoms: usize) -> MolResult<CharmmPsf> {
    let lines = text.lines().collect::<Vec<_>>();
    let Some(title) = lines.first() else {
        return Err(MolError::invalid("CHARMM PSF is empty"));
    };
    let upper = title.to_ascii_uppercase();
    if upper.contains("DRUDE") || upper.contains("CHEQ") {
        return Err(MolError::unsupported(
            "DRUDE and CHEQ PSF files are outside the declared subset",
        ));
    }
    let xplor = upper.split_whitespace().any(|flag| flag == "XPLOR");
    let mut psf = CharmmPsf::default();
    let mut section = String::new();
    let mut expected = 0_usize;
    let mut atom_count = 0_usize;
    let mut integers = Vec::<i64>::new();
    let mut atom_serials = HashMap::<usize, usize>::new();

    for (line_index, line) in lines.iter().enumerate().skip(1) {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(marker) = trimmed.find('!') {
            if matches!(
                section.as_str(),
                "NBOND" | "NTHETA" | "NPHI" | "NIMPHI" | "NCRTERM" | "NDON" | "NACC" | "NNB"
            ) {
                finish_integer_section(&section, expected, &integers, &mut psf)?;
                integers.clear();
            }
            let before = trimmed[..marker].split_whitespace().collect::<Vec<_>>();
            let after = trimmed[marker + 1..].trim();
            let name = after
                .split([':', ' ', '\t'])
                .next()
                .unwrap_or("")
                .to_ascii_uppercase();
            if matches!(name.as_str(), "NGRP" | "MOLNT") {
                section = name;
                continue;
            }
            if name == "NUMLP" {
                let count = before
                    .first()
                    .and_then(|value| value.parse::<usize>().ok())
                    .unwrap_or(0);
                if count != 0 {
                    return Err(MolError::unsupported(
                        "CHARMM lone-pair PSF files are not supported",
                    ));
                }
                section.clear();
                continue;
            }
            if name == "NTITLE" {
                section.clear();
                continue;
            }
            if !before.is_empty() {
                expected = before[0].parse::<usize>().map_err(|_| {
                    MolError::invalid(format!(
                        "invalid PSF section count on line {}",
                        line_index + 1
                    ))
                })?;
            } else {
                expected = 0;
            }
            integers.clear();
            section = name;
            if section == "NATOM" {
                if expected > max_atoms {
                    return Err(MolError::invalid(
                        "CHARMM PSF atom count exceeds the configured limit",
                    ));
                }
                atom_count = expected;
                psf.atoms.reserve(expected);
            }
            continue;
        }
        match section.as_str() {
            "NATOM" => {
                let atom = parse_atom(line, xplor, line_index + 1)?;
                let serial = atom.serial;
                if atom_serials.insert(serial, psf.atoms.len()).is_some() {
                    return Err(MolError::invalid(format!(
                        "duplicate PSF atom serial {serial}"
                    )));
                }
                psf.atoms.push(atom);
            }
            "NBOND" | "NTHETA" | "NPHI" | "NIMPHI" | "NCRTERM" | "NDON" | "NACC" | "NNB" => {
                for field in trimmed.split_whitespace() {
                    integers.push(field.parse::<i64>().map_err(|_| {
                        MolError::invalid(format!("invalid PSF integer on line {}", line_index + 1))
                    })?);
                }
            }
            "NGRP" | "MOLNT" => {}
            "" => {}
            _ => {
                return Err(MolError::unsupported(format!(
                    "unsupported CHARMM PSF section {section}"
                )));
            }
        }
    }
    if psf.atoms.is_empty() {
        return Err(MolError::invalid("CHARMM PSF contains no atoms"));
    }
    if matches!(
        section.as_str(),
        "NBOND" | "NTHETA" | "NPHI" | "NIMPHI" | "NCRTERM" | "NDON" | "NACC" | "NNB"
    ) {
        finish_integer_section(&section, expected, &integers, &mut psf)?;
    } else if !section.is_empty() {
        return Err(MolError::invalid(format!(
            "PSF section {section} is truncated"
        )));
    }
    if psf.atoms.len() != atom_count {
        return Err(MolError::invalid(format!(
            "PSF declares {atom_count} atoms but lists {}",
            psf.atoms.len()
        )));
    }
    for (index, atom) in psf.atoms.iter().enumerate() {
        if atom.serial != index + 1 {
            return Err(MolError::invalid(
                "PSF atom serials must be consecutive from one",
            ));
        }
    }
    Ok(psf)
}

fn parse_atom(line: &str, xplor: bool, line_number: usize) -> MolResult<CharmmAtom> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if xplor {
        if fields.len() < 8 {
            return Err(MolError::invalid(format!(
                "invalid XPLOR PSF atom on line {line_number}"
            )));
        }
        let atom_type = fields[5];
        if atom_type.parse::<f64>().is_ok() {
            return Err(MolError::unsupported(
                "numeric PSF atom types require RTF resolution and are not supported",
            ));
        }
        return Ok(CharmmAtom {
            serial: fields[0]
                .parse()
                .map_err(|_| MolError::invalid("invalid PSF atom serial"))?,
            segment: fields[1].to_owned(),
            residue_number: fields[2]
                .parse()
                .map_err(|_| MolError::invalid("invalid PSF residue number"))?,
            residue_name: fields[3].to_owned(),
            name: fields[4].to_owned(),
            atom_type: atom_type.to_ascii_uppercase(),
            charge: fields[6]
                .parse()
                .map_err(|_| MolError::invalid("invalid PSF atom charge"))?,
            mass: fields[7]
                .parse()
                .map_err(|_| MolError::invalid("invalid PSF atom mass"))?,
        });
    }
    let field = |start: usize, end: usize, name: &str| -> MolResult<&str> {
        line.get(start..end).map(str::trim).ok_or_else(|| {
            MolError::invalid(format!(
                "PSF atom line {line_number} is too short for {name}"
            ))
        })
    };
    let atom_type = field(24, 28, "atom type")?;
    if atom_type.parse::<f64>().is_ok() {
        return Err(MolError::unsupported(
            "numeric PSF atom types require RTF resolution and are not supported",
        ));
    }
    Ok(CharmmAtom {
        serial: field(0, 8, "serial")?
            .parse()
            .map_err(|_| MolError::invalid("invalid PSF atom serial"))?,
        segment: String::new(),
        residue_number: field(12, 20, "residue number")?
            .parse()
            .map_err(|_| MolError::invalid("invalid PSF residue number"))?,
        residue_name: field(8, 12, "residue name")?.to_owned(),
        name: field(20, 24, "atom name")?.to_owned(),
        atom_type: atom_type.to_ascii_uppercase(),
        charge: field(28, 44, "charge")?
            .parse()
            .map_err(|_| MolError::invalid("invalid PSF atom charge"))?,
        mass: field(44, 60, "mass")?
            .parse()
            .map_err(|_| MolError::invalid("invalid PSF atom mass"))?,
    })
}

fn finish_integer_section(
    section: &str,
    expected: usize,
    values: &[i64],
    psf: &mut CharmmPsf,
) -> MolResult<()> {
    let width = match section {
        "NBOND" => 2,
        "NTHETA" => 3,
        "NPHI" | "NIMPHI" => 4,
        "NCRTERM" => 8,
        _ => return Ok(()),
    };
    if Some(values.len()) != expected.checked_mul(width) {
        return Err(MolError::invalid(format!(
            "PSF section {section} declares {expected} entries of {width} atoms but holds {} numbers",
            values.len()
        )));
    }
    let atom_count = psf.atoms.len() as i64;
    let decode = |value: i64| -> MolResult<usize> {
        let value =
            usize::try_from(value).map_err(|_| MolError::invalid("PSF atom index is negative"))?;
        if value == 0 || value > atom_count as usize {
            return Err(MolError::invalid("PSF atom index is out of bounds"));
        }
        Ok(value - 1)
    };
    match section {
        "NBOND" => {
            for chunk in values.as_chunks::<2>().0 {
                psf.bonds.push([decode(chunk[0])?, decode(chunk[1])?]);
            }
        }
        "NTHETA" => {
            for chunk in values.as_chunks::<3>().0 {
                psf.angles
                    .push([decode(chunk[0])?, decode(chunk[1])?, decode(chunk[2])?]);
            }
        }
        "NPHI" => {
            for chunk in values.as_chunks::<4>().0 {
                psf.dihedrals.push([
                    decode(chunk[0])?,
                    decode(chunk[1])?,
                    decode(chunk[2])?,
                    decode(chunk[3])?,
                ]);
            }
        }
        "NIMPHI" => {
            for chunk in values.as_chunks::<4>().0 {
                psf.impropers.push([
                    decode(chunk[0])?,
                    decode(chunk[1])?,
                    decode(chunk[2])?,
                    decode(chunk[3])?,
                ]);
            }
        }
        "NCRTERM" => {
            for chunk in values.as_chunks::<8>().0 {
                let mut term = [0_usize; 8];
                for (index, value) in term.iter_mut().enumerate() {
                    *value = decode(chunk[index])?;
                }
                psf.cmap_terms.push(term);
            }
        }
        _ => {}
    }
    Ok(())
}
