//! Commands on molecule libraries (SDF and MOL2).

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::Path;

use molecular_sdk::{
    open_molecules, Mol2Writer, MoleculeFormat, MoleculeWriteOptions, MoleculeWriter, SdfWriter,
};

use crate::error::AppError;
use crate::files::{PendingFile, PendingGroup};
use crate::report::{ConversionReport, FieldHandling, MoleculeLibraryReport, MoleculeSummary};
use crate::workflow::{finish_conversion, CommandOutput};

fn open(
    path: &Path,
    format: MoleculeFormat,
) -> Result<Box<dyn molecular_sdk::MoleculeReader>, AppError> {
    let file = File::open(path)
        .map_err(|error| AppError::new(5, format!("cannot open {}: {error}", path.display())))?;
    Ok(open_molecules(BufReader::new(file), format))
}

pub fn inspect(input: &Path, format: MoleculeFormat) -> Result<CommandOutput, AppError> {
    let mut reader = open(input, format)?;
    let mut molecules = Vec::new();
    while let Some(record) = reader
        .read_record()
        .map_err(|error| AppError::from_mol(error, 4))?
    {
        let atoms = &record.structure.atoms;
        molecules.push(MoleculeSummary {
            name: record.name,
            atoms: atoms.len(),
            bonds: record.structure.bonds.len(),
            formal_charge: atoms.iter().map(|atom| atom.formal_charge).sum(),
            partial_charge: record.atoms.iter().map(|atom| atom.partial_charge_e).sum(),
            data: record.data.into_iter().map(|item| item.name).collect(),
            warnings: record.warnings,
        });
    }
    Ok(CommandOutput::Molecules(MoleculeLibraryReport {
        input: input.display().to_string(),
        format,
        molecules,
    }))
}

/// Converts every record. Nothing is written when one of them fails.
pub fn convert(
    input: &Path,
    from: MoleculeFormat,
    output: &Path,
    to: MoleculeFormat,
    drop_chemistry: bool,
    report: Option<&Path>,
) -> Result<CommandOutput, AppError> {
    let failed = |error| AppError::from_mol(error, 4);
    let mut reader = open(input, from)?;
    let mut pending = PendingFile::create(output)?;
    let options = MoleculeWriteOptions {
        drop_unrepresentable: drop_chemistry,
    };
    let mut records = 0;
    let mut warnings = Vec::new();
    let mut losses = Vec::<(String, Vec<String>)>::new();
    {
        let file = BufWriter::new(pending.file_mut());
        let mut writer: Box<dyn MoleculeWriter + '_> = match to {
            MoleculeFormat::Sdf => Box::new(SdfWriter::new(file, options)),
            MoleculeFormat::Mol2 => Box::new(Mol2Writer::new(file, options)),
        };
        while let Some(record) = reader.read_record().map_err(failed)? {
            records += 1;
            let label = if record.name.is_empty() {
                format!("record {records}")
            } else {
                format!("record {records} ({})", record.name)
            };
            for loss in writer.write_record(&record).map_err(|error| {
                let mut error = failed(error);
                error.message = format!("{label}: {}", error.message);
                if !drop_chemistry && error.message.contains("cannot store part of") {
                    error
                        .message
                        .push_str("; add --drop chemistry to leave it out");
                }
                error
            })? {
                match losses.iter_mut().find(|(known, _)| *known == loss) {
                    Some((_, labels)) => labels.push(label.clone()),
                    None => losses.push((loss, vec![label.clone()])),
                }
            }
            warnings.extend(
                record
                    .warnings
                    .into_iter()
                    .map(|warning| format!("{label}: {warning}")),
            );
        }
        writer.finish().map_err(failed)?;
    }
    if records == 0 {
        return Err(AppError::new(
            3,
            format!("{} holds no molecules", input.display()),
        ));
    }
    let conversion = ConversionReport {
        input: input.display().to_string(),
        output: output.display().to_string(),
        input_format: from.into(),
        output_format: to.into(),
        backend: "rust-molecules".to_owned(),
        frames: records,
        particles: None,
        frame_selection: None,
        unit_assumption: None,
        xtc_precision: None,
        field_handling: losses
            .into_iter()
            .map(|(field, labels)| FieldHandling {
                field,
                action: "dropped".to_owned(),
                detail: labels.join(", "),
            })
            .collect(),
        warnings,
        output_coordinates: None,
        output_mdp: None,
        plan: None,
        selection: None,
        merge: None,
        atom_order: None,
        geometry: None,
    };
    let mut outputs = PendingGroup::default();
    outputs.push(pending, output);
    finish_conversion(conversion, outputs, report)
}
