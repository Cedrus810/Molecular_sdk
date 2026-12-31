#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod error;
mod files;
mod geometry;
mod molecules;
mod report;
mod workflow;

use std::path::PathBuf;

use clap::{Parser, Subcommand};

use crate::error::AppError;
use crate::geometry::{rmsd_command, GeometryOptions, PlacementOptions, RmsdRequest};
use crate::workflow::{
    convert, inspect, merge, parameterize, validate, CommandOutput, ConvertRequest,
    ForceFieldOptions, InputOptions, MergeConflict, OutputOptions, SelectionArgs,
    SystemConvertOptions,
};

#[derive(Debug, Parser)]
#[command(name = "mol", version, about = "Molecular SDK CLI")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Inspect a molecular trajectory.
    Inspect {
        input: PathBuf,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
    },
    /// Validate trajectory structure and frame invariants.
    Validate {
        input: PathBuf,
        #[arg(long)]
        structure: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
    },
    /// Keep part of a trajectory or molecular system.
    Slice {
        input: PathBuf,
        /// Frames as start:stop[:step], counted from zero, stop excluded.
        #[arg(long)]
        frames: Option<String>,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[command(flatten)]
        output_options: OutputOptions,
        #[command(flatten)]
        selection: SelectionArgs,
        #[command(flatten)]
        system: SystemConvertOptions,
    },
    /// Convert a trajectory or molecular system between supported formats.
    Convert {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[command(flatten)]
        output_options: OutputOptions,
        #[command(flatten)]
        selection: SelectionArgs,
        #[command(flatten)]
        system: SystemConvertOptions,
    },
    /// Repair, center, wrap, or fit the frames of a trajectory. The operations run in
    /// the order whole, unwrap, center, wrap, fit.
    Transform {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        /// Frames as start:stop[:step], counted from zero, stop excluded.
        #[arg(long)]
        frames: Option<String>,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[command(flatten)]
        output_options: OutputOptions,
        #[command(flatten)]
        selection: SelectionArgs,
        #[command(flatten)]
        geometry: GeometryOptions,
        #[command(flatten)]
        placement: PlacementOptions,
    },
    /// Measure the deviation of --select from a reference after fitting --fit, which
    /// defaults to the same atoms.
    Rmsd {
        input: PathBuf,
        /// Frames as start:stop[:step], counted from zero, stop excluded.
        #[arg(long)]
        frames: Option<String>,
        /// Compare the coordinates as they are.
        #[arg(long, conflicts_with = "fit")]
        no_fit: bool,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[command(flatten)]
        selection: SelectionArgs,
        #[command(flatten)]
        geometry: GeometryOptions,
    },
    /// Merge molecular systems in the given order.
    Merge {
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        #[arg(short, long)]
        output: PathBuf,
        /// Properties to take from the first system when the inputs disagree.
        #[arg(long, value_enum, value_delimiter = ',')]
        use_first: Vec<MergeConflict>,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        system: SystemConvertOptions,
    },
    /// Assign force-field parameters to a structure that has its hydrogens.
    Parameterize {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[command(flatten)]
        force_field: ForceFieldOptions,
        #[command(flatten)]
        system: SystemConvertOptions,
    },
}

fn main() -> std::process::ExitCode {
    let cli = Cli::parse();
    let json = match &cli.command {
        Command::Inspect { json, .. }
        | Command::Validate { json, .. }
        | Command::Slice { json, .. }
        | Command::Convert { json, .. }
        | Command::Merge { json, .. }
        | Command::Transform { json, .. }
        | Command::Rmsd { json, .. }
        | Command::Parameterize { json, .. } => *json,
    };
    match run(cli.command) {
        Ok(output) => {
            if json {
                let rendered =
                    serde_json::to_string_pretty(&output.json()).unwrap_or_else(|error| {
                        format!(
                            "{{\"error\":\"report_serialization_failed\",\"message\":\"{error}\"}}"
                        )
                    });
                println!("{rendered}");
            } else {
                println!("{}", output.summary());
            }
            if output.is_valid() {
                std::process::ExitCode::SUCCESS
            } else {
                std::process::ExitCode::from(3)
            }
        }
        Err(error) => {
            print_error(&error);
            std::process::ExitCode::from(error.code.clamp(1, 255) as u8)
        }
    }
}

fn run(command: Command) -> Result<CommandOutput, AppError> {
    match command {
        Command::Inspect {
            input,
            json: _,
            options,
        } => inspect(&input, options),
        Command::Validate {
            input,
            structure,
            json: _,
            options,
        } => validate(&input, structure.as_deref(), options),
        Command::Slice {
            input,
            frames,
            output,
            report,
            json: _,
            options,
            output_options,
            selection,
            system,
        } => {
            if frames.is_none() && selection.select.is_none() {
                return Err(AppError::new(
                    2,
                    "slice requires --frames, --select, or both",
                ));
            }
            convert(ConvertRequest {
                input: &input,
                output: &output,
                frames: frames.as_deref(),
                report: report.as_deref(),
                input_options: options,
                output_options,
                selection,
                system,
                transform: None,
            })
        }
        Command::Convert {
            input,
            output,
            report,
            json: _,
            options,
            output_options,
            selection,
            system,
        } => convert(ConvertRequest {
            input: &input,
            output: &output,
            frames: None,
            report: report.as_deref(),
            input_options: options,
            output_options,
            selection,
            system,
            transform: None,
        }),
        Command::Transform {
            input,
            output,
            frames,
            report,
            json: _,
            options,
            output_options,
            selection,
            geometry,
            placement,
        } => {
            let moves = geometry.whole
                || geometry.unwrap
                || geometry.fit.is_some()
                || placement.center.is_some()
                || placement.wrap;
            if !moves {
                return Err(AppError::new(
                    2,
                    "transform requires --whole, --unwrap, --center, --wrap, or --fit",
                ));
            }
            convert(ConvertRequest {
                input: &input,
                output: &output,
                frames: frames.as_deref(),
                report: report.as_deref(),
                input_options: options,
                output_options,
                selection,
                system: SystemConvertOptions::default(),
                transform: Some((geometry, placement)),
            })
        }
        Command::Rmsd {
            input,
            frames,
            no_fit,
            report,
            json: _,
            options,
            selection,
            geometry,
        } => rmsd_command(RmsdRequest {
            input: &input,
            frames: frames.as_deref(),
            report: report.as_deref(),
            input_options: options,
            selection,
            geometry,
            no_fit,
        }),
        Command::Merge {
            inputs,
            output,
            use_first,
            report,
            json: _,
            system,
        } => merge(&inputs, &output, report.as_deref(), &use_first, &system),
        Command::Parameterize {
            input,
            output,
            report,
            json: _,
            options,
            force_field,
            system,
        } => parameterize(
            &input,
            &output,
            report.as_deref(),
            options,
            &force_field,
            &system,
        ),
    }
}

fn print_error(error: &AppError) {
    if let Some(diagnostic) = &error.diagnostic {
        let json = serde_json::json!({
            "error": diagnostic.code,
            "message": diagnostic.message,
            "path": diagnostic.path,
            "line": diagnostic.line,
            "column": diagnostic.column,
            "frame": diagnostic.frame,
            "dataset_path": diagnostic.dataset_path,
        });
        let rendered = serde_json::to_string_pretty(&json).unwrap_or_else(|error| {
            format!("{{\"error\":\"diagnostic_serialization_failed\",\"message\":\"{error}\"}}")
        });
        eprintln!("{rendered}");
    } else {
        eprintln!("error: {}", error.message);
    }
}
