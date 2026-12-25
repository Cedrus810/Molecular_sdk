#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod error;
mod files;
mod report;
mod workflow;

use std::path::PathBuf;

use clap::{Parser, Subcommand};

use crate::error::AppError;
use crate::workflow::{
    convert, inspect, validate, CommandOutput, GromacsMethodArg, InputOptions, OpenMmMethodArg,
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
    /// Select and write a frame range.
    Slice {
        input: PathBuf,
        #[arg(long)]
        frames: String,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[arg(long, default_value_t = 1000.0)]
        xtc_precision: f32,
    },
    /// Convert a trajectory between supported formats.
    Convert {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long)]
        coordinates: Option<PathBuf>,
        #[arg(long)]
        output_coordinates: Option<PathBuf>,
        #[arg(long)]
        output_mdp: Option<PathBuf>,
        #[arg(long)]
        mdp: Option<PathBuf>,
        #[arg(long)]
        include_dir: Vec<PathBuf>,
        #[arg(long, value_delimiter = ',')]
        allow_loss: Vec<molecular_sdk::LossKind>,
        #[arg(long, value_enum)]
        openmm_method: Option<OpenMmMethodArg>,
        #[arg(long, value_enum)]
        gromacs_method: Option<GromacsMethodArg>,
        #[arg(long)]
        cutoff_nm: Option<f64>,
        #[arg(long)]
        rf_dielectric: Option<f64>,
        #[arg(long)]
        report: Option<PathBuf>,
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        options: InputOptions,
        #[arg(long, default_value_t = 1000.0)]
        xtc_precision: f32,
    },
}

fn main() -> std::process::ExitCode {
    let cli = Cli::parse();
    let json = match &cli.command {
        Command::Inspect { json, .. }
        | Command::Validate { json, .. }
        | Command::Slice { json, .. }
        | Command::Convert { json, .. } => *json,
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
            xtc_precision,
        } => convert(
            &input,
            &output,
            Some(&frames),
            report.as_deref(),
            options,
            xtc_precision,
            SystemConvertOptions::default(),
        ),
        Command::Convert {
            input,
            output,
            coordinates,
            output_coordinates,
            output_mdp,
            mdp,
            include_dir,
            allow_loss,
            openmm_method,
            gromacs_method,
            cutoff_nm,
            rf_dielectric,
            report,
            json: _,
            options,
            xtc_precision,
        } => convert(
            &input,
            &output,
            None,
            report.as_deref(),
            options,
            xtc_precision,
            SystemConvertOptions {
                coordinates,
                output_coordinates,
                output_mdp,
                mdp,
                include_dirs: include_dir,
                allow_loss,
                openmm_method,
                gromacs_method,
                cutoff_nm,
                rf_dielectric,
            },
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
