mod fixtures;
mod fuzz;
mod native;
mod package;
mod resource;
mod validation;

use std::io;
use std::path::{Path, PathBuf};

fn workspace_root() -> io::Result<PathBuf> {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .map(Path::to_path_buf)
        .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "workspace root not found"))
}

fn output_path(args: &mut impl Iterator<Item = String>) -> io::Result<Option<PathBuf>> {
    match args.next() {
        None => Ok(None),
        Some(flag) if flag == "--output" => args
            .next()
            .map(|value| Some(PathBuf::from(value)))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "--output requires a path")),
        Some(value) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unexpected argument: {value}"),
        )),
    }
}

fn run() -> io::Result<()> {
    let root = workspace_root()?;
    let mut args = std::env::args().skip(1);
    let command = args.next().unwrap_or_else(|| "verify-fixtures".to_owned());
    match command.as_str() {
        "verify-fixtures" => fixtures::verify(&root),
        "resource" => {
            let output = output_path(&mut args)?;
            resource::run(&root, output.as_deref())
        }
        "package" => {
            let output = output_path(&mut args)?;
            package::run(&root, output.as_deref())
        }
        "validate-engines" => {
            let mut output = None;
            let mut require_all = false;
            while let Some(argument) = args.next() {
                match argument.as_str() {
                    "--output" => {
                        output = Some(args.next().map(PathBuf::from).ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "--output requires a path")
                        })?);
                    }
                    "--require-all" => require_all = true,
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("unexpected validate-engines argument {other}"),
                        ))
                    }
                }
            }
            validation::run(&root, output.as_deref(), require_all)
        }
        "validate-native" => native::run(&root),
        "fuzz" => fuzz::run(&root, &fuzz::Options::parse(&root, args)?),
        "fuzz-worker" => fuzz::worker(&root, &args.collect::<Vec<_>>()),
        "help" | "-h" | "--help" => {
            println!("Molecular SDK xtask\n\ncommands:\n  verify-fixtures\n  resource [--output PATH]\n  package [--output DIR]\n  validate-engines [--output PATH] [--require-all]\n  validate-native\n  fuzz [--seconds N] [--jobs N] [--seed N] [--first CASE] [--save DIR]");
            Ok(())
        }
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unknown xtask command: {other}"),
        )),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("xtask: {error}");
        std::process::exit(1);
    }
}
