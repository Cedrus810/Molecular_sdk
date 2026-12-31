use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::error::AppError;

static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

pub struct PendingFile {
    path: PathBuf,
    file: Option<fs::File>,
    committed: bool,
}

/// A group of outputs that becomes visible only when all of them succeed.
#[derive(Default)]
pub struct PendingGroup {
    files: Vec<(PendingFile, PathBuf)>,
}

impl PendingGroup {
    pub fn push(&mut self, pending: PendingFile, output: &Path) {
        self.files.push((pending, output.to_path_buf()));
    }

    pub fn commit(self) -> Result<(), AppError> {
        let mut committed = Vec::new();
        for (pending, output) in self.files {
            if let Err(error) = pending.commit(&output) {
                for path in committed {
                    let _ = fs::remove_file(path);
                }
                return Err(error);
            }
            committed.push(output);
        }
        Ok(())
    }
}

impl PendingFile {
    pub fn create(output: &Path) -> Result<Self, AppError> {
        let mut pending = Self::create_path(output)?;
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&pending.path)?;
        pending.file = Some(file);
        Ok(pending)
    }

    pub fn create_path(output: &Path) -> Result<Self, AppError> {
        reject_existing_output(output)?;
        let parent = output.parent().unwrap_or_else(|| Path::new("."));
        let file_name = output
            .file_name()
            .ok_or_else(|| AppError::new(2, "output path must include a file name"))?;
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_err(|error| AppError::new(5, error.to_string()))?
            .as_nanos();
        let counter = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let temp_name = format!(".{}.{}.{}.tmp", file_name.to_string_lossy(), nonce, counter);
        let path = parent.join(temp_name);
        Ok(Self {
            path,
            file: None,
            committed: false,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn file_mut(&mut self) -> &mut fs::File {
        match self.file.as_mut() {
            Some(file) => file,
            None => unreachable!("pending file is open until commit"),
        }
    }

    pub fn commit(mut self, output: &Path) -> Result<(), AppError> {
        match self.file.as_mut() {
            Some(file) => {
                file.flush()?;
                file.sync_all()?;
            }
            // Written by path; make sure the content reached the disk.
            None => fs::File::open(&self.path)?.sync_all()?,
        }
        drop(self.file.take());
        fs::hard_link(&self.path, output).map_err(|error| {
            AppError::new(
                5,
                format!("cannot commit output {}: {error}", output.display()),
            )
        })?;
        self.committed = true;
        fs::remove_file(&self.path)?;
        Ok(())
    }
}

impl Drop for PendingFile {
    fn drop(&mut self) {
        if !self.committed {
            let _ = fs::remove_file(&self.path);
        }
    }
}

pub fn reject_existing_output(output: &Path) -> Result<(), AppError> {
    if output.exists() {
        return Err(AppError::new(
            5,
            format!("output already exists: {}", output.display()),
        ));
    }
    Ok(())
}

pub fn reject_same_file(input: &Path, output: &Path) -> Result<(), AppError> {
    if input == output {
        return Err(AppError::new(2, "input and output must be different files"));
    }
    if let (Ok(input), Ok(output)) = (fs::canonicalize(input), fs::canonicalize(output)) {
        if input == output {
            return Err(AppError::new(2, "input and output must be different files"));
        }
    }
    Ok(())
}
