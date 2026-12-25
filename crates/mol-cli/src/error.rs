use molecular_sdk::{Diagnostic, MolError};

#[derive(Debug)]
pub struct AppError {
    pub code: i32,
    pub message: String,
    pub diagnostic: Option<Box<Diagnostic>>,
}

impl AppError {
    pub fn new(code: i32, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
            diagnostic: None,
        }
    }

    pub fn from_mol(error: MolError, unsupported_code: i32) -> Self {
        match error {
            MolError::Diagnostic { diagnostic } => Self {
                code: 3,
                message: diagnostic.message.clone(),
                diagnostic: Some(diagnostic),
            },
            MolError::Unsupported(message) => Self::new(unsupported_code, message),
            MolError::Io(message) => Self::new(5, message),
            MolError::InvalidData { message } | MolError::AtPath { message, .. } => {
                Self::new(3, message)
            }
        }
    }
}

impl From<std::io::Error> for AppError {
    fn from(error: std::io::Error) -> Self {
        Self::new(5, error.to_string())
    }
}
