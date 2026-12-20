//! Error type for the crate.

/// Errors returned by `phospho-velocity`.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A covariance matrix was not positive definite, even after jitter.
    #[error("covariance matrix is not positive definite (pivot {index})")]
    NotPositiveDefinite {
        /// Index of the failing pivot.
        index: usize,
    },
    /// Input data failed validation.
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// The input file's tool/format could not be identified unambiguously.
    #[error("format detection: {0}")]
    Detection(String),
    /// The experimental design could not be resolved.
    #[error("experimental design: {0}")]
    Design(String),
    /// Hyperparameter optimisation failed.
    #[error("hyperparameter optimisation failed: {0}")]
    Optimisation(String),
    /// I/O error.
    #[error(transparent)]
    Io(#[from] std::io::Error),
    /// CSV parse/write error.
    #[error(transparent)]
    Csv(#[from] csv::Error),
    /// JSON error.
    #[error(transparent)]
    Json(#[from] serde_json::Error),
}

/// Crate result alias.
pub type Result<T> = std::result::Result<T, Error>;
