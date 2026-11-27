use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum GeomError {
    #[error("non-finite coordinate at vertex {index}")]
    NonFinite { index: usize },
    #[error("degenerate (zero-length) edge starting at vertex {index}")]
    DegenerateEdge { index: usize },
    #[error("need at least {min} vertices, got {got}")]
    TooFewVertices { got: usize, min: usize },
    #[error("polygon has (near-)zero signed area")]
    ZeroArea,
    #[error("boundary has no segments")]
    EmptyBoundary,
    #[error("invalid parameter: {0}")]
    InvalidParameter(&'static str),
}
