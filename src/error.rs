use std::fmt;

/// Why a world could not be generated.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum WorldgenError {
    /// A parameter is out of its valid range.
    InvalidParameter {
        /// Name of the parameter.
        name: &'static str,
        /// The range or condition it violates.
        reason: &'static str,
    },
    /// The generated mesh breaks a geometric invariant, e.g. a non-positive area or side.
    DegenerateMesh(&'static str),
    /// An iterative solver did not settle within its bound of iterations.
    NotConverged(&'static str),
}

impl fmt::Display for WorldgenError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { name, reason } => write!(f, "invalid `{name}`: {reason}"),
            Self::DegenerateMesh(reason) => write!(f, "degenerate mesh: {reason}"),
            Self::NotConverged(what) => write!(f, "{what} did not converge"),
        }
    }
}

impl std::error::Error for WorldgenError {}
