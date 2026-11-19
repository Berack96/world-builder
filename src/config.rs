use serde::{Deserialize, Serialize};

/// Parameters of the generation stages, with sensible defaults; consumers load it from any
/// format through `serde`, the library reads no files.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct WorldgenConfig {}
