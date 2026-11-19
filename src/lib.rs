//! Deterministic generation of planets and worlds on regular, jittered and Voronoi
//! topologies, independent of any rendering or game engine.

mod config;
mod error;

pub use config::WorldgenConfig;
pub use error::WorldgenError;
