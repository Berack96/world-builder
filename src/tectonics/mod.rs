//! Plate tectonics: continental crust, plate partition, Euler-pole motion, margin
//! classification and the signed uplift that elevation builds on.

mod boundaries;
mod partition;
mod uplift;

use glam::Vec3;
use rand_core::SeedableRng;
use rand_pcg::Pcg64;
use serde::{Deserialize, Serialize};

use crate::{CellId, Tessellation, WorldGraph, WorldgenError, seed};

/// Upper bound of the numeric parameters: larger noise frequencies overflow the noise lattice.
pub(crate) const MAX_PARAMETER: f32 = 1000.0;
/// Upper bound of the noise octaves.
pub(crate) const MAX_OCTAVES: u32 = 16;

/// Parameters of plate tectonics. Widths and offsets are geodesic distances in planet radii.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct TectonicsConfig {
    /// Number of plates.
    pub plate_count: u32,
    /// Spread of the plate growth speeds: 0 grows every plate alike, higher makes sizes uneven.
    pub plate_size_variance: f32,
    /// Frequency of the noise that makes plate margins jagged.
    pub boundary_warp_frequency: f32,
    /// Strength of that noise; 0 gives straight margins.
    pub boundary_warp_strength: f32,
    /// Fraction of the surface area covered by continental crust, independently of the plates.
    pub continental_fraction: f32,
    /// Base frequency of the noise that shapes the continents.
    pub continent_noise_frequency: f32,
    /// Octaves of the noise that shapes the continents.
    pub continent_noise_octaves: u32,
    /// Share of the relative velocity, along the margin normal, above which a margin is
    /// convergent or divergent rather than transform.
    pub transform_threshold: f32,
    /// Strength of the weakest active margin, in `[0, 1]`.
    pub boundary_strength_floor: f32,
    /// Multiplier of the whole uplift field.
    pub uplift_intensity: f32,
    /// Half-width of the range raised by a continental collision.
    pub collision_width: f32,
    /// Distance inland, on the overriding plate, of the volcanic arc or coastal range.
    pub arc_offset: f32,
    /// Half-width of that arc.
    pub arc_width: f32,
    /// Half-width of the trench on the subducting plate.
    pub trench_width: f32,
    /// Decay distance of a mid-ocean ridge.
    pub ridge_width: f32,
    /// Half-width of a continental rift valley.
    pub rift_width: f32,
}

impl Default for TectonicsConfig {
    fn default() -> Self {
        Self {
            plate_count: 12,
            plate_size_variance: 0.8,
            boundary_warp_frequency: 2.0,
            boundary_warp_strength: 3.0,
            continental_fraction: 0.35,
            continent_noise_frequency: 1.5,
            continent_noise_octaves: 4,
            transform_threshold: 0.5,
            boundary_strength_floor: 0.7,
            uplift_intensity: 1.0,
            collision_width: 0.06,
            arc_offset: 0.04,
            arc_width: 0.025,
            trench_width: 0.015,
            ridge_width: 0.08,
            rift_width: 0.02,
        }
    }
}

impl TectonicsConfig {
    fn validate(&self, cell_count: u32) -> Result<(), WorldgenError> {
        let invalid = |name, reason| Err(WorldgenError::InvalidParameter { name, reason });
        if self.plate_count == 0 || self.plate_count > cell_count.min(u32::from(u16::MAX)) {
            return invalid("plate_count", "must be in [1, min(cell count, 65535)]");
        }
        let fractions = [
            ("continental_fraction", self.continental_fraction),
            ("transform_threshold", self.transform_threshold),
            ("boundary_strength_floor", self.boundary_strength_floor),
        ];
        for (name, value) in fractions {
            if !(0.0..=1.0).contains(&value) {
                return invalid(name, "must be in [0, 1]");
            }
        }
        let non_negative = [
            ("plate_size_variance", self.plate_size_variance),
            ("boundary_warp_frequency", self.boundary_warp_frequency),
            ("boundary_warp_strength", self.boundary_warp_strength),
            ("continent_noise_frequency", self.continent_noise_frequency),
            ("uplift_intensity", self.uplift_intensity),
            ("arc_offset", self.arc_offset),
        ];
        for (name, value) in non_negative {
            if !(0.0..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [0, 1000]");
            }
        }
        let positive = [
            ("collision_width", self.collision_width),
            ("arc_width", self.arc_width),
            ("trench_width", self.trench_width),
            ("ridge_width", self.ridge_width),
            ("rift_width", self.rift_width),
        ];
        for (name, value) in positive {
            if !(value > 0.0 && value <= MAX_PARAMETER) {
                return invalid(name, "must be in (0, 1000]");
            }
        }
        if !(1..=MAX_OCTAVES).contains(&self.continent_noise_octaves) {
            return invalid("continent_noise_octaves", "must be in [1, 16]");
        }
        Ok(())
    }
}

/// Kind of crust under a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Crust {
    /// Dense, low-lying crust that subducts.
    Oceanic,
    /// Buoyant crust that does not subduct.
    Continental,
}

/// Kind of plate margin, from the relative motion of the two plates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum BoundaryKind {
    /// The plates slide past each other.
    Transform,
    /// The plates move apart.
    Divergent,
    /// The plates move towards each other.
    Convergent,
}

/// Output of the tectonics stage, per plate and per cell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TectonicsLayer {
    plate_euler_pole: Vec<Vec3>,
    cell_plate: Vec<u16>,
    cell_continentality: Vec<f32>,
    cell_boundary: Vec<Option<BoundaryKind>>,
    cell_uplift: Vec<f32>,
}

impl TectonicsLayer {
    /// Generates the plates of `graph`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or `graph` is not a
    /// sphere: plate motion on planes, tori and rings is not modeled yet.
    pub fn generate(
        graph: &WorldGraph,
        config: &TectonicsConfig,
        seed: u64,
    ) -> Result<Self, WorldgenError> {
        if !matches!(
            graph.tessellation(),
            Tessellation::GoldbergSphere { .. }
                | Tessellation::QuadSphere { .. }
                | Tessellation::VoronoiSphere { .. }
        ) {
            return Err(WorldgenError::InvalidParameter {
                name: "tessellation",
                reason: "tectonics supports only spherical topologies",
            });
        }
        config.validate(graph.cell_count())?;
        let mut rng = Pcg64::seed_from_u64(seed::sub_seed(seed, seed::TECTONICS));

        let continentality = partition::continentality(graph, config, &mut rng);
        let cell_plate = partition::grow_plates(graph, config, &mut rng);
        let plate_euler_pole: Vec<_> = (0..config.plate_count)
            .map(|_| seed::unit_vector(&mut rng))
            .collect();
        let continental: Vec<bool> = continentality.iter().map(|&c| c > 0.0).collect();
        let margins =
            boundaries::classify(graph, config, &cell_plate, &plate_euler_pole, &continental);
        let cell_uplift = uplift::uplift(graph, config, &cell_plate, &margins.sources);

        Ok(Self {
            plate_euler_pole: plate_euler_pole.iter().map(|p| p.as_vec3()).collect(),
            cell_plate,
            cell_continentality: continentality,
            cell_boundary: margins.cell_boundary,
            cell_uplift,
        })
    }

    /// Number of plates.
    pub fn plate_count(&self) -> usize {
        self.plate_euler_pole.len()
    }

    /// Euler pole of each plate, a unit angular velocity: the velocity at a point `p` of the
    /// unit sphere is `pole.cross(p)`.
    pub fn plate_euler_pole(&self) -> &[Vec3] {
        &self.plate_euler_pole
    }

    /// Plate of each cell.
    pub fn cell_plate(&self) -> &[u16] {
        &self.cell_plate
    }

    /// Signed distance from the edge of the continental crust, in noise units: positive on
    /// continental crust.
    pub fn cell_continentality(&self) -> &[f32] {
        &self.cell_continentality
    }

    /// Crust under `cell`.
    pub fn crust(&self, cell: CellId) -> Crust {
        if self.cell_continentality[cell.0 as usize] > 0.0 {
            Crust::Continental
        } else {
            Crust::Oceanic
        }
    }

    /// Most significant margin (convergent, then divergent, then transform) a cell lies on,
    /// `None` inside a plate.
    pub fn cell_boundary(&self) -> &[Option<BoundaryKind>] {
        &self.cell_boundary
    }

    /// Signed uplift of each cell: ranges, arcs and ridges above zero, trenches and rifts below.
    pub fn cell_uplift(&self) -> &[f32] {
        &self.cell_uplift
    }
}
