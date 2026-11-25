//! Elevation: crust freeboard, tectonic uplift and fractal detail, relaxed, with the sea level
//! set by area and the result normalized around it.

mod erosion;
mod field;
mod ocean;

use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;
use serde::{Deserialize, Serialize};

use crate::progress::{BuildStep, ElevationStep, Progress};
use crate::tectonics::{MAX_OCTAVES, MAX_PARAMETER};
use crate::{TectonicsLayer, WorldGraph, WorldgenError, quantile, seed};

/// Parameters of the elevation field.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct ElevationConfig {
    /// Fraction of the surface area below sea level.
    pub ocean_ratio: f32,
    /// Height of continental crust over oceanic crust, before uplift and detail.
    pub continental_freeboard: f32,
    /// Half-width, in continentality units, of the slope from oceanic to continental crust.
    pub shelf_width: f32,
    /// Height of the ranges along active continental margins, where the plate moves the crust
    /// towards the ocean; 0 skips them.
    pub active_margin_height: f32,
    /// Geodesic distance inland, in planet radii, of the crest of those ranges.
    pub active_margin_distance: f32,
    /// Geodesic half-width, in planet radii, of those ranges.
    pub active_margin_width: f32,
    /// Smallest cosine between the plate motion and the direction out of the continent for a
    /// margin to be active.
    pub active_margin_threshold: f32,
    /// Base frequency of the fractal detail noise.
    pub noise_frequency: f32,
    /// Octaves of the fractal detail noise.
    pub noise_octaves: u32,
    /// Amplitude decay per octave of the fractal detail noise.
    pub noise_persistence: f32,
    /// Frequency growth per octave of the fractal detail noise.
    pub noise_lacunarity: f32,
    /// Weight of the fractal detail noise.
    pub noise_weight: f32,
    /// How much strong uplift damps the detail noise (0: not at all).
    pub tectonic_dominance: f32,
    /// Passes of the relaxation that moves each cell towards the mean of its neighbors.
    pub relaxation_passes: u32,
    /// Share of the way to that mean covered by each pass, in `[0, 1]`.
    pub relaxation_strength: f32,
    /// Frequency of the high-frequency detail added to mountains and sea floors.
    pub detail_noise_frequency: f32,
    /// Weight of that detail; 0 skips it.
    pub detail_noise_weight: f32,
    /// Area fraction, from the top and from the bottom, that counts as mountain or deep floor.
    pub detail_extreme_fraction: f32,
    /// Area fraction, at each end, clipped as outliers before normalizing.
    pub outlier_clip_fraction: f32,
    /// Smallest raw height above sea level that maps to the top of the land scale.
    pub relief_span: f32,
    /// Smallest share of the sea area a connected sea needs to be ocean; smaller enclosed seas,
    /// except the largest and those reaching the edge of the map, are left to hydrology as
    /// depressions.
    pub min_ocean_fraction: f32,
    /// Iterations of the fluvial erosion that carves branching valleys; 0 skips it.
    pub erosion_iterations: u32,
    /// Relative amplitude, in `[0, 1]`, of the per-cell noise on the uplift that the erosion
    /// amplifies into branching valleys.
    pub erosion_uplift_noise: f32,
    /// Depth of the valleys carved along the drainage, per unit of the logarithm of the
    /// drained area, at height 1; it scales with the square of the height.
    pub valley_depth: f32,
    /// Sediment a cell carries per unit of slope and of the square root of its drained area.
    pub sediment_capacity: f32,
    /// Passes of sediment transport down the drainage; 0 skips it.
    pub sediment_passes: u32,
}

impl Default for ElevationConfig {
    fn default() -> Self {
        Self {
            ocean_ratio: 0.7,
            continental_freeboard: 0.5,
            shelf_width: 0.05,
            active_margin_height: 0.3,
            active_margin_distance: 0.04,
            active_margin_width: 0.03,
            active_margin_threshold: 0.5,
            noise_frequency: 1.3,
            noise_octaves: 3,
            noise_persistence: 0.5,
            noise_lacunarity: 2.0,
            noise_weight: 0.8,
            tectonic_dominance: 2.0,
            relaxation_passes: 6,
            relaxation_strength: 0.35,
            detail_noise_frequency: 6.0,
            detail_noise_weight: 0.05,
            detail_extreme_fraction: 0.15,
            outlier_clip_fraction: 0.005,
            relief_span: 0.8,
            min_ocean_fraction: 0.05,
            erosion_iterations: 20,
            erosion_uplift_noise: 0.8,
            valley_depth: 0.6,
            sediment_capacity: 0.3,
            sediment_passes: 2,
        }
    }
}

impl ElevationConfig {
    pub(crate) fn validate(&self) -> Result<(), WorldgenError> {
        let invalid = |name, reason| Err(WorldgenError::InvalidParameter { name, reason });
        if !(self.ocean_ratio > 0.0 && self.ocean_ratio < 1.0) {
            return invalid("ocean_ratio", "must be in (0, 1)");
        }
        let fractions = [
            ("relaxation_strength", self.relaxation_strength),
            ("detail_extreme_fraction", self.detail_extreme_fraction),
            ("erosion_uplift_noise", self.erosion_uplift_noise),
            ("min_ocean_fraction", self.min_ocean_fraction),
        ];
        for (name, value) in fractions {
            if !(0.0..=1.0).contains(&value) {
                return invalid(name, "must be in [0, 1]");
            }
        }
        let clip_limit = self.ocean_ratio.min(1.0 - self.ocean_ratio);
        if !(self.outlier_clip_fraction >= 0.0 && self.outlier_clip_fraction < clip_limit) {
            return invalid(
                "outlier_clip_fraction",
                "must be in [0, min(ocean_ratio, 1 - ocean_ratio))",
            );
        }
        if !(-1.0..=1.0).contains(&self.active_margin_threshold) {
            return invalid("active_margin_threshold", "must be in [-1, 1]");
        }
        if !(0.001..=MAX_PARAMETER).contains(&self.active_margin_width) {
            return invalid("active_margin_width", "must be in [0.001, 1000]");
        }
        let non_negative = [
            ("continental_freeboard", self.continental_freeboard),
            ("active_margin_height", self.active_margin_height),
            ("active_margin_distance", self.active_margin_distance),
            ("valley_depth", self.valley_depth),
            ("sediment_capacity", self.sediment_capacity),
            ("shelf_width", self.shelf_width),
            ("noise_frequency", self.noise_frequency),
            ("noise_persistence", self.noise_persistence),
            ("noise_lacunarity", self.noise_lacunarity),
            ("noise_weight", self.noise_weight),
            ("tectonic_dominance", self.tectonic_dominance),
            ("detail_noise_frequency", self.detail_noise_frequency),
            ("detail_noise_weight", self.detail_noise_weight),
            ("relief_span", self.relief_span),
        ];
        for (name, value) in non_negative {
            if !(0.0..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [0, 1000]");
            }
        }
        if self.erosion_iterations > MAX_PARAMETER as u32 {
            return invalid("erosion_iterations", "must be at most 1000");
        }
        if self.sediment_passes > MAX_PARAMETER as u32 {
            return invalid("sediment_passes", "must be at most 1000");
        }
        if !(1..=MAX_OCTAVES).contains(&self.noise_octaves) {
            return invalid("noise_octaves", "must be in [1, 16]");
        }
        let finest = f64::from(self.noise_frequency)
            * libm::pow(
                f64::from(self.noise_lacunarity),
                f64::from(self.noise_octaves - 1),
            );
        if finest > 1e6 {
            return invalid(
                "noise_lacunarity",
                "noise_frequency * noise_lacunarity^(noise_octaves - 1) must be at most 1e6",
            );
        }
        Ok(())
    }
}

/// Output of the elevation stage: heights normalized around sea level and the ocean mask.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElevationLayer {
    cell_elevation: Vec<f32>,
    cell_is_ocean: Vec<bool>,
}

impl ElevationLayer {
    /// Generates the elevation of `graph` from its `tectonics`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or `tectonics` was
    /// generated on another graph.
    pub fn generate(
        graph: &WorldGraph,
        tectonics: &TectonicsLayer,
        config: &ElevationConfig,
        seed: u64,
    ) -> Result<Self, WorldgenError> {
        Self::generate_with(graph, tectonics, config, seed, &mut Progress::none())
    }

    /// Number of steps [`Self::generate_with`] reports.
    pub(crate) fn step_count(config: &ElevationConfig) -> u32 {
        let erosion = config.erosion_iterations;
        3 + if erosion > 0 { erosion + 1 } else { 0 }
    }

    /// [`Self::generate`], reporting its steps to `progress`.
    pub(crate) fn generate_with(
        graph: &WorldGraph,
        tectonics: &TectonicsLayer,
        config: &ElevationConfig,
        seed: u64,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        config.validate()?;
        if tectonics.cell_plate().len() != graph.cell_count() as usize {
            return Err(WorldgenError::InvalidParameter {
                name: "tectonics",
                reason: "was generated on another graph",
            });
        }
        let mut rng = Pcg64::seed_from_u64(seed::sub_seed(seed, seed::ELEVATION));
        progress.step(BuildStep::Elevation(ElevationStep::Field));
        let mut raw = field::raw(graph, tectonics, config, rng.next_u32());
        progress.step(BuildStep::Elevation(ElevationStep::Relaxation));
        field::relax(graph, &mut raw, config);
        field::add_extreme_detail(graph, &mut raw, config, rng.next_u32());

        let areas = graph.cell_area();
        let clip = config.outlier_clip_fraction;
        let [sea, low, high] =
            quantile::area_quantiles(&raw, areas, [config.ocean_ratio, clip, 1.0 - clip]);
        let low = low.min(sea);
        let high = (sea + config.relief_span).max(high).max(sea);
        let normalize = |value: f32, from: f32, to: f32| {
            if to <= from {
                0.0
            } else {
                ((value - from) / (to - from)).clamp(0.0, 1.0)
            }
        };
        let mut cell_elevation: Vec<f32> = raw
            .iter()
            .map(|&v| {
                if v > sea {
                    normalize(v, sea, high)
                } else {
                    normalize(v, low, sea) - 1.0
                }
            })
            .collect();
        erosion::erode(graph, &mut cell_elevation, config, rng.next_u32(), progress);
        progress.step(BuildStep::Elevation(ElevationStep::Ocean));
        let cell_is_ocean =
            ocean::ocean(graph, tectonics, &cell_elevation, config.min_ocean_fraction);
        Ok(Self {
            cell_elevation,
            cell_is_ocean,
        })
    }

    /// Elevation of each cell: `(0, 1]` above sea level, `[-1, 0]` at or below it.
    pub fn cell_elevation(&self) -> &[f32] {
        &self.cell_elevation
    }

    /// True for cells below sea level that are connected to oceanic crust below sea level;
    /// other cells below sea level are inland depressions.
    pub fn cell_is_ocean(&self) -> &[bool] {
        &self.cell_is_ocean
    }
}
