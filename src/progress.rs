//! Progress events of [`crate::PlanetBuilder::build_with_progress`].

/// Stage of the pipeline, in build order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BuildStage {
    /// [`crate::WorldGraph::new`].
    Graph,
    /// [`crate::TectonicsLayer::generate`].
    Tectonics,
    /// [`crate::ElevationLayer::generate`].
    Elevation,
    /// [`crate::ClimateLayer::generate`].
    Climate,
    /// [`crate::HydrologyLayer::generate`].
    Hydrology,
    /// [`crate::ClimateLayer::update`].
    ClimateUpdate,
    /// [`crate::BiomeLayer::generate`].
    Biomes,
    /// [`crate::RegionLayer::generate`].
    Regions,
}

impl BuildStage {
    /// Number of stages.
    pub const COUNT: u32 = 8;
}

/// Step of [`BuildStage::Graph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GraphStep {
    /// Generators, triangulation and Lloyd relaxation.
    Mesh,
    /// Distances, sides, areas and tangent frames.
    Metrics,
}

/// Step of [`BuildStage::Tectonics`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TectonicsStep {
    /// Continental crust noise.
    Continents,
    /// Plate growth.
    Plates,
    /// Plate boundaries and their kinds.
    Boundaries,
    /// Uplift around the boundaries.
    Uplift,
}

/// Step of [`BuildStage::Elevation`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElevationStep {
    /// Raw height field.
    Field,
    /// Relaxation and extreme detail.
    Relaxation,
    /// One iteration of the fluvial erosion, numbered from 0.
    Erosion(u32),
    /// Valley carving and sediment transport.
    Valleys,
    /// Ocean mask.
    Ocean,
}

/// Step of [`BuildStage::Climate`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClimateStep {
    /// Prevailing winds and ocean currents.
    Winds,
    /// Sea temperatures, first temperature pass and thermal winds.
    ThermalWinds,
    /// Temperatures.
    Temperature,
    /// Moisture cycle.
    Moisture,
}

/// Step of [`BuildStage::Hydrology`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HydrologyStep {
    /// Flood and water balance, numbered from 0 (three of them).
    Drainage(u32),
    /// Outlet carving.
    Carving,
    /// Residual lake smoothing.
    Smoothing,
    /// River straightening and the final network.
    Network,
}

/// Step of [`BuildStage::Regions`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegionStep {
    /// Land masses and oceans.
    Masses,
    /// Mountain ranges.
    Ranges,
    /// Drainage basins.
    Basins,
    /// Biome areas.
    BiomeAreas,
}

/// Step within a stage.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BuildStep {
    /// Step of [`BuildStage::Graph`].
    Graph(GraphStep),
    /// Step of [`BuildStage::Tectonics`].
    Tectonics(TectonicsStep),
    /// Step of [`BuildStage::Elevation`].
    Elevation(ElevationStep),
    /// Step of [`BuildStage::Climate`].
    Climate(ClimateStep),
    /// Step of [`BuildStage::Hydrology`].
    Hydrology(HydrologyStep),
    /// The only step of [`BuildStage::ClimateUpdate`].
    ClimateUpdate,
    /// The only step of [`BuildStage::Biomes`].
    Biomes,
    /// Step of [`BuildStage::Regions`].
    Regions(RegionStep),
}

/// A step about to start: step `step_index` of `step_count` (from 1) of stage `stage_index`
/// of `stage_count` (from 1). The counts are known before the build, from the configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuildEvent {
    /// Stage the step belongs to.
    pub stage: BuildStage,
    /// Position of the stage, from 1.
    pub stage_index: u32,
    /// Number of stages.
    pub stage_count: u32,
    /// The step.
    pub step: BuildStep,
    /// Position of the step in its stage, from 1.
    pub step_index: u32,
    /// Number of steps of the stage.
    pub step_count: u32,
}

/// Sends the events of one stage to an optional observer.
pub(crate) struct Progress<'a> {
    observer: Option<&'a mut dyn FnMut(BuildEvent)>,
    stage: BuildStage,
    step_index: u32,
    step_count: u32,
}

impl<'a> Progress<'a> {
    /// Progress with no observer, for the stages run on their own.
    pub(crate) fn none() -> Self {
        Self {
            observer: None,
            stage: BuildStage::Graph,
            step_index: 0,
            step_count: 0,
        }
    }

    /// Progress of `stage`, made of `step_count` steps, sent to `observer`.
    pub(crate) fn new(
        observer: &'a mut dyn FnMut(BuildEvent),
        stage: BuildStage,
        step_count: u32,
    ) -> Self {
        Self {
            observer: Some(observer),
            stage,
            step_index: 0,
            step_count,
        }
    }

    /// Reports that `step` starts.
    pub(crate) fn step(&mut self, step: BuildStep) {
        if let Some(observer) = self.observer.as_mut() {
            self.step_index += 1;
            observer(BuildEvent {
                stage: self.stage,
                stage_index: self.stage as u32 + 1,
                stage_count: BuildStage::COUNT,
                step,
                step_index: self.step_index,
                step_count: self.step_count,
            });
        }
    }
}
