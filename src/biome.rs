//! Biomes: each cell takes the biome of a replaceable table whose ranges hold its temperature,
//! humidity and elevation and whose surface matches it; then cells mostly surrounded by one
//! other biome that fits their surface take it.

use serde::{Deserialize, Serialize};

use crate::{CellId, ClimateLayer, ElevationLayer, HydrologyLayer, WorldGraph, WorldgenError, par};

/// Kind of surface a biome covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Surface {
    /// Every cell.
    Any,
    /// Cells that are neither ocean nor lake.
    Land,
    /// Ocean cells.
    Ocean,
    /// Lake cells.
    Lake,
}

impl Surface {
    fn accepts(self, cell: Surface) -> bool {
        self == Surface::Any || self == cell
    }
}

/// One entry of the biome table: a cell belongs to it when its surface matches and its values
/// lie in every range, bounds included.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Biome {
    /// Name of the biome, for the consumer.
    pub name: String,
    /// Surface the biome covers.
    pub surface: Surface,
    /// Annual mean temperature in °C, `[min, max]`, as [`ClimateLayer::cell_temperature`].
    pub temperature: [f32; 2],
    /// Air humidity, `[min, max]`, as [`ClimateLayer::cell_humidity`].
    pub humidity: [f32; 2],
    /// Elevation, `[min, max]`, as [`HydrologyLayer::cell_elevation`] (sea level at 0).
    pub elevation: [f32; 2],
}

impl Biome {
    fn new(
        name: &str,
        surface: Surface,
        temperature: [f32; 2],
        humidity: [f32; 2],
        elevation: [f32; 2],
    ) -> Self {
        Self {
            name: name.to_string(),
            surface,
            temperature,
            humidity,
            elevation,
        }
    }
}

/// Parameters of the biome stage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct BiomeConfig {
    /// The biome table; it must give every cell at least one biome.
    pub biomes: Vec<Biome>,
    /// Whether cells mostly surrounded by one other biome take it.
    pub smoothing: bool,
}

/// Every temperature, humidity or elevation.
const ALL: [f32; 2] = [-1000.0, 1000.0];
/// Land below the mountains, from the dry depressions below sea level up.
const LOWLAND: [f32; 2] = [-1.0, 0.7];

impl Default for BiomeConfig {
    /// Whittaker-style table: oceans by depth and sea ice, lakes, mountains above 0.7, and the
    /// land below them by temperature belts split by humidity.
    fn default() -> Self {
        use Surface::{Lake, Land, Ocean};
        let biome = Biome::new;
        Self {
            biomes: vec![
                biome("sea ice", Ocean, [-1000.0, -10.0], ALL, ALL),
                biome("deep ocean", Ocean, [-10.0, 1000.0], ALL, [-1000.0, -0.3]),
                biome("shallow sea", Ocean, [-10.0, 1000.0], ALL, [-0.3, 1000.0]),
                biome("lake", Lake, ALL, ALL, ALL),
                biome("mountain", Land, ALL, ALL, [0.7, 1000.0]),
                biome("ice", Land, [-1000.0, -15.0], ALL, LOWLAND),
                biome("tundra", Land, [-15.0, -5.0], ALL, LOWLAND),
                biome("cold steppe", Land, [-5.0, 5.0], [0.0, 0.03], LOWLAND),
                biome("taiga", Land, [-5.0, 5.0], [0.03, 1000.0], LOWLAND),
                biome("temperate desert", Land, [5.0, 18.0], [0.0, 0.02], LOWLAND),
                biome("grassland", Land, [5.0, 18.0], [0.02, 0.15], LOWLAND),
                biome("temperate forest", Land, [5.0, 18.0], [0.15, 0.7], LOWLAND),
                biome(
                    "temperate rainforest",
                    Land,
                    [5.0, 18.0],
                    [0.7, 1000.0],
                    LOWLAND,
                ),
                biome("hot desert", Land, [18.0, 1000.0], [0.0, 0.04], LOWLAND),
                biome("savanna", Land, [18.0, 1000.0], [0.04, 0.2], LOWLAND),
                biome(
                    "tropical forest",
                    Land,
                    [18.0, 1000.0],
                    [0.2, 0.55],
                    LOWLAND,
                ),
                biome(
                    "tropical rainforest",
                    Land,
                    [18.0, 1000.0],
                    [0.55, 1000.0],
                    LOWLAND,
                ),
            ],
            smoothing: true,
        }
    }
}

impl BiomeConfig {
    pub(crate) fn validate(&self) -> Result<(), WorldgenError> {
        let invalid = |reason| {
            Err(WorldgenError::InvalidParameter {
                name: "biomes",
                reason,
            })
        };
        if self.biomes.is_empty() {
            return invalid("must not be empty");
        }
        if self.biomes.len() > usize::from(u16::MAX) {
            return invalid("must hold at most 65535 biomes");
        }
        let ordered = |[min, max]: [f32; 2]| min.is_finite() && max.is_finite() && min <= max;
        if !self
            .biomes
            .iter()
            .all(|b| ordered(b.temperature) && ordered(b.humidity) && ordered(b.elevation))
        {
            return invalid("ranges must be finite, with min <= max");
        }
        Ok(())
    }
}

/// Output of the biome stage, per cell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BiomeLayer {
    cell_biome: Vec<u16>,
}

impl BiomeLayer {
    /// Gives every cell of `graph` a biome of `config.biomes`. Among the biomes holding a cell,
    /// the one whose temperature range is centred closest to the cell's temperature wins, then
    /// humidity, then elevation, then the first in the table. With `config.smoothing`, a cell
    /// whose neighbors are more than half of one other biome that fits its surface takes it,
    /// until no cell changes.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if the table is empty, has a range with min above max
    /// or not finite, leaves a cell without a biome, or the layers were generated on another
    /// graph.
    pub fn generate(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        climate: &ClimateLayer,
        hydrology: &HydrologyLayer,
        config: &BiomeConfig,
    ) -> Result<Self, WorldgenError> {
        config.validate()?;
        let n = graph.cell_count() as usize;
        if [
            elevation.cell_is_ocean().len(),
            climate.cell_temperature().len(),
            hydrology.cell_elevation().len(),
        ]
        .iter()
        .any(|&len| len != n)
        {
            return Err(WorldgenError::InvalidParameter {
                name: "layers",
                reason: "were generated on another graph",
            });
        }
        let is_ocean = elevation.cell_is_ocean();
        let lakes = hydrology.cell_lake();
        let surface: Vec<Surface> = par::map(n, |i| {
            if is_ocean[i] {
                Surface::Ocean
            } else if lakes[i].is_some() {
                Surface::Lake
            } else {
                Surface::Land
            }
        });
        // Pre-group biomes by accepted surface and precompute range midpoints.
        struct PreparedBiome {
            id: u16,
            ranges: [[f32; 2]; 3],
            mids: [f32; 3],
        }
        let prepare = |kind: Surface| -> Vec<PreparedBiome> {
            config
                .biomes
                .iter()
                .enumerate()
                .filter(|(_, b)| b.surface.accepts(kind))
                .map(|(k, b)| {
                    let ranges = [b.temperature, b.humidity, b.elevation];
                    let mids = [
                        0.5 * (ranges[0][0] + ranges[0][1]),
                        0.5 * (ranges[1][0] + ranges[1][1]),
                        0.5 * (ranges[2][0] + ranges[2][1]),
                    ];
                    PreparedBiome {
                        id: k as u16,
                        ranges,
                        mids,
                    }
                })
                .collect()
        };
        let by_surface = [
            prepare(Surface::Land),
            prepare(Surface::Ocean),
            prepare(Surface::Lake),
        ];
        let temps = climate.cell_temperature();
        let hums = climate.cell_humidity();
        let elevs = hydrology.cell_elevation();
        let matched: Vec<Option<u16>> = par::map(n, |i| {
            let group = match surface[i] {
                Surface::Land => &by_surface[0],
                Surface::Ocean => &by_surface[1],
                Surface::Lake => &by_surface[2],
                Surface::Any => unreachable!(),
            };
            let values = [temps[i], hums[i], elevs[i]];
            let mut best: Option<(u16, [f32; 3])> = None;
            for b in group {
                if values[0] < b.ranges[0][0]
                    || values[0] > b.ranges[0][1]
                    || values[1] < b.ranges[1][0]
                    || values[1] > b.ranges[1][1]
                    || values[2] < b.ranges[2][0]
                    || values[2] > b.ranges[2][1]
                {
                    continue;
                }
                let key = [
                    (values[0] - b.mids[0]).abs(),
                    (values[1] - b.mids[1]).abs(),
                    (values[2] - b.mids[2]).abs(),
                ];
                let closer = best.is_none_or(|(_, cur)| {
                    key[0]
                        .total_cmp(&cur[0])
                        .then_with(|| key[1].total_cmp(&cur[1]))
                        .then_with(|| key[2].total_cmp(&cur[2]))
                        .is_lt()
                });
                if closer {
                    best = Some((b.id, key));
                }
            }
            best.map(|(k, _)| k)
        });
        let mut cell_biome = Vec::with_capacity(n);
        for b in matched {
            match b {
                Some(k) => cell_biome.push(k),
                None => {
                    return Err(WorldgenError::InvalidParameter {
                        name: "biomes",
                        reason: "leave a cell without a biome",
                    });
                }
            }
        }
        if config.smoothing {
            smooth(graph, &mut cell_biome, &surface, &config.biomes);
        }
        Ok(Self { cell_biome })
    }

    /// Index into [`BiomeConfig::biomes`] of the biome of each cell.
    pub fn cell_biome(&self) -> &[u16] {
        &self.cell_biome
    }
}

/// Sweeps the cells in order, each taking the biome of more than half of its neighbors when
/// that biome fits its surface, until a sweep changes nothing. Every change adds agreeing
/// neighbor pairs, so the sweeps end, and the result is stable under the same rule. Only the
/// neighbors of a changed cell can change next: they are revisited later in the same sweep, or
/// in the next one if they come before it.
fn smooth(graph: &WorldGraph, cell_biome: &mut [u16], surface: &[Surface], biomes: &[Biome]) {
    let n = cell_biome.len();
    let words = n.div_ceil(64);
    let mut active = vec![u64::MAX; words];
    if !n.is_multiple_of(64) {
        active[words - 1] = (1u64 << (n % 64)) - 1;
    }
    let mut next_active = vec![0u64; words];
    let mut counts: Vec<(u16, u32)> = Vec::with_capacity(8);
    loop {
        let mut changed = false;
        for w in 0..words {
            while active[w] != 0 {
                let i = w * 64 + active[w].trailing_zeros() as usize;
                active[w] &= active[w] - 1;
                counts.clear();
                let mut degree = 0;
                for (_, j) in graph.neighbors(CellId(i as u32)) {
                    degree += 1;
                    let b = cell_biome[j.0 as usize];
                    match counts.iter_mut().find(|(k, _)| *k == b) {
                        Some((_, c)) => *c += 1,
                        None => counts.push((b, 1)),
                    }
                }
                let majority = counts.iter().find(|&&(b, c)| {
                    2 * c > degree
                        && b != cell_biome[i]
                        && biomes[usize::from(b)].surface.accepts(surface[i])
                });
                if let Some(&(b, _)) = majority {
                    cell_biome[i] = b;
                    changed = true;
                    for (_, j) in graph.neighbors(CellId(i as u32)) {
                        let j = j.0 as usize;
                        let (word, bit) = (j / 64, 1u64 << (j % 64));
                        if j > i {
                            active[word] |= bit;
                        } else {
                            next_active[word] |= bit;
                        }
                    }
                }
            }
        }
        if !changed {
            return;
        }
        std::mem::swap(&mut active, &mut next_active);
    }
}
