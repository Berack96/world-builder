//! Prevailing winds by latitude band, with smooth transitions between bands, deflected by the
//! relief around each cell.

use glam::Vec3;

use super::ClimateConfig;
use crate::{CellId, WorldGraph};

/// Half-width, in radians of latitude, of the transition between adjacent bands.
const BAND_TRANSITION_HALF_WIDTH: f32 = 0.15;

fn smoothstep(edge0: f32, edge1: f32, x: f32) -> f32 {
    let t = ((x - edge0) / (edge1 - edge0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Bulge that turns the wind poleward while it crosses a band boundary (`t = 0.5`).
fn crossing_bump(t: f32) -> f32 {
    4.0 * t * (1.0 - t)
}

/// -1 in the southern hemisphere, 1 in the northern, smooth across the equator.
pub(super) fn hemisphere(latitude: f32) -> f32 {
    2.0 * smoothstep(
        -BAND_TRANSITION_HALF_WIDTH,
        BAND_TRANSITION_HALF_WIDTH,
        latitude,
    ) - 1.0
}

/// Trade easterlies, westerlies and polar easterlies at `latitude` (radians), as east and
/// north components.
fn prevailing(latitude: f32, config: &ClimateConfig) -> (f32, f32) {
    let abs_latitude = latitude.abs();
    let to_westerlies = smoothstep(
        config.trade_wind_boundary - BAND_TRANSITION_HALF_WIDTH,
        config.trade_wind_boundary + BAND_TRANSITION_HALF_WIDTH,
        abs_latitude,
    );
    let to_polar = smoothstep(
        config.polar_wind_boundary - BAND_TRANSITION_HALF_WIDTH,
        config.polar_wind_boundary + BAND_TRANSITION_HALF_WIDTH,
        abs_latitude,
    );
    let zonal = -1.0 + 2.0 * to_westerlies - 2.0 * to_polar;
    let cross = crossing_bump(to_westerlies) + crossing_bump(to_polar);
    (zonal, hemisphere(latitude) * cross)
}

/// Unit wind of each cell: the prevailing wind of its band, turned away from higher neighbors
/// and towards lower ones by `wind_terrain_deflection`.
pub(super) fn winds(
    graph: &WorldGraph,
    config: &ClimateConfig,
    latitude: &[f32],
    land_height: &[f32],
) -> Vec<Vec3> {
    (0..graph.cell_count() as usize)
        .map(|i| {
            let (east, north) = prevailing(latitude[i], config);
            let prevailing =
                east * graph.cell_tangent_east()[i] + north * graph.cell_tangent_north()[i];
            let mut terrain = Vec3::ZERO;
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                terrain += graph.edge_direction()[edge.id()]
                    * (land_height[i] - land_height[j.0 as usize]);
            }
            let blended = prevailing + config.wind_terrain_deflection * terrain.normalize_or_zero();
            let normal = graph.cell_normal()[i];
            let tangent = (blended - blended.dot(normal) * normal).normalize_or_zero();
            if tangent == Vec3::ZERO {
                prevailing.normalize_or_zero()
            } else {
                tangent
            }
        })
        .collect()
}
