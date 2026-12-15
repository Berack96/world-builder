//! Prevailing winds by latitude band, with smooth transitions between bands, deflected by the
//! relief around each cell and turned by the land-sea temperature contrasts.

use glam::Vec3;

use super::ClimateConfig;
use crate::{CellId, WorldGraph, par};

/// sin(30°): the longest turn added to the unit wind, however sharp the coastal contrast gets.
const MAX_THERMAL_TURN: f32 = 0.5;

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
    let east_basis = graph.cell_tangent_east();
    let north_basis = graph.cell_tangent_north();
    let normals = graph.cell_normal();
    let edge_dir = graph.edge_direction();
    par::map(graph.cell_count() as usize, |i| {
        let (east, north) = prevailing(latitude[i], config);
        let zonal_wind = east * east_basis[i] + north * north_basis[i];
        let mut terrain = Vec3::ZERO;
        let hi = land_height[i];
        for (edge, j) in graph.neighbors(CellId(i as u32)) {
            terrain += edge_dir[edge.id()] * (hi - land_height[j.0 as usize]);
        }
        let blended = zonal_wind + config.wind_terrain_deflection * terrain.normalize_or_zero();
        let normal = normals[i];
        let tangent = (blended - blended.dot(normal) * normal).normalize_or_zero();
        if tangent == Vec3::ZERO {
            zonal_wind.normalize_or_zero()
        } else {
            tangent
        }
    })
}

/// `wind` turned towards warmer surface: the finite volume gradient of `anomaly`, the surface
/// temperature left after removing latitude, noise and altitude (in °C), so only land-sea
/// contrasts (warm and cold currents, coasts moderated by marine air) move the wind.
pub(super) fn thermal(
    graph: &WorldGraph,
    config: &ClimateConfig,
    wind: &[Vec3],
    anomaly: &[f32],
) -> Vec<Vec3> {
    let scale =
        config.thermal_wind_strength / (config.temperature_equator - config.temperature_pole).abs();
    let edge_dir = graph.edge_direction();
    let shared = graph.edge_shared_length();
    let areas = graph.cell_area();
    let normals = graph.cell_normal();
    par::map(wind.len(), |i| {
        let mut gradient = Vec3::ZERO;
        let ai = anomaly[i];
        for (edge, j) in graph.neighbors(CellId(i as u32)) {
            gradient +=
                edge_dir[edge.id()] * (shared[edge.id()] * 0.5 * (anomaly[j.0 as usize] - ai));
        }
        let turn = (scale * gradient / areas[i]).clamp_length_max(MAX_THERMAL_TURN);
        let blended = wind[i] + turn;
        let normal = normals[i];
        let tangent = (blended - blended.dot(normal) * normal).normalize_or_zero();
        if tangent == Vec3::ZERO {
            wind[i]
        } else {
            tangent
        }
    })
}
