//! Insolation, winds, currents, temperature and the moisture cycle.

use glam::Vec3;
use world_builder::{
    CellId, ClimateConfig, ClimateLayer, DEFAULT_JITTER, ElevationConfig, ElevationLayer,
    TectonicsConfig, TectonicsLayer, Tessellation, WorldGraph, WorldgenError,
};

fn world(seed: u64, config: &ClimateConfig) -> (WorldGraph, ElevationLayer, ClimateLayer) {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 5000,
        jitter: DEFAULT_JITTER,
    };
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let climate = ClimateLayer::generate(&graph, &elevation, config, seed).unwrap();
    (graph, elevation, climate)
}

#[test]
fn insolation_falls_towards_the_poles_and_seasons_grow() {
    let (graph, _, climate) = world(1, &ClimateConfig::default());
    let latitude = graph.cell_latitude();
    let insolation = climate.cell_insolation();
    let range = climate.cell_seasonal_range();
    for i in 0..latitude.len() {
        for j in 0..latitude.len() {
            if latitude[i].abs() + 0.05 < latitude[j].abs() {
                assert!(insolation[i] > insolation[j]);
                assert!(range[i] < range[j]);
            }
        }
    }
    let no_tilt = with(|c: &mut ClimateConfig| c.axial_tilt = 0.0);
    let (_, _, climate) = world(1, &no_tilt);
    assert!(climate.cell_seasonal_range().iter().all(|&r| r < 1e-3));
}

#[test]
fn winds_are_unit_tangent_and_trades_blow_west_over_the_ocean() {
    let (graph, elevation, climate) = world(3, &ClimateConfig::default());
    for (i, wind) in climate.cell_wind().iter().enumerate() {
        assert!((wind.length() - 1.0).abs() < 1e-4);
        assert!(wind.dot(graph.cell_normal()[i]).abs() < 1e-4);
        let latitude = graph.cell_latitude()[i];
        if elevation.cell_is_ocean()[i] && latitude.abs() < 0.2 {
            assert!(wind.dot(graph.cell_tangent_east()[i]) < 0.0);
        }
        if elevation.cell_is_ocean()[i] && (0.4..0.55).contains(&latitude.abs()) {
            assert!(wind.dot(graph.cell_tangent_east()[i]) > 0.0);
        }
    }
}

#[test]
fn currents_stay_at_sea_and_run_along_the_coasts() {
    let (graph, elevation, climate) = world(3, &ClimateConfig::default());
    let ocean = elevation.cell_is_ocean();
    for (i, current) in climate.cell_current().iter().enumerate() {
        if !ocean[i] {
            assert_eq!(*current, Vec3::ZERO);
            continue;
        }
        assert!(current.length() <= 1.0 + 1e-4);
        assert!(current.dot(graph.cell_normal()[i]).abs() < 1e-4);
        // Steered along the coast: no current flows straight into the land.
        for (edge, j) in graph.neighbors(CellId(i as u32)) {
            if !ocean[j.0 as usize] {
                assert!(current.dot(graph.edge_direction()[edge.id()]) < 0.5);
            }
        }
    }
}

#[test]
fn same_seed_same_climate() {
    let config = ClimateConfig::default();
    let (_, _, a) = world(5, &config);
    let (_, _, b) = world(5, &config);
    assert_eq!(a.cell_wind(), b.cell_wind());
    assert_eq!(a.cell_seasonal_range(), b.cell_seasonal_range());
    assert_eq!(a.cell_current(), b.cell_current());
}

#[test]
fn invalid_config_is_rejected() {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 500,
        jitter: 0.0,
    };
    let graph = WorldGraph::new(tessellation, 0, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), 0).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), 0).unwrap();
    for config in [
        with(|c: &mut ClimateConfig| c.axial_tilt = -0.1),
        with(|c: &mut ClimateConfig| c.axial_tilt = 2.0),
        with(|c: &mut ClimateConfig| c.trade_wind_boundary = 1.2),
        with(|c: &mut ClimateConfig| c.polar_wind_boundary = 2.0),
        with(|c: &mut ClimateConfig| c.temperature_pole = f32::NAN),
        with(|c: &mut ClimateConfig| c.wind_terrain_deflection = f32::INFINITY),
    ] {
        assert!(matches!(
            ClimateLayer::generate(&graph, &elevation, &config, 0),
            Err(WorldgenError::InvalidParameter { .. })
        ));
    }
}

fn with<T: Default>(change: impl FnOnce(&mut T)) -> T {
    let mut value = T::default();
    change(&mut value);
    value
}
