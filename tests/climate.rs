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
    let undamped = with(|c: &mut ClimateConfig| c.ocean_seasonal_damping = 0.0);
    let (graph, _, climate) = world(1, &undamped);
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
fn the_sea_damps_the_seasons() {
    let undamped = with(|c: &mut ClimateConfig| c.ocean_seasonal_damping = 0.0);
    let (_, elevation, free) = world(1, &undamped);
    let (_, _, damped) = world(1, &ClimateConfig::default());
    let ocean = elevation.cell_is_ocean();
    for (i, (&d, &f)) in damped
        .cell_seasonal_range()
        .iter()
        .zip(free.cell_seasonal_range())
        .enumerate()
    {
        assert!(d <= f);
        if ocean[i] {
            assert!((d - 0.5 * f).abs() <= 1e-4 * f.max(1.0));
        }
    }
}

#[test]
fn land_sea_contrasts_turn_the_wind_at_most_30_degrees() {
    let still = with(|c: &mut ClimateConfig| c.thermal_wind_strength = 0.0);
    let (_, _, prevailing) = world(3, &still);
    let (_, _, thermal) = world(3, &ClimateConfig::default());
    let cos_30 = libm::cosf(30f32.to_radians()) - 1e-4;
    let mut turned = 0;
    for (a, b) in prevailing.cell_wind().iter().zip(thermal.cell_wind()) {
        let cos = a.dot(*b);
        assert!(cos >= cos_30);
        if cos < 0.99 {
            turned += 1;
        }
    }
    assert!(turned > prevailing.cell_wind().len() / 20);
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
fn temperature_follows_latitude_and_altitude() {
    let config = ClimateConfig::default();
    let (graph, elevation, climate) = world(6, &config);
    let range = config.temperature_equator - config.temperature_pole;
    let noise = config.temperature_noise * range;
    let (mut tropics, mut tropics_area, mut polar, mut polar_area) = (0.0, 0.0, 0.0, 0.0);
    for (i, &t) in climate.cell_temperature().iter().enumerate() {
        let lowest = config.temperature_pole - config.elevation_lapse - noise;
        assert!(t > lowest && t < config.temperature_equator + noise);
        let area = graph.cell_area()[i];
        if graph.cell_latitude()[i].abs() < 0.2 && elevation.cell_is_ocean()[i] {
            (tropics, tropics_area) = (tropics + t * area, tropics_area + area);
        }
        if graph.cell_latitude()[i].abs() > 0.8 && elevation.cell_is_ocean()[i] {
            (polar, polar_area) = (polar + t * area, polar_area + area);
        }
    }
    assert!(tropics / tropics_area > 20.0 && polar / polar_area < 0.0);
}

#[test]
fn recycling_carries_rain_inland() {
    let no_recycling = with(|c: &mut ClimateConfig| c.land_recycling = 0.0);
    let (graph, elevation, dry) = world(7, &no_recycling);
    let (_, _, wet) = world(7, &ClimateConfig::default());
    let ocean = elevation.cell_is_ocean();
    let coast: Vec<bool> = (0..ocean.len())
        .map(|i| {
            !ocean[i]
                && graph
                    .neighbors(CellId(i as u32))
                    .any(|(_, j)| ocean[j.0 as usize])
        })
        .collect();
    let gain = |inland: bool| {
        let cells: Vec<usize> = (0..ocean.len())
            .filter(|&i| !ocean[i] && coast[i] != inland)
            .collect();
        let sum = |c: &ClimateLayer| {
            cells
                .iter()
                .map(|&i| c.cell_precipitation()[i])
                .sum::<f32>()
        };
        sum(&wet) / sum(&dry)
    };
    assert!(gain(false) > 1.0);
    assert!(gain(true) > gain(false));
    let mean = |inland: bool| {
        let cells: Vec<usize> = (0..ocean.len())
            .filter(|&i| !ocean[i] && coast[i] != inland)
            .collect();
        cells
            .iter()
            .map(|&i| wet.cell_precipitation()[i])
            .sum::<f32>()
            / cells.len() as f32
    };
    assert!(mean(false) > mean(true));
}

#[test]
fn ocean_evaporation_balances_precipitation() {
    // Without recycling all the rain comes from the ocean.
    let no_recycling = with(|c: &mut ClimateConfig| c.land_recycling = 0.0);
    let (graph, elevation, climate) = world(7, &no_recycling);
    let areas = graph.cell_area();
    let (mut rain, mut evaporation) = (0.0f64, 0.0f64);
    for (i, &area) in areas.iter().enumerate() {
        let p = climate.cell_precipitation()[i];
        let e = climate.cell_evaporation()[i];
        assert!(p.is_finite() && p >= 0.0 && e.is_finite() && e >= 0.0);
        rain += f64::from(p * area);
        if elevation.cell_is_ocean()[i] {
            evaporation += f64::from(e * area);
        }
    }
    assert!((rain - evaporation).abs() < 1e-3 * evaporation);
}

#[test]
fn coasts_are_wetter_and_lee_slopes_drier() {
    // Recycling narrows the gap between coast and interior on purpose.
    let no_recycling = with(|c: &mut ClimateConfig| c.land_recycling = 0.0);
    let (graph, elevation, climate) = world(8, &no_recycling);
    let ocean = elevation.cell_is_ocean();
    let height = |i: usize| elevation.cell_elevation()[i].max(0.0);
    let precipitation = climate.cell_precipitation();
    let near_ocean = |i: usize| {
        graph
            .neighbors(CellId(i as u32))
            .any(|(_, j)| ocean[j.0 as usize])
    };
    let mean = |cells: Vec<usize>| {
        assert!(cells.len() > 20);
        cells.iter().map(|&i| precipitation[i]).sum::<f32>() / cells.len() as f32
    };
    let land: Vec<usize> = (0..ocean.len()).filter(|&i| !ocean[i]).collect();
    let coast = land.iter().copied().filter(|&i| near_ocean(i)).collect();
    let inland = land
        .iter()
        .copied()
        .filter(|&i| {
            !graph
                .neighbors(CellId(i as u32))
                .any(|(_, j)| near_ocean(j.0 as usize))
        })
        .collect();
    assert!(mean(coast) > 2.0 * mean(inland));

    // The neighbor the wind comes from: climbing cells rain, cells past a crest stay dry.
    let upwind = |i: usize| {
        let wind = climate.cell_wind()[i];
        graph
            .neighbors(CellId(i as u32))
            .min_by(|a, b| {
                let da = wind.dot(graph.edge_direction()[a.0.id()]);
                da.total_cmp(&wind.dot(graph.edge_direction()[b.0.id()]))
            })
            .unwrap()
            .1
            .0 as usize
    };
    let climbing = land
        .iter()
        .copied()
        .filter(|&i| height(i) > height(upwind(i)) + 0.05);
    let descending = land
        .iter()
        .copied()
        .filter(|&i| height(upwind(i)) > height(i) + 0.05);
    assert!(mean(climbing.collect()) > 2.0 * mean(descending.collect()));
}

#[test]
fn same_seed_same_climate() {
    let config = ClimateConfig::default();
    let (_, _, a) = world(5, &config);
    let (_, _, b) = world(5, &config);
    assert_eq!(a.cell_wind(), b.cell_wind());
    assert_eq!(a.cell_seasonal_range(), b.cell_seasonal_range());
    assert_eq!(a.cell_current(), b.cell_current());
    assert_eq!(a.cell_precipitation(), b.cell_precipitation());
    assert_ne!(a.cell_temperature(), world(6, &config).2.cell_temperature());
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
        with(|c: &mut ClimateConfig| c.coastal_current_strength = 1.5),
        with(|c: &mut ClimateConfig| c.ocean_seasonal_damping = -0.1),
        with(|c: &mut ClimateConfig| c.thermal_wind_strength = f32::NAN),
        with(|c: &mut ClimateConfig| c.evaporation_rate = -1.0),
        with(|c: &mut ClimateConfig| c.land_recycling = 1.0),
        with(|c: &mut ClimateConfig| c.rain_distance = 0.0),
        with(|c: &mut ClimateConfig| c.current_mixing_distance = f32::NAN),
    ] {
        assert!(matches!(
            ClimateLayer::generate(&graph, &elevation, &config, 0),
            Err(WorldgenError::InvalidParameter { .. })
        ));
    }
}

#[test]
fn the_pipeline_runs_on_flat_topologies() {
    let tessellations = [
        Tessellation::PlanarHex {
            max_cells: 5000,
            aspect_ratio: 1.5,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::PlanarSquare {
            max_cells: 5000,
            aspect_ratio: 1.5,
        },
        Tessellation::RingHex {
            max_cells: 5000,
            width_ratio: 0.3,
            overshoot: 0.2,
            jitter: DEFAULT_JITTER,
        },
    ];
    for tessellation in tessellations {
        let graph = WorldGraph::new(tessellation, 2, None).unwrap();
        let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), 2).unwrap();
        let elevation =
            ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), 2).unwrap();
        let climate = ClimateLayer::generate(&graph, &elevation, &ClimateConfig::default(), 2)
            .unwrap_or_else(|e| panic!("{tessellation:?}: {e:?}"));
        let fields = [
            climate.cell_temperature(),
            climate.cell_precipitation(),
            climate.cell_humidity(),
        ];
        assert!(
            fields.iter().all(|f| f.iter().all(|v| v.is_finite())),
            "{tessellation:?}"
        );
    }
}

#[test]
fn periodic_fields_are_seamless() {
    let (max_cells, a, jitter) = (20000, 1.5, DEFAULT_JITTER);
    // The coarse solver only runs on graphs of at least twice its cells.
    let coarse = with(|c: &mut ClimateConfig| c.solver_cells = 5000);
    let cases = [
        (
            Tessellation::TorusHex {
                max_cells,
                aspect_ratio: a,
                jitter,
            },
            ClimateConfig::default(),
        ),
        (
            Tessellation::WrapHex {
                max_cells,
                aspect_ratio: a,
                jitter,
            },
            ClimateConfig::default(),
        ),
        (
            Tessellation::VoronoiWrap {
                max_cells,
                aspect_ratio: a,
            },
            coarse,
        ),
    ];
    for (tessellation, config) in cases {
        let graph = WorldGraph::new(tessellation, 3, None).unwrap();
        let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), 3).unwrap();
        let elevation =
            ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), 3).unwrap();
        let climate = ClimateLayer::generate(&graph, &elevation, &config, 3).unwrap();
        let position = graph.cell_position();
        let crosses_seam = |i: usize, j: usize| {
            (position[i].x - position[j].x).abs() > a || (position[i].y - position[j].y).abs() > 1.0
        };
        let fields = [
            ("continentality", tectonics.cell_continentality()),
            ("uplift", tectonics.cell_uplift()),
            ("elevation", elevation.cell_elevation()),
            ("temperature", climate.cell_temperature()),
        ];
        for (name, field) in fields {
            // Mean and largest jump between neighbors, across the seams and elsewhere.
            let mut jumps = [(0.0f32, 0usize, 0.0f32); 2];
            for i in 0..graph.cell_count() as usize {
                for (_, j) in graph.neighbors(CellId(i as u32)) {
                    let jump = (field[i] - field[j.0 as usize]).abs();
                    let entry = &mut jumps[usize::from(crosses_seam(i, j.0 as usize))];
                    *entry = (entry.0 + jump, entry.1 + 1, entry.2.max(jump));
                }
            }
            let [(sum, count, max), (seam_sum, seam_count, seam_max)] = jumps;
            assert!(seam_count > 0);
            let (mean, seam_mean) = (sum / count as f32, seam_sum / seam_count as f32);
            assert!(seam_mean < 2.0 * mean, "{name}: {seam_mean} vs {mean}");
            assert!(seam_max <= max, "{name}: {seam_max} vs {max}");
        }
    }
}

fn with<T: Default>(change: impl FnOnce(&mut T)) -> T {
    let mut value = T::default();
    change(&mut value);
    value
}
