//! Latitude modes: range, constant and pole axis, on the graph and through the climate.

use std::f32::consts::{FRAC_2_PI, FRAC_PI_2};

use glam::Vec3;
use world_builder::{
    DEFAULT_JITTER, GeneratedWorld, Latitudes, PlanetBuilder, Tessellation, WorldGraph,
    WorldgenConfig, WorldgenError,
};

const MAX_CELLS: usize = 3000;

fn spheres() -> [Tessellation; 3] {
    let (max_cells, jitter) = (MAX_CELLS, DEFAULT_JITTER);
    [
        Tessellation::GoldbergSphere { max_cells, jitter },
        Tessellation::QuadSphere { max_cells },
        Tessellation::VoronoiSphere { max_cells },
    ]
}

fn bordered() -> [Tessellation; 7] {
    let (max_cells, jitter, aspect_ratio) = (MAX_CELLS, DEFAULT_JITTER, 2.0);
    let (width_ratio, overshoot) = (0.2, 0.1);
    [
        Tessellation::PlanarHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        Tessellation::PlanarSquare {
            max_cells,
            aspect_ratio,
        },
        Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        },
        Tessellation::WrapHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        Tessellation::VoronoiWrap {
            max_cells,
            aspect_ratio,
        },
        Tessellation::RingHex {
            max_cells,
            width_ratio,
            overshoot,
            jitter,
        },
        Tessellation::VoronoiRing {
            max_cells,
            width_ratio,
            overshoot,
        },
    ]
}

fn tori() -> [Tessellation; 2] {
    let (max_cells, aspect_ratio) = (MAX_CELLS, 2.0);
    [
        Tessellation::TorusHex {
            max_cells,
            aspect_ratio,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::VoronoiTorus {
            max_cells,
            aspect_ratio,
        },
    ]
}

fn graph(tessellation: Tessellation, latitudes: Latitudes) -> WorldGraph {
    WorldGraph::new_with_latitudes(tessellation, latitudes, 1, None).unwrap()
}

/// World with its climate solved on the graph itself (`solver_cells` 0) or on a coarser one.
fn world(tessellation: Tessellation, latitudes: Latitudes, solver_cells: u32) -> GeneratedWorld {
    let mut config = WorldgenConfig::default();
    config.climate.solver_cells = solver_cells;
    PlanetBuilder::new(tessellation, 1)
        .with_config(config)
        .with_latitudes(latitudes)
        .build()
        .unwrap()
}

#[test]
fn a_range_is_linear_between_the_borders() {
    let (south, north) = (20f32.to_radians(), 50f32.to_radians());
    for tessellation in bordered() {
        let graph = graph(tessellation, Latitudes::Range { south, north });
        // The corners reach the borders on every grid, the centers of square cells do not.
        let y_max = graph.dual_vertices().iter().fold(0f32, |m, p| m.max(p.y));
        for (p, &latitude) in graph.cell_position().iter().zip(graph.cell_latitude()) {
            let expected = south + (north - south) * 0.5 * (p.y / y_max + 1.0);
            assert!((latitude / FRAC_2_PI - expected).abs() < 1e-5);
        }
    }
}

#[test]
fn a_constant_latitude_has_no_bands_on_any_surface() {
    let tessellations = spheres().into_iter().chain(bordered()).chain(tori());
    for tessellation in tessellations {
        for latitude in [-FRAC_PI_2, 0.0, 45f32.to_radians()] {
            for solver_cells in [0, 1000] {
                let world = world(tessellation, Latitudes::Constant(latitude), solver_cells);
                let first = world.graph.cell_latitude()[0];
                assert!((first - latitude * FRAC_2_PI).abs() < 1e-6);
                assert!(world.graph.cell_latitude().iter().all(|&l| l == first));
                let insolation = world.climate.cell_insolation();
                assert!(insolation.iter().all(|&s| s == insolation[0]));
            }
        }
    }
    for tessellation in tori() {
        let graph = graph(tessellation, Latitudes::Constant(0.5));
        assert!(graph.cell_tangent_east().iter().all(|&e| e == Vec3::X));
        assert!(graph.cell_tangent_north().iter().all(|&n| n == Vec3::Y));
    }
}

#[test]
fn latitude_east_and_north_follow_the_pole_axis() {
    for tessellation in spheres() {
        let default = graph(tessellation, Latitudes::Surface);
        let same = graph(tessellation, Latitudes::PoleAxis(Vec3::Y));
        for i in 0..default.cell_count() as usize {
            assert!((default.cell_latitude()[i] - same.cell_latitude()[i]).abs() < 1e-6);
            // Next to the poles east turns quickly, and on them it is arbitrary.
            if default.cell_latitude()[i].abs() < 0.99 {
                let east = default.cell_tangent_east()[i];
                assert!((east - same.cell_tangent_east()[i]).length() < 1e-4);
            }
        }
        // The last axis runs through a cell.
        for axis in [
            Vec3::X,
            Vec3::NEG_Y,
            Vec3::new(3.0, -1.0, 2.0),
            default.cell_position()[7],
        ] {
            let graph = graph(tessellation, Latitudes::PoleAxis(axis));
            let axis = axis.normalize();
            for i in 0..graph.cell_count() as usize {
                let p = graph.cell_position()[i];
                let (east, north) = (graph.cell_tangent_east()[i], graph.cell_tangent_north()[i]);
                let sin = libm::sinf(graph.cell_latitude()[i] * FRAC_PI_2);
                assert!((sin - axis.dot(p)).abs() < 1e-5);
                assert!((east.length() - 1.0).abs() < 1e-5);
                assert!((east.cross(north) - graph.cell_normal()[i]).length() < 1e-5);
                assert!(east.dot(axis).abs() < 1e-5);
                assert!(north.dot(axis) > -1e-5);
            }
        }
    }
}

/// Only the climate depends on the latitudes, and the coarse solver agrees with the fine one.
#[test]
fn the_coarse_climate_uses_the_same_latitudes() {
    let sphere = spheres()[0];
    let [_, _, plane, _, wrap, _, ring] = bordered();
    let range = Latitudes::Range {
        south: 60f32.to_radians(),
        north: 80f32.to_radians(),
    };
    let cases = [
        (sphere, Latitudes::PoleAxis(Vec3::X)),
        (sphere, Latitudes::Constant(1.2)),
        (tori()[1], Latitudes::Constant(1.2)),
        (plane, range),
        (wrap, range),
        (ring, range),
    ];
    for (tessellation, latitudes) in cases {
        let default = world(tessellation, Latitudes::Surface, 0);
        let fine = world(tessellation, latitudes, 0);
        let coarse = world(tessellation, latitudes, 1000);
        assert_eq!(
            default.elevation.cell_elevation(),
            fine.elevation.cell_elevation()
        );
        let n = fine.graph.cell_count() as usize;
        let apart = |a: &GeneratedWorld, b: &GeneratedWorld| {
            let (a, b) = (a.climate.cell_temperature(), b.climate.cell_temperature());
            a.iter().zip(b).map(|(a, b)| (a - b).abs()).sum::<f32>() / n as f32
        };
        assert!(apart(&fine, &coarse) < 2.0, "{tessellation:?}");
        assert!(apart(&fine, &default) > 10.0, "{tessellation:?}");
        let winds = fine.climate.cell_wind().iter();
        let agreement = winds
            .zip(coarse.climate.cell_wind())
            .map(|(a, b)| a.dot(*b))
            .sum::<f32>()
            / n as f32;
        assert!(agreement > 0.9, "{tessellation:?}: {agreement}");
    }
}

#[test]
fn invalid_latitudes_are_rejected() {
    let ([sphere, ..], [plane, ..], [torus, _]) = (spheres(), bordered(), tori());
    let range = |south, north| Latitudes::Range { south, north };
    for (tessellation, latitudes) in [
        (sphere, range(0.1, 0.5)),
        (torus, range(0.1, 0.5)),
        (plane, range(0.5, 0.1)),
        (plane, range(0.5, 0.5)),
        (plane, range(-1.6, 0.5)),
        (plane, range(0.5, f32::NAN)),
        (sphere, Latitudes::Constant(1.6)),
        (sphere, Latitudes::Constant(f32::NAN)),
        (plane, Latitudes::PoleAxis(Vec3::X)),
        (torus, Latitudes::PoleAxis(Vec3::X)),
        (sphere, Latitudes::PoleAxis(Vec3::ZERO)),
        (sphere, Latitudes::PoleAxis(Vec3::INFINITY)),
    ] {
        let result = WorldGraph::new_with_latitudes(tessellation, latitudes, 0, None);
        assert!(
            matches!(
                result,
                Err(WorldgenError::InvalidParameter {
                    name: "latitudes",
                    ..
                })
            ),
            "{tessellation:?} {latitudes:?}"
        );
    }
    let poles = range(-90f32.to_radians(), 90f32.to_radians());
    assert!(WorldGraph::new_with_latitudes(plane, poles, 0, None).is_ok());
}

#[test]
fn latitudes_survive_serialization_and_older_graphs_load() {
    let axis = Latitudes::PoleAxis(Vec3::X);
    for latitudes in [Latitudes::Surface, axis] {
        let graph = graph(spheres()[0], latitudes);
        let json = serde_json::to_string(&graph).unwrap();
        // Left out by default: graphs written without the field stay the same and still load.
        assert_eq!(json.contains("\"latitudes\""), latitudes == axis);
        let back: WorldGraph = serde_json::from_str(&json).unwrap();
        assert_eq!(back.latitudes(), latitudes);
        assert_eq!(back.cell_latitude(), graph.cell_latitude());
    }
    let mut value = serde_json::to_value(graph(bordered()[0], Latitudes::Surface)).unwrap();
    value["latitudes"] = serde_json::to_value(axis).unwrap();
    assert!(serde_json::from_value::<WorldGraph>(value).is_err());
}
