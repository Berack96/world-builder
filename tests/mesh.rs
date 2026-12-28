//! Graphs of custom meshes: metrics, latitudes, validation, serialization and the pipeline.

use std::f32::consts::{FRAC_PI_2, PI, TAU};

use glam::Vec3;
use world_builder::{
    CellId, CellMesh, DEFAULT_JITTER, GeneratedWorld, Latitudes, PlanetBuilder, Tessellation,
    WorldGraph, WorldgenConfig, WorldgenError,
};

/// Cells of `graph` whose center satisfies `keep`.
fn mesh_of(graph: &WorldGraph, keep: impl Fn(Vec3) -> bool) -> CellMesh {
    let kept = (0..graph.cell_count()).filter(|&i| keep(graph.cell_position()[i as usize]));
    let (centers, polygons) = kept
        .map(|i| {
            let polygon = graph.cell_polygon(CellId(i)).to_vec();
            (graph.cell_position()[i as usize], polygon)
        })
        .unzip();
    CellMesh {
        centers,
        corners: graph.dual_vertices().to_vec(),
        polygons,
    }
}

fn built_in(tessellation: Tessellation) -> WorldGraph {
    WorldGraph::new(tessellation, 1, None).unwrap()
}

fn sphere(max_cells: usize) -> CellMesh {
    let jitter = DEFAULT_JITTER;
    let graph = built_in(Tessellation::GoldbergSphere { max_cells, jitter });
    mesh_of(&graph, |_| true)
}

/// Planet with the radius changing by up to a fifth.
fn asteroid(max_cells: usize) -> CellMesh {
    let mut mesh = sphere(max_cells);
    for p in mesh.centers.iter_mut().chain(&mut mesh.corners) {
        *p *= 1.0 + 0.1 * libm::sinf(3.0 * p.x) + 0.1 * libm::cosf(4.0 * p.z);
    }
    mesh
}

fn disc(max_cells: usize) -> CellMesh {
    let graph = built_in(Tessellation::VoronoiPlane {
        max_cells,
        aspect_ratio: 1.0,
    });
    mesh_of(&graph, |p| p.length() < 0.9)
}

/// Quadrilaterals on a doughnut around the `y` axis.
fn doughnut(columns: u32, rows: u32) -> CellMesh {
    let point = |c: f32, r: f32| {
        let (su, cu) = libm::sincosf(TAU * c / columns as f32);
        let (sv, cv) = libm::sincosf(TAU * r / rows as f32);
        Vec3::new((1.0 + 0.4 * cv) * cu, 0.4 * sv, -(1.0 + 0.4 * cv) * su)
    };
    let id = |c: u32, r: u32| (r % rows) * columns + c % columns;
    let mut mesh = CellMesh::default();
    for (r, c) in (0..rows).flat_map(|r| (0..columns).map(move |c| (r, c))) {
        mesh.corners.push(point(c as f32, r as f32));
        let corners = [id(c, r), id(c + 1, r), id(c + 1, r + 1), id(c, r + 1)];
        mesh.polygons.push(corners.to_vec());
    }
    for polygon in &mesh.polygons {
        let sum: Vec3 = polygon.iter().map(|&v| mesh.corners[v as usize]).sum();
        mesh.centers.push(sum / 4.0);
    }
    mesh
}

/// Two unit squares side by side.
fn two_squares() -> CellMesh {
    CellMesh {
        centers: vec![Vec3::new(0.5, 0.5, 0.0), Vec3::new(1.5, 0.5, 0.0)],
        corners: (0..6)
            .map(|i| Vec3::new((i % 3) as f32, (i / 3) as f32, 0.0))
            .collect(),
        polygons: vec![vec![0, 1, 4, 3], vec![1, 2, 5, 4]],
    }
}

fn scaled(mut mesh: CellMesh, scale: f32) -> CellMesh {
    for p in mesh.centers.iter_mut().chain(&mut mesh.corners) {
        *p *= scale;
    }
    mesh
}

fn graph(mesh: CellMesh) -> WorldGraph {
    WorldGraph::from_mesh(mesh, Latitudes::Surface).unwrap()
}

fn is_finite(world: &GeneratedWorld) -> bool {
    let climate = &world.climate;
    let fields = [
        world.elevation.cell_elevation(),
        climate.cell_temperature(),
        climate.cell_precipitation(),
        climate.cell_humidity(),
    ];
    fields.iter().all(|f| f.iter().all(|v| v.is_finite()))
}

#[test]
fn a_mesh_of_a_built_in_graph_has_the_same_metrics() {
    let (max_cells, jitter, aspect_ratio) = (3000, DEFAULT_JITTER, 1.5);
    let (width_ratio, overshoot) = (0.2, 0.1);
    for tessellation in [
        Tessellation::GoldbergSphere { max_cells, jitter },
        Tessellation::QuadSphere { max_cells },
        Tessellation::VoronoiSphere { max_cells },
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
    ] {
        let expected = built_in(tessellation);
        let graph = graph(mesh_of(&expected, |_| true));
        assert_eq!(graph.tessellation(), Tessellation::Mesh);
        assert_eq!(graph.cell_is_boundary(), expected.cell_is_boundary());
        for i in 0..graph.cell_count() {
            let cell = i as usize;
            let area = graph.cell_area()[cell] / expected.cell_area()[cell];
            assert!((area - 1.0).abs() < 0.01, "{tessellation:?}: area {area}");
            let latitude = graph.cell_latitude()[cell] - expected.cell_latitude()[cell];
            assert!(latitude.abs() < 1e-4, "{tessellation:?}: {latitude}");
            assert!(graph.cell_normal()[cell].dot(expected.cell_normal()[cell]) > 0.99);
            if graph.cell_latitude()[cell].abs() < 0.9 {
                let (a, b) = (graph.cell_tangent_east(), expected.cell_tangent_east());
                assert!(a[cell].dot(b[cell]) > 0.99, "{tessellation:?}");
            }
            let edges = |graph: &WorldGraph| {
                let mut edges: Vec<_> = graph.neighbors(CellId(i)).collect();
                edges.sort_by_key(|&(_, j)| j);
                edges
            };
            let (own, other) = (edges(&graph), edges(&expected));
            assert_eq!(own.len(), other.len());
            for ((e, j), (f, k)) in own.into_iter().zip(other) {
                assert_eq!(j, k);
                let (e, f) = (e.id(), f.id());
                let distance = graph.edge_distance()[e] / expected.edge_distance()[f];
                assert!((distance - 1.0).abs() < 0.01, "{tessellation:?} {distance}");
                let side = graph.edge_shared_length()[e] - expected.edge_shared_length()[f];
                assert!(side.abs() < 1e-3);
                assert!(graph.edge_direction()[e].dot(expected.edge_direction()[f]) > 0.99);
            }
        }
    }
}

/// The shortest sides of a Voronoi diagram this fine are below the resolution of `f32`.
#[test]
fn sides_shorter_than_the_rounding_are_accepted() {
    let (max_cells, aspect_ratio) = (100_000, 1.5);
    let mesh = mesh_of(
        &built_in(Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        }),
        |_| true,
    );
    let coincide = mesh.polygons.iter().any(|polygon| {
        let next = polygon.iter().cycle().skip(1);
        let mut sides = polygon.iter().zip(next);
        sides.any(|(&a, &b)| mesh.corners[a as usize] == mesh.corners[b as usize])
    });
    assert!(coincide);
    let graph = graph(mesh);
    assert!(graph.edge_shared_length().iter().all(|&l| l > 0.0));
}

#[test]
fn the_pipeline_runs_on_any_surface() {
    let mut config = WorldgenConfig::default();
    // Ignored: a mesh has no coarser version.
    config.climate.solver_cells = 1000;
    for (name, mesh, planet, closed) in [
        ("sphere", sphere(3000), true, true),
        ("asteroid", asteroid(3000), true, true),
        ("disc", disc(3000), false, false),
        ("doughnut", doughnut(80, 30), false, true),
    ] {
        let world = PlanetBuilder::from_mesh(mesh.clone(), 1)
            .with_config(config.clone())
            .build()
            .unwrap();
        let graph = &world.graph;
        assert_eq!(graph.cell_position(), mesh.centers);
        assert_eq!(world.tectonics.plate_euler_pole().is_empty(), !planet);
        assert_eq!(world.tectonics.plate_velocity().is_empty(), planet);
        assert_eq!(graph.cell_is_boundary().contains(&true), !closed);
        assert!(is_finite(&world), "{name}");
        let (min, max) = graph
            .cell_latitude()
            .iter()
            .fold((1f32, -1f32), |(lo, hi), &l| (lo.min(l), hi.max(l)));
        assert!(min < -0.9 && max > 0.9, "{name}: {min} {max}");
        let land = world.elevation.cell_is_ocean().iter().filter(|&&o| !o);
        assert!(land.count() > mesh.centers.len() / 10, "{name}");
        // The equator is warmer than the poles.
        let mean = |keep: &dyn Fn(f32) -> bool| {
            let cells = graph.cell_latitude().iter();
            let kept = cells.zip(world.climate.cell_temperature());
            let kept: Vec<f32> = kept.filter(|(l, _)| keep(l.abs())).map(|c| *c.1).collect();
            kept.iter().sum::<f32>() / kept.len() as f32
        };
        assert!(mean(&|l| l < 0.2) > mean(&|l| l > 0.7) + 15.0, "{name}");
    }
}

/// Whatever valid mesh and scale, the pipeline ends in a finite world or in an error.
#[test]
fn unusual_sizes_never_panic() {
    let cube = built_in(Tessellation::QuadSphere { max_cells: 6 });
    let mut config = WorldgenConfig::default();
    config.tectonics.plate_count = 2;
    config.climate.current_mixing_distance = 10.0;
    config.climate.rain_distance = 10.0;
    for mesh in [two_squares(), mesh_of(&cube, |_| true), disc(500)] {
        for scale in [4e-23, 1e-9, 1e-3, 1.0, 400.0] {
            let result = PlanetBuilder::from_mesh(scaled(mesh.clone(), scale), 1)
                .with_config(config.clone())
                .build();
            match result {
                Ok(world) => assert!(is_finite(&world), "{scale}"),
                Err(error) => assert!(scale < 1e-3, "{scale}: {error}"),
            }
        }
    }
}

#[test]
fn latitudes_apply_to_the_surfaces_they_fit() {
    let range = Latitudes::Range {
        south: 0.2,
        north: 0.8,
    };
    let from_mesh = WorldGraph::from_mesh;
    let is_latitude_error = |result: Result<WorldGraph, WorldgenError>| {
        let name = "latitudes";
        matches!(result, Err(WorldgenError::InvalidParameter { name: n, .. }) if n == name)
    };

    let graph = from_mesh(disc(500), range).unwrap();
    assert_eq!(graph.latitudes(), range);
    let mut latitudes = graph.cell_latitude().iter().map(|l| l * FRAC_PI_2);
    assert!(latitudes.all(|l| (0.2..=0.8).contains(&l)));
    assert!(is_latitude_error(from_mesh(sphere(500), range)));

    let axis = Latitudes::PoleAxis(Vec3::X);
    let graph = from_mesh(asteroid(500), axis).unwrap();
    for i in 0..graph.cell_count() as usize {
        let sin = libm::sinf(graph.cell_latitude()[i] * FRAC_PI_2);
        assert!((sin - graph.cell_position()[i].normalize().x).abs() < 1e-5);
        let (east, north) = (graph.cell_tangent_east()[i], graph.cell_tangent_north()[i]);
        assert!((east.cross(north) - graph.cell_normal()[i]).length() < 1e-5);
        assert!(north.x > -1e-5);
    }
    assert!(is_latitude_error(from_mesh(disc(500), axis)));

    // A map on the ground plane `y = 0` has no south nor north.
    let mut ground = disc(500);
    for p in ground.centers.iter_mut().chain(&mut ground.corners) {
        *p = Vec3::new(p.x, 0.0, -p.y);
    }
    assert!(is_latitude_error(from_mesh(
        ground.clone(),
        Latitudes::Surface
    )));
    let graph = from_mesh(ground, Latitudes::Constant(PI / 4.0)).unwrap();
    assert!(graph.cell_latitude().iter().all(|&l| l == 0.5));
    assert!(graph.cell_normal().iter().all(|&n| n.y > 0.999));
}

/// Some cells of a planet can face its center, as under an overhang.
#[test]
fn a_planet_is_a_closed_mesh_with_the_origin_inside() {
    let axis = Latitudes::PoleAxis(Vec3::X);
    // Moves the origin next to the surface of the tube, inside and outside of the doughnut.
    for (x, planet) in [(-1.35, true), (-1.45, false)] {
        let mut mesh = doughnut(80, 30);
        for p in mesh.centers.iter_mut().chain(&mut mesh.corners) {
            p.x += x;
        }
        assert_eq!(WorldGraph::from_mesh(mesh, axis).is_ok(), planet);
    }
}

#[test]
fn invalid_meshes_are_rejected() {
    assert!(WorldGraph::from_mesh(two_squares(), Latitudes::Surface).is_ok());
    type Change = fn(&mut CellMesh);
    let cases: [(&str, Change); 22] = [
        ("one polygon per center", |m| m.centers.truncate(1)),
        ("two cells", |m| *m = CellMesh::default()),
        ("two cells", |m| {
            m.centers.truncate(1);
            m.polygons.truncate(1);
        }),
        ("within ±1000", |m| m.centers[0].x = f32::NAN),
        ("within ±1000", |m| m.corners[0].y = f32::NEG_INFINITY),
        ("within ±1000", |m| m.corners[0].z = 1001.0),
        ("fewer than three", |m| m.polygons[0] = vec![0, 1]),
        ("does not exist", |m| m.polygons[0][0] = 6),
        ("repeats a corner", |m| m.polygons[0] = vec![0, 1, 4, 1]),
        ("almost no area", |m| *m = scaled(m.clone(), 1e-12)),
        ("almost no area", |m| {
            m.corners[3] = Vec3::ZERO;
            m.corners[4] = m.corners[1];
        }),
        ("not convex", |m| {
            m.centers[0] = Vec3::new(0.8, 0.8, 0.0);
            m.corners[0] = Vec3::new(0.7, 0.7, 0.0);
        }),
        // The last corner goes back over the side before it.
        ("not convex", |m| {
            m.corners.push(Vec3::new(0.0, 0.5, 0.0));
            m.corners.push(Vec3::new(0.0, -1.0, 0.0));
            m.polygons[0] = vec![0, 1, 4, 3, 7, 6];
        }),
        // The same square twice, on corners with their own indices.
        ("crosses itself", |m| {
            let again = [0, 1, 4, 3].map(|v| m.corners[v]);
            m.corners.extend(again);
            m.polygons[0] = vec![0, 1, 4, 3, 6, 7, 8, 9];
        }),
        ("far from the plane", |m| m.centers[0].z = 2.0),
        ("outside its polygon", |m| m.centers[0].x = 1.2),
        ("on its center", |m| {
            m.centers[0].x = 1.0;
            m.centers[1].x = 1.0;
        }),
        ("opposite orientations", |m| m.polygons[1].reverse()),
        ("folded onto", |m| {
            m.centers[1] = Vec3::new(0.4, 0.5, 0.0);
            m.corners[2].x = 0.0;
            m.corners[5].x = 0.0;
        }),
        ("more than two cells", |m| {
            m.corners.push(Vec3::new(1.0, 0.0, 1.0));
            m.corners.push(Vec3::new(1.0, 1.0, 1.0));
            m.centers.push(Vec3::new(1.0, 0.5, 0.5));
            m.polygons.push(vec![1, 6, 7, 4]);
        }),
        ("more than one side", |m| {
            m.corners.push(Vec3::new(1.0, 0.5, 0.0));
            m.polygons = vec![vec![0, 1, 6, 4, 3], vec![1, 2, 5, 4, 6]];
        }),
        ("not all connected", |m| {
            m.corners.push(m.corners[1]);
            m.polygons[1][0] = 6;
        }),
    ];
    for (expected, change) in cases {
        let mut mesh = two_squares();
        change(&mut mesh);
        match WorldGraph::from_mesh(mesh, Latitudes::Surface) {
            Err(error @ WorldgenError::DegenerateMesh(_)) => {
                assert!(error.to_string().contains(expected), "{expected}: {error}");
            }
            other => panic!("{expected}: {other:?}"),
        }
    }
    assert!(WorldGraph::new(Tessellation::Mesh, 1, None).is_err());
}

/// Lengths with ratios out of the `f32` range are rejected, also on load; the pipeline is finite
/// just above them.
#[test]
fn almost_no_length_between_neighbors_is_rejected() {
    let mesh = |distance: f32, side: f32| {
        let mut mesh = two_squares();
        for p in mesh.centers.iter_mut().chain(&mut mesh.corners) {
            p.x -= 1.0;
        }
        mesh.centers[0] = Vec3::new(-0.5 * distance, 0.2 * side, 0.0);
        mesh.centers[1] = Vec3::new(0.5 * distance, 0.2 * side, 0.0);
        mesh.corners[4].y = side;
        mesh
    };
    let mut config = WorldgenConfig::default();
    config.tectonics.plate_count = 2;
    let valid = serde_json::to_value(graph(mesh(1.0, 1.0))).unwrap();
    for (short, distance, side) in [
        ("almost coincide", 1e-38, 1.0),
        ("almost no length", 1.0, 1e-44),
    ] {
        let mesh = mesh(distance, side);
        let mut json = valid.clone();
        json["cell_position"] = serde_json::to_value(&mesh.centers).unwrap();
        json["dual_vertices"] = serde_json::to_value(&mesh.corners).unwrap();
        let error = WorldGraph::from_mesh(mesh, Latitudes::Surface).unwrap_err();
        assert!(error.to_string().contains(short), "{error}");
        let error = serde_json::from_value::<WorldGraph>(json).unwrap_err();
        assert!(error.to_string().contains(short), "{error}");
    }
    for (distance, side) in [(2e-18, 1.0), (1.0, 2e-18)] {
        let world = PlanetBuilder::from_mesh(mesh(distance, side), 1)
            .with_config(config.clone())
            .build()
            .unwrap();
        assert!(is_finite(&world), "{distance} {side}");
    }
}

/// The band of a Möbius strip closes with the orientation reversed.
#[test]
fn a_non_orientable_mesh_is_rejected() {
    let n = 24u32;
    let mut mesh = CellMesh::default();
    let point = |i: u32, width: f32| {
        let angle = TAU * i as f32 / n as f32;
        let ((s, c), (hs, hc)) = (libm::sincosf(angle), libm::sincosf(angle / 2.0));
        Vec3::new((1.0 + width * hc) * c, (1.0 + width * hc) * s, width * hs)
    };
    for i in 0..n {
        mesh.corners.extend([point(i, -0.2), point(i, 0.2)]);
        let (a, b) = (2 * i, 2 * i + 1);
        // After a turn the two borders are swapped.
        let (c, d) = if i + 1 == n { (1, 0) } else { (a + 2, b + 2) };
        mesh.polygons.push(vec![a, c, d, b]);
    }
    for polygon in &mesh.polygons {
        let sum: Vec3 = polygon.iter().map(|&v| mesh.corners[v as usize]).sum();
        mesh.centers.push(sum / 4.0);
    }
    let error = WorldGraph::from_mesh(mesh, Latitudes::Surface).unwrap_err();
    assert!(error.to_string().contains("orientations"), "{error}");
}

#[test]
fn a_custom_graph_survives_serialization_and_corrupted_ones_are_rejected() {
    let axis = Latitudes::PoleAxis(Vec3::new(1.0, 2.0, 0.5));
    for (mesh, latitudes) in [(asteroid(500), axis), (disc(500), Latitudes::Surface)] {
        let graph = WorldGraph::from_mesh(mesh, latitudes).unwrap();
        let json = serde_json::to_value(&graph).unwrap();
        let load = serde_json::from_value::<WorldGraph>;
        let back = load(json.clone()).unwrap();
        assert_eq!(serde_json::to_value(&back).unwrap(), json);

        // What follows from the mesh is not trusted.
        let mut changed = json.clone();
        changed["cell_area"][0] = (-1.0).into();
        changed["cell_count"] = 7.into();
        changed["edge_distance"] = serde_json::json!([]);
        let back = load(changed).unwrap();
        assert_eq!(serde_json::to_value(&back).unwrap(), json);

        for (field, index, value) in [
            ("cell_polygon_vertices", 0, 1_000_000),
            ("cell_polygon_offsets", 1, 1_000_000),
            ("cell_polygon_offsets", 2, 0),
            ("cell_polygon_offsets", 0, 1),
        ] {
            let mut corrupted = json.clone();
            corrupted[field][index] = value.into();
            assert!(load(corrupted).is_err(), "{field}");
        }
        let mut corrupted = json.clone();
        let vertices = corrupted["cell_polygon_vertices"].as_array_mut().unwrap();
        vertices.push(0.into());
        assert!(load(corrupted).is_err());
        let mut corrupted = json.clone();
        corrupted["cell_position"][0][0] = 1e30.into();
        assert!(load(corrupted).is_err());
    }
}
