//! Topological and metric invariants of `WorldGraph`.

use bergraph::graph_edges::GraphEdgeStorage;
use bergraph::graph_view::GraphView;
use glam::{Vec2, Vec3};
use world_builder::{CellId, DEFAULT_JITTER, Tessellation, WorldGraph, WorldgenError};

fn goldberg(max_cells: usize, jitter: f32, seed: u64) -> WorldGraph {
    WorldGraph::new(
        Tessellation::GoldbergSphere { max_cells, jitter },
        seed,
        None,
    )
    .unwrap()
}

fn graphs() -> Vec<WorldGraph> {
    vec![
        goldberg(12, 0.0, 0),
        goldberg(1000, 0.0, 0),
        goldberg(1000, DEFAULT_JITTER, 1),
        goldberg(5000, DEFAULT_JITTER, 2),
    ]
}

fn quad(max_cells: usize) -> WorldGraph {
    WorldGraph::new(Tessellation::QuadSphere { max_cells }, 0, None).unwrap()
}

fn voronoi_sphere(max_cells: usize, seed: u64) -> WorldGraph {
    WorldGraph::new(Tessellation::VoronoiSphere { max_cells }, seed, None).unwrap()
}

/// Spherical topologies whose polygons are Voronoi cells, orthogonal to the generator chords.
fn voronoi_spheres() -> Vec<WorldGraph> {
    let mut graphs = graphs();
    graphs.extend([
        voronoi_sphere(12, 0),
        voronoi_sphere(100, 1),
        voronoi_sphere(1000, 2),
        voronoi_sphere(5000, 3),
    ]);
    graphs
}

/// Every spherical topology.
fn spheres() -> Vec<WorldGraph> {
    let mut graphs = voronoi_spheres();
    graphs.extend([quad(6), quad(24), quad(1000), quad(5000)]);
    graphs
}

#[test]
fn cell_count_is_the_largest_goldberg_number_within_max_cells() {
    assert_eq!(goldberg(12, 0.0, 0).cell_count(), 12);
    assert_eq!(goldberg(41, 0.0, 0).cell_count(), 12);
    assert_eq!(goldberg(42, 0.0, 0).cell_count(), 42);
    assert_eq!(goldberg(1000, 0.0, 0).cell_count(), 812);
}

#[test]
fn twelve_pentagons_and_the_rest_hexagons() {
    for graph in graphs() {
        let degrees: Vec<usize> = (0..graph.cell_count())
            .map(|i| graph.neighbors(CellId(i)).count())
            .collect();
        assert_eq!(degrees.iter().filter(|&&d| d == 5).count(), 12);
        assert!(degrees.iter().all(|&d| d == 5 || d == 6));
        for i in 0..graph.cell_count() {
            assert_eq!(graph.cell_polygon(CellId(i)).len(), degrees[i as usize]);
        }
    }
}

#[test]
fn a_pentagon_sits_on_the_north_pole() {
    for graph in graphs() {
        let north = (0..graph.cell_count())
            .max_by(|&a, &b| {
                graph.cell_latitude()[a as usize].total_cmp(&graph.cell_latitude()[b as usize])
            })
            .unwrap();
        assert!(graph.cell_latitude()[north as usize] > 0.99999);
        assert_eq!(graph.neighbors(CellId(north)).count(), 5);
    }
}

#[test]
fn twins_are_an_involution_between_the_same_cells() {
    for graph in spheres() {
        let csr = graph.topology().edges();
        for edge in csr.all() {
            let twin = csr.twin(edge.key).unwrap();
            assert_eq!(csr.twin(twin), Some(edge.key));
            let back = graph
                .neighbors(CellId(edge.to.id() as u32))
                .find(|&(id, _)| id == twin)
                .unwrap();
            assert_eq!(back.1, CellId(edge.from.id() as u32));
        }
    }
}

#[test]
fn euler_characteristic_is_two_and_areas_cover_the_sphere() {
    for graph in spheres() {
        let vertices = graph.dual_vertices().len() as i64;
        let edges = graph.edge_distance().len() as i64 / 2;
        let faces = graph.cell_count() as i64;
        assert_eq!(vertices - edges + faces, 2);
        let total: f64 = graph.cell_area().iter().map(|&a| f64::from(a)).sum();
        assert!((total - 4.0 * std::f64::consts::PI).abs() < 1e-5, "{total}");
    }
}

#[test]
fn tangent_bases_and_edge_directions_are_orthonormal() {
    for graph in spheres() {
        for i in 0..graph.cell_count() as usize {
            let (n, e, north) = (
                graph.cell_normal()[i],
                graph.cell_tangent_east()[i],
                graph.cell_tangent_north()[i],
            );
            for v in [n, e, north] {
                assert!((v.length() - 1.0).abs() < 1e-5);
            }
            assert!(
                n.dot(e).abs() < 1e-5 && n.dot(north).abs() < 1e-5 && e.dot(north).abs() < 1e-5
            );
            assert!(north.y >= -1e-5, "north points towards +Y");
            for (edge, _) in graph.neighbors(CellId(i as u32)) {
                let u = graph.edge_direction()[edge.id()];
                assert!((u.length() - 1.0).abs() < 1e-5);
                assert!(u.dot(n).abs() < 1e-5);
            }
        }
    }
}

#[test]
fn polygons_are_counterclockwise_around_the_normal() {
    for graph in spheres() {
        for i in 0..graph.cell_count() {
            let corners: Vec<_> = graph
                .cell_polygon(CellId(i))
                .iter()
                .map(|&v| graph.dual_vertices()[v as usize])
                .collect();
            let n = graph.cell_normal()[i as usize];
            for k in 0..corners.len() {
                let (a, b, c) = (
                    corners[k],
                    corners[(k + 1) % corners.len()],
                    corners[(k + 2) % corners.len()],
                );
                assert!((b - a).cross(c - b).dot(n) > 0.0);
            }
        }
    }
}

#[test]
fn quad_sphere_has_quadrilaterals_and_eight_corners_of_valence_three() {
    for (max_cells, side) in [(6, 1), (53, 2), (1000, 12), (5000, 28)] {
        let graph = quad(max_cells);
        assert_eq!(graph.cell_count() as usize, 6 * side * side);
        for i in 0..graph.cell_count() {
            assert_eq!(graph.neighbors(CellId(i)).count(), 4);
            assert_eq!(graph.cell_polygon(CellId(i)).len(), 4);
        }
        let mut valence = vec![0; graph.dual_vertices().len()];
        for i in 0..graph.cell_count() {
            for &v in graph.cell_polygon(CellId(i)) {
                valence[v as usize] += 1;
            }
        }
        assert_eq!(valence.iter().filter(|&&k| k == 3).count(), 8);
        assert!(valence.iter().all(|&k| k == 3 || k == 4));
    }
}

#[test]
fn voronoi_sphere_has_max_cells_irregular_cells_for_every_seed() {
    for seed in 0..10 {
        for lloyd in [None, Some(0)] {
            let tessellation = Tessellation::VoronoiSphere { max_cells: 3000 };
            let graph = WorldGraph::new(tessellation, seed, lloyd).unwrap();
            assert_eq!(graph.cell_count(), 3000);
            let degrees: Vec<usize> = (0..graph.cell_count())
                .map(|i| graph.neighbors(CellId(i)).count())
                .collect();
            assert!(degrees.iter().any(|&d| d != 6));
        }
    }
    let a = voronoi_sphere(500, 7);
    assert_eq!(a.cell_position(), voronoi_sphere(500, 7).cell_position());
    assert_ne!(a.cell_position(), voronoi_sphere(500, 8).cell_position());
}

#[test]
fn same_seed_same_graph_and_jitter_depends_on_the_seed() {
    let a = goldberg(2000, DEFAULT_JITTER, 7);
    let b = goldberg(2000, DEFAULT_JITTER, 7);
    let c = goldberg(2000, DEFAULT_JITTER, 8);
    assert_eq!(a.cell_position(), b.cell_position());
    assert_eq!(a.edge_shared_length(), b.edge_shared_length());
    assert_ne!(a.cell_position(), c.cell_position());
    assert_eq!(
        goldberg(2000, 0.0, 7).cell_position(),
        goldberg(2000, 0.0, 8).cell_position()
    );
}

#[test]
fn invalid_parameters_are_rejected() {
    let new = |tessellation| WorldGraph::new(tessellation, 0, None).unwrap_err();
    for jitter in [-0.1, 0.5, f32::NAN] {
        assert!(matches!(
            new(Tessellation::GoldbergSphere {
                max_cells: 100,
                jitter
            }),
            WorldgenError::InvalidParameter { name: "jitter", .. }
        ));
    }
    assert!(matches!(
        new(Tessellation::GoldbergSphere {
            max_cells: 11,
            jitter: 0.0
        }),
        WorldgenError::InvalidParameter {
            name: "max_cells",
            ..
        }
    ));
    assert!(matches!(
        new(Tessellation::GoldbergSphere {
            max_cells: usize::MAX,
            jitter: 0.0
        }),
        WorldgenError::InvalidParameter {
            name: "max_cells",
            ..
        }
    ));
    for max_cells in [11, usize::MAX] {
        assert!(matches!(
            new(Tessellation::VoronoiSphere { max_cells }),
            WorldgenError::InvalidParameter {
                name: "max_cells",
                ..
            }
        ));
    }
    for max_cells in [5, usize::MAX] {
        assert!(matches!(
            new(Tessellation::QuadSphere { max_cells }),
            WorldgenError::InvalidParameter {
                name: "max_cells",
                ..
            }
        ));
    }
}

#[test]
fn serde_round_trip_and_corrupted_input_is_rejected() {
    let graph = goldberg(200, DEFAULT_JITTER, 3);
    let json = serde_json::to_string(&graph).unwrap();
    let back: WorldGraph = serde_json::from_str(&json).unwrap();
    assert_eq!(back.cell_position(), graph.cell_position());
    assert_eq!(back.edge_distance(), graph.edge_distance());

    let mut value: serde_json::Value = serde_json::from_str(&json).unwrap();
    value["cell_area"].as_array_mut().unwrap().pop();
    assert!(serde_json::from_value::<WorldGraph>(value).is_err());
}

#[test]
fn shared_sides_are_perpendicular_to_the_generator_chords_and_twins_agree() {
    for graph in voronoi_spheres() {
        let csr = graph.topology().edges();
        for i in 0..graph.cell_count() {
            let p = graph.cell_position()[i as usize];
            for (edge, j) in graph.neighbors(CellId(i)) {
                let twin = csr.twin(edge).unwrap().id();
                let e = edge.id();
                assert_eq!(graph.edge_distance()[e], graph.edge_distance()[twin]);
                assert_eq!(
                    graph.edge_shared_length()[e],
                    graph.edge_shared_length()[twin]
                );
                let q = graph.cell_position()[j.0 as usize];
                let shared: Vec<_> = graph
                    .cell_polygon(CellId(i))
                    .iter()
                    .filter(|v| graph.cell_polygon(j).contains(v))
                    .map(|&v| graph.dual_vertices()[v as usize])
                    .collect();
                assert_eq!(shared.len(), 2);
                let side = shared[1] - shared[0];
                // The f32 corners give no direction to sides far shorter than the chord.
                if side.length() < 1e-3 * (q - p).length() {
                    continue;
                }
                assert!(side.normalize().dot((q - p).normalize()).abs() < 1e-3);
            }
        }
    }
}

#[test]
fn jittered_meshes_are_valid_or_rejected() {
    for seed in 0..20 {
        for (jitter, lloyd) in [(DEFAULT_JITTER, Some(0)), (0.3, None), (0.45, Some(0))] {
            let tessellation = Tessellation::GoldbergSphere {
                max_cells: 3000,
                jitter,
            };
            match WorldGraph::new(tessellation, seed, lloyd) {
                Ok(graph) => {
                    let total: f64 = graph.cell_area().iter().map(|&a| f64::from(a)).sum();
                    assert!((total - 4.0 * std::f64::consts::PI).abs() < 1e-5, "{total}");
                }
                Err(error) => assert!(matches!(error, WorldgenError::DegenerateMesh(_))),
            }
        }
    }
}

fn grid(tessellation: Tessellation, seed: u64) -> WorldGraph {
    WorldGraph::new(tessellation, seed, None).unwrap()
}

fn flat_graphs() -> Vec<WorldGraph> {
    let mut graphs = vec![grid(
        Tessellation::PlanarSquare {
            max_cells: 600,
            aspect_ratio: 1.5,
        },
        0,
    )];
    for (jitter, seed) in [(0.0, 0), (DEFAULT_JITTER, 1), (DEFAULT_JITTER, 2)] {
        graphs.push(grid(
            Tessellation::PlanarHex {
                max_cells: 1000,
                aspect_ratio: 2.0,
                jitter,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::TorusHex {
                max_cells: 1000,
                aspect_ratio: 1.5,
                jitter,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::RingHex {
                max_cells: 2000,
                width_ratio: 0.2,
                overshoot: 0.1,
                jitter,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::WrapHex {
                max_cells: 1000,
                aspect_ratio: 2.0,
                jitter,
            },
            seed,
        ));
    }
    graphs
}

fn voronoi_flat_graphs() -> Vec<WorldGraph> {
    let mut graphs = Vec::new();
    for (max_cells, seed) in [(500, 0), (1000, 1), (3000, 2)] {
        graphs.push(grid(
            Tessellation::VoronoiPlane {
                max_cells,
                aspect_ratio: 1.5,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::VoronoiTorus {
                max_cells,
                aspect_ratio: 1.5,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::VoronoiRing {
                max_cells,
                // The last ring is wide enough to be cut at 1 + overshoot.
                width_ratio: if seed == 2 { 0.5 } else { 0.3 },
                overshoot: 0.1,
            },
            seed,
        ));
        graphs.push(grid(
            Tessellation::VoronoiWrap {
                max_cells,
                aspect_ratio: 1.5,
            },
            seed,
        ));
    }
    graphs
}

/// Smallest grids: valid topologies whose cells are too large for chords to match the ring arcs.
fn tiny_grids() -> Vec<WorldGraph> {
    let mut graphs = vec![grid(
        Tessellation::PlanarSquare {
            max_cells: 4,
            aspect_ratio: 1.0,
        },
        0,
    )];
    graphs.push(grid(
        Tessellation::PlanarHex {
            max_cells: 4,
            aspect_ratio: 1.0,
            jitter: 0.0,
        },
        0,
    ));
    graphs.push(grid(
        Tessellation::TorusHex {
            max_cells: 16,
            aspect_ratio: 1.2,
            jitter: 0.0,
        },
        0,
    ));
    graphs.push(grid(
        Tessellation::RingHex {
            max_cells: 6,
            width_ratio: 0.1,
            overshoot: 0.1,
            jitter: 0.0,
        },
        0,
    ));
    graphs.push(grid(
        Tessellation::WrapHex {
            max_cells: 6,
            aspect_ratio: 2.0,
            jitter: 0.0,
        },
        0,
    ));
    graphs
}

/// Offset from cell `i` to `v` on the tangent plane of `i`, with the minimum image on the
/// periodic axes.
fn local(graph: &WorldGraph, i: usize, v: Vec3) -> Vec2 {
    let mut d = v - graph.cell_position()[i];
    match graph.tessellation() {
        Tessellation::TorusHex { aspect_ratio, .. }
        | Tessellation::VoronoiTorus { aspect_ratio, .. } => {
            let period = Vec2::new(2.0 * aspect_ratio, 2.0);
            let wrapped = d.truncate() - period * (d.truncate() / period).round();
            d = wrapped.extend(0.0);
        }
        Tessellation::WrapHex { aspect_ratio, .. }
        | Tessellation::VoronoiWrap { aspect_ratio, .. } => {
            let period = 2.0 * aspect_ratio;
            d.x -= period * (d.x / period).round();
        }
        _ => {}
    }
    Vec2::new(
        d.dot(graph.cell_tangent_east()[i]),
        d.dot(graph.cell_tangent_north()[i]),
    )
}

#[test]
fn grids_fit_max_cells_and_flag_their_borders() {
    for graph in flat_graphs().into_iter().chain(tiny_grids()) {
        let (max_cells, full) = match graph.tessellation() {
            Tessellation::PlanarSquare { max_cells, .. } => (max_cells, 4),
            Tessellation::PlanarHex { max_cells, .. }
            | Tessellation::TorusHex { max_cells, .. }
            | Tessellation::RingHex { max_cells, .. }
            | Tessellation::WrapHex { max_cells, .. } => (max_cells, 6),
            _ => unreachable!(),
        };
        assert!(graph.cell_count() as usize <= max_cells);
        if max_cells >= 600 {
            assert!(graph.cell_count() as usize * 10 >= max_cells * 8);
        }
        let closed = matches!(graph.tessellation(), Tessellation::TorusHex { .. });
        for i in 0..graph.cell_count() {
            let border = graph.cell_is_boundary()[i as usize];
            assert_eq!(border, graph.neighbors(CellId(i)).count() < full);
            assert!(!(closed && border));
            assert!(graph.cell_latitude()[i as usize].abs() <= 1.0);
        }
    }
}

#[test]
fn grid_twins_are_an_involution_with_equal_metrics() {
    for graph in flat_graphs()
        .into_iter()
        .chain(tiny_grids())
        .chain(voronoi_flat_graphs())
    {
        let csr = graph.topology().edges();
        for edge in csr.all() {
            let twin = csr.twin(edge.key).unwrap();
            assert_eq!(csr.twin(twin), Some(edge.key));
            let back = graph
                .neighbors(CellId(edge.to.id() as u32))
                .find(|&(id, _)| id == twin)
                .unwrap();
            assert_eq!(back.1, CellId(edge.from.id() as u32));
            let (e, t) = (edge.key.id(), twin.id());
            assert_eq!(graph.edge_distance()[e], graph.edge_distance()[t]);
            assert_eq!(graph.edge_shared_length()[e], graph.edge_shared_length()[t]);
        }
    }
}

#[test]
fn grid_euler_characteristic_counts_border_sides() {
    // V: polygon corners, E: distinct polygon sides (shared or on the border), F: cells.
    for graph in flat_graphs()
        .into_iter()
        .chain(tiny_grids())
        .chain(voronoi_flat_graphs())
    {
        let mut sides = std::collections::BTreeMap::new();
        for i in 0..graph.cell_count() {
            let polygon = graph.cell_polygon(CellId(i));
            for k in 0..polygon.len() {
                let (a, b) = (polygon[k], polygon[(k + 1) % polygon.len()]);
                *sides.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        let shared = sides.values().filter(|&&count| count == 2).count();
        assert!(sides.values().all(|&count| count <= 2));
        assert_eq!(shared, graph.edge_distance().len() / 2);
        let chi =
            graph.dual_vertices().len() as i64 - sides.len() as i64 + i64::from(graph.cell_count());
        let expected = match graph.tessellation() {
            Tessellation::TorusHex { .. }
            | Tessellation::RingHex { .. }
            | Tessellation::VoronoiTorus { .. }
            | Tessellation::VoronoiRing { .. }
            | Tessellation::WrapHex { .. }
            | Tessellation::VoronoiWrap { .. } => 0,
            _ => 1,
        };
        assert_eq!(chi, expected, "{:?}", graph.tessellation());
    }
}

#[test]
fn grid_areas_cover_the_domain() {
    for graph in flat_graphs()
        .into_iter()
        .chain(tiny_grids())
        .chain(voronoi_flat_graphs())
    {
        let total: f64 = graph.cell_area().iter().map(|&a| f64::from(a)).sum();
        let expected = match graph.tessellation() {
            Tessellation::PlanarSquare { aspect_ratio, .. }
            | Tessellation::TorusHex { aspect_ratio, .. }
            | Tessellation::VoronoiPlane { aspect_ratio, .. }
            | Tessellation::VoronoiTorus { aspect_ratio, .. }
            | Tessellation::WrapHex { aspect_ratio, .. }
            | Tessellation::VoronoiWrap { aspect_ratio, .. } => 4.0 * f64::from(aspect_ratio),
            Tessellation::RingHex { .. } | Tessellation::VoronoiRing { .. } => {
                let y_max = graph
                    .cell_position()
                    .iter()
                    .map(|p| p.y)
                    .fold(0.0, f32::max);
                4.0 * std::f64::consts::PI * f64::from(y_max)
            }
            // The zig-zag sides of a hexagonal plane cover no simple rectangle.
            _ => continue,
        };
        assert!(
            (total - expected).abs() < 1e-4 * expected,
            "{total} {expected}"
        );
    }
}

#[test]
fn grid_bases_directions_and_polygons_are_consistent() {
    for graph in flat_graphs().into_iter().chain(voronoi_flat_graphs()) {
        let csr = graph.topology().edges();
        for i in 0..graph.cell_count() as usize {
            let (n, e, north) = (
                graph.cell_normal()[i],
                graph.cell_tangent_east()[i],
                graph.cell_tangent_north()[i],
            );
            for v in [n, e, north] {
                assert!((v.length() - 1.0).abs() < 1e-5);
            }
            assert!((e.cross(north) - n).length() < 1e-5);
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let u = graph.edge_direction()[edge.id()];
                assert!((u.length() - 1.0).abs() < 1e-5);
                assert!(u.dot(n).abs() < 1e-5);
                // Across a seam the twin points back and the chord matches the distance.
                let back = graph.edge_direction()[csr.twin(edge).unwrap().id()];
                let j_frame = |v: Vec3| {
                    let k = j.0 as usize;
                    let (east, north) =
                        (graph.cell_tangent_east()[k], graph.cell_tangent_north()[k]);
                    Vec2::new(v.dot(east), v.dot(north))
                };
                // The torus basis flips between cells, while its directions are plain (u, v).
                let reverse = match graph.tessellation() {
                    Tessellation::TorusHex { .. } | Tessellation::VoronoiTorus { .. } => {
                        u.dot(back)
                    }
                    _ => Vec2::new(u.dot(e), u.dot(north)).dot(j_frame(back)),
                };
                assert!(reverse < -0.99);
                let chord = local(&graph, i, graph.cell_position()[j.0 as usize]);
                let d = graph.edge_distance()[edge.id()];
                // On a ring the tangent projection shortens an arc of length d by up to d^3 / 6.
                assert!((chord.length() - d).abs() < 0.01 * d + d * d * d / 6.0);
                assert!(chord.normalize().dot(Vec2::new(u.dot(e), u.dot(north))) > 0.999);
                // The shared side is perpendicular to the generator chord.
                let shared: Vec<_> = graph
                    .cell_polygon(CellId(i as u32))
                    .iter()
                    .filter(|v| graph.cell_polygon(j).contains(v))
                    .map(|&v| local(&graph, i, graph.dual_vertices()[v as usize]))
                    .collect();
                assert_eq!(shared.len(), 2);
                // Voronoi sides can be too short for their f32 corners to give a direction.
                if graph.edge_shared_length()[edge.id()] < 1e-3 * d {
                    continue;
                }
                assert!(
                    (shared[1] - shared[0])
                        .normalize()
                        .dot(chord.normalize())
                        .abs()
                        < 1e-2
                );
            }
            let corners: Vec<_> = graph
                .cell_polygon(CellId(i as u32))
                .iter()
                .map(|&v| local(&graph, i, graph.dual_vertices()[v as usize]))
                .collect();
            for k in 0..corners.len() {
                let (a, b, c) = (
                    corners[k],
                    corners[(k + 1) % corners.len()],
                    corners[(k + 2) % corners.len()],
                );
                assert!((b - a).perp_dot(c - b) > 0.0);
            }
        }
        let distances = graph.edge_distance();
        let min = distances.iter().copied().fold(f32::INFINITY, f32::min);
        let max = distances.iter().copied().fold(0.0, f32::max);
        // Voronoi cells vary more than grid cells, but far less than a seam jump.
        let spread = match graph.tessellation() {
            Tessellation::VoronoiPlane { .. }
            | Tessellation::VoronoiTorus { .. }
            | Tessellation::VoronoiRing { .. }
            | Tessellation::VoronoiWrap { .. } => 4.0,
            _ => 2.0,
        };
        assert!(max < spread * min, "metric jump: {min} {max}");
    }
}

#[test]
fn voronoi_flat_cells_are_about_max_cells_with_flagged_borders() {
    for graph in voronoi_flat_graphs() {
        let (max_cells, y_border) = match graph.tessellation() {
            Tessellation::VoronoiPlane { max_cells, .. }
            | Tessellation::VoronoiWrap { max_cells, .. } => (max_cells, Some(1.0)),
            Tessellation::VoronoiTorus { max_cells, .. } => (max_cells, None),
            Tessellation::VoronoiRing {
                max_cells,
                width_ratio,
                overshoot,
            } => (
                max_cells,
                Some((std::f32::consts::PI * width_ratio).min(1.0 + overshoot)),
            ),
            _ => unreachable!(),
        };
        let count = graph.cell_count() as usize;
        assert!(
            count * 10 >= max_cells * 9 && count * 10 <= max_cells * 14,
            "{count}"
        );
        let x_border = match graph.tessellation() {
            Tessellation::VoronoiPlane { aspect_ratio, .. } => Some(aspect_ratio),
            _ => None,
        };
        let on = |v: f32, border: Option<f32>| border.is_some_and(|b| (v.abs() - b).abs() < 1e-5);
        for i in 0..count {
            let p = graph.cell_position()[i];
            assert_eq!(
                graph.cell_is_boundary()[i],
                on(p.x, x_border) || on(p.y, y_border)
            );
            assert!(graph.cell_latitude()[i].abs() <= 1.0);
        }
        let degrees: Vec<usize> = (0..graph.cell_count())
            .filter(|&i| !graph.cell_is_boundary()[i as usize])
            .map(|i| graph.neighbors(CellId(i)).count())
            .collect();
        assert!(degrees.iter().any(|&d| d != 6));
    }
    let plane = |seed| {
        grid(
            Tessellation::VoronoiPlane {
                max_cells: 500,
                aspect_ratio: 1.0,
            },
            seed,
        )
    };
    assert_eq!(plane(7).cell_position(), plane(7).cell_position());
    assert_ne!(plane(7).cell_position(), plane(8).cell_position());
}

#[test]
fn ring_hexagons_are_regular_until_the_borders_pass_the_overshoot() {
    let ring = |width_ratio| {
        grid(
            Tessellation::RingHex {
                max_cells: 2000,
                width_ratio,
                overshoot: 0.2,
                jitter: 0.0,
            },
            0,
        )
    };
    let extent = |graph: &WorldGraph| {
        let y = graph.cell_position().iter().map(|p| p.y.abs());
        let (min, max) = graph
            .edge_distance()
            .iter()
            .fold((f32::INFINITY, 0.0f32), |(lo, hi), &d| {
                (lo.min(d), hi.max(d))
            });
        (y.fold(0.0, f32::max), max / min)
    };
    let (y_max, spread) = extent(&ring(0.25));
    assert!(y_max < 1.0 && spread < 1.0 + 1e-3);
    let (y_max, spread) = extent(&ring(0.5));
    assert!((y_max - 1.2).abs() < 1e-5 && spread > 1.05);
    let too_wide = Tessellation::RingHex {
        max_cells: 2000,
        width_ratio: 1.0,
        overshoot: 0.2,
        jitter: 0.0,
    };
    assert!(matches!(
        WorldGraph::new(too_wide, 0, None),
        Err(WorldgenError::InvalidParameter {
            name: "width_ratio",
            ..
        })
    ));
}

#[test]
fn grid_jitter_depends_on_the_seed_and_spares_the_borders() {
    let ring = |seed| {
        grid(
            Tessellation::RingHex {
                max_cells: 500,
                width_ratio: 0.3,
                overshoot: 0.1,
                jitter: DEFAULT_JITTER,
            },
            seed,
        )
    };
    let (a, b, c) = (ring(7), ring(7), ring(8));
    assert_eq!(a.cell_position(), b.cell_position());
    assert_ne!(a.cell_position(), c.cell_position());
    let y_max = a.cell_position().iter().map(|p| p.y).fold(0.0, f32::max);
    for i in 0..a.cell_count() as usize {
        let on_border = a.cell_position()[i].y.abs() == y_max;
        assert_eq!(a.cell_is_boundary()[i], on_border);
    }
}

#[test]
fn torus_latitude_and_north_are_cyclic() {
    let graph = grid(
        Tessellation::TorusHex {
            max_cells: 1000,
            aspect_ratio: 1.0,
            jitter: 0.0,
        },
        0,
    );
    for i in 0..graph.cell_count() as usize {
        let v = graph.cell_position()[i].y;
        let latitude = graph.cell_latitude()[i];
        assert!((latitude - (std::f32::consts::PI * v).cos()).abs() < 1e-5);
        // A small step north raises the latitude, except on the pole rows, which keep the
        // unflipped basis.
        if (std::f32::consts::PI * v).sin().abs() < 1e-3 {
            assert_eq!(graph.cell_tangent_east()[i], Vec3::X);
            continue;
        }
        let north = graph.cell_tangent_north()[i].y;
        let ahead = (std::f32::consts::PI * (v + 1e-3 * north)).cos();
        assert!(ahead >= latitude - 1e-6);
    }
}

#[test]
fn invalid_grid_parameters_are_rejected() {
    let name = |tessellation| match WorldGraph::new(tessellation, 0, None).unwrap_err() {
        WorldgenError::InvalidParameter { name, .. } => name,
        error => panic!("{error}"),
    };
    for ratio in [0.0, -1.0, f32::NAN, f32::INFINITY] {
        assert_eq!(
            name(Tessellation::PlanarHex {
                max_cells: 100,
                aspect_ratio: ratio,
                jitter: 0.0
            }),
            "aspect_ratio"
        );
        assert_eq!(
            name(Tessellation::PlanarSquare {
                max_cells: 100,
                aspect_ratio: ratio
            }),
            "aspect_ratio"
        );
        assert_eq!(
            name(Tessellation::TorusHex {
                max_cells: 100,
                aspect_ratio: ratio,
                jitter: 0.0
            }),
            "aspect_ratio"
        );
        assert_eq!(
            name(Tessellation::RingHex {
                max_cells: 100,
                width_ratio: ratio,
                overshoot: 0.1,
                jitter: 0.0
            }),
            "width_ratio"
        );
    }
    for ratio in [0.0, f32::NAN] {
        assert_eq!(
            name(Tessellation::VoronoiPlane {
                max_cells: 100,
                aspect_ratio: ratio
            }),
            "aspect_ratio"
        );
        assert_eq!(
            name(Tessellation::VoronoiTorus {
                max_cells: 100,
                aspect_ratio: ratio
            }),
            "aspect_ratio"
        );
        assert_eq!(
            name(Tessellation::VoronoiRing {
                max_cells: 100,
                width_ratio: ratio,
                overshoot: 0.1
            }),
            "width_ratio"
        );
    }
    for (max_cells, ratio) in [(11, 1.0), (usize::MAX, 1.0), (50, 10.0)] {
        assert_eq!(
            name(Tessellation::VoronoiTorus {
                max_cells,
                aspect_ratio: ratio
            }),
            "max_cells"
        );
    }
    for overshoot in [-0.1, f32::INFINITY, f32::NAN] {
        assert_eq!(
            name(Tessellation::RingHex {
                max_cells: 100,
                width_ratio: 0.2,
                overshoot,
                jitter: 0.0
            }),
            "overshoot"
        );
        assert_eq!(
            name(Tessellation::VoronoiRing {
                max_cells: 100,
                width_ratio: 0.2,
                overshoot
            }),
            "overshoot"
        );
    }
    for jitter in [-0.1, 0.5, f32::NAN] {
        assert_eq!(
            name(Tessellation::TorusHex {
                max_cells: 100,
                aspect_ratio: 1.0,
                jitter
            }),
            "jitter"
        );
    }
    for max_cells in [0, 3, 15, usize::MAX] {
        assert_eq!(
            name(Tessellation::TorusHex {
                max_cells,
                aspect_ratio: 1.0,
                jitter: 0.0
            }),
            "max_cells"
        );
        assert_eq!(
            name(Tessellation::PlanarSquare {
                max_cells: max_cells.min(3),
                aspect_ratio: 1.0
            }),
            "max_cells"
        );
    }
}

#[test]
fn jittered_grids_are_valid_or_rejected() {
    for seed in 0..10 {
        for jitter in [DEFAULT_JITTER, 0.3, 0.45] {
            let tessellations = [
                Tessellation::PlanarHex {
                    max_cells: 2000,
                    aspect_ratio: 1.7,
                    jitter,
                },
                Tessellation::TorusHex {
                    max_cells: 2000,
                    aspect_ratio: 0.6,
                    jitter,
                },
                Tessellation::RingHex {
                    max_cells: 2000,
                    width_ratio: 0.05,
                    overshoot: 0.1,
                    jitter,
                },
                Tessellation::WrapHex {
                    max_cells: 2000,
                    aspect_ratio: 1.7,
                    jitter,
                },
            ];
            for tessellation in tessellations {
                match WorldGraph::new(tessellation, seed, None) {
                    Ok(_) => {}
                    Err(error) => {
                        assert!(jitter > DEFAULT_JITTER);
                        assert!(matches!(error, WorldgenError::DegenerateMesh(_)));
                    }
                }
            }
        }
    }
}
