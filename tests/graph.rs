//! Topological and metric invariants of `WorldGraph`.

use bergraph::graph_edges::GraphEdgeStorage;
use bergraph::graph_view::GraphView;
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
    for graph in graphs() {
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
    for graph in graphs() {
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
    for graph in graphs() {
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
    for graph in graphs() {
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
    assert!(matches!(
        new(Tessellation::QuadSphere { max_cells: 100 }),
        WorldgenError::InvalidParameter {
            name: "tessellation",
            ..
        }
    ));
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
    for graph in graphs() {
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
                let side = (shared[1] - shared[0]).normalize();
                assert!(side.dot((q - p).normalize()).abs() < 1e-3);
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
