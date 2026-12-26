//! Plate partition, crust and margins.

use world_builder::{
    BoundaryKind, CellId, Crust, DEFAULT_JITTER, TectonicsConfig, TectonicsLayer, Tessellation,
    WorldGraph, WorldgenError,
};

fn graph() -> WorldGraph {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 5000,
        jitter: DEFAULT_JITTER,
    };
    WorldGraph::new(tessellation, 1, None).unwrap()
}

#[test]
fn every_plate_is_one_connected_region() {
    let graph = graph();
    let config = TectonicsConfig::default();
    let layer = TectonicsLayer::generate(&graph, &config, 7).unwrap();
    let plate = layer.cell_plate();
    assert_eq!(layer.plate_count(), config.plate_count as usize);
    for p in 0..config.plate_count as u16 {
        let cells: Vec<u32> = (0..graph.cell_count())
            .filter(|&i| plate[i as usize] == p)
            .collect();
        assert!(!cells.is_empty());
        let mut seen = vec![false; plate.len()];
        let mut stack = vec![cells[0]];
        seen[cells[0] as usize] = true;
        let mut count = 0;
        while let Some(i) = stack.pop() {
            count += 1;
            for (_, j) in graph.neighbors(CellId(i)) {
                if plate[j.0 as usize] == p && !seen[j.0 as usize] {
                    seen[j.0 as usize] = true;
                    stack.push(j.0);
                }
            }
        }
        assert_eq!(count, cells.len());
    }
}

#[test]
fn continental_crust_covers_the_configured_area() {
    let graph = graph();
    let config = TectonicsConfig::default();
    let layer = TectonicsLayer::generate(&graph, &config, 3).unwrap();
    let total: f32 = graph.cell_area().iter().sum();
    let continental: f32 = (0..graph.cell_count())
        .filter(|&i| layer.crust(CellId(i)) == Crust::Continental)
        .map(|i| graph.cell_area()[i as usize])
        .sum();
    let largest_cell = graph.cell_area().iter().copied().fold(0.0, f32::max);
    assert!(
        (continental / total - config.continental_fraction).abs() <= 2.0 * largest_cell / total
    );
}

#[test]
fn margins_lie_between_plates_and_shape_the_uplift() {
    let graph = graph();
    let config = with(|c: &mut TectonicsConfig| c.transform_threshold = 0.3);
    let layer = TectonicsLayer::generate(&graph, &config, 11).unwrap();
    let plate = layer.cell_plate();
    for i in 0..graph.cell_count() {
        let on_margin = graph
            .neighbors(CellId(i))
            .any(|(_, j)| plate[j.0 as usize] != plate[i as usize]);
        assert_eq!(layer.cell_boundary()[i as usize].is_some(), on_margin);
    }
    let kinds = layer.cell_boundary();
    assert!(kinds.contains(&Some(BoundaryKind::Convergent)));
    assert!(kinds.contains(&Some(BoundaryKind::Divergent)));
    let uplift = layer.cell_uplift();
    assert!(uplift.iter().all(|u| u.is_finite()));
    assert!(uplift.iter().any(|&u| u > 0.1) && uplift.iter().any(|&u| u < -0.1));
    // Far from every margin the crust is not lifted at all.
    let interior = (0..graph.cell_count() as usize)
        .filter(|&i| uplift[i] == 0.0)
        .count();
    assert!(interior > 0);
}

#[test]
fn same_seed_same_plates() {
    let graph = graph();
    let config = TectonicsConfig::default();
    let a = TectonicsLayer::generate(&graph, &config, 5).unwrap();
    let b = TectonicsLayer::generate(&graph, &config, 5).unwrap();
    let c = TectonicsLayer::generate(&graph, &config, 6).unwrap();
    assert_eq!(a.cell_plate(), b.cell_plate());
    assert_eq!(a.cell_uplift(), b.cell_uplift());
    assert_ne!(a.cell_plate(), c.cell_plate());
}

#[test]
fn invalid_config_is_rejected() {
    let graph = graph();
    let cases = [
        with(|c: &mut TectonicsConfig| c.plate_count = 0),
        with(|c: &mut TectonicsConfig| c.plate_count = graph.cell_count() + 1),
        with(|c: &mut TectonicsConfig| c.continental_fraction = 1.5),
        with(|c: &mut TectonicsConfig| c.ridge_width = 0.0),
        with(|c: &mut TectonicsConfig| c.boundary_warp_strength = f32::NAN),
        with(|c: &mut TectonicsConfig| c.continent_noise_frequency = 3e38),
        with(|c: &mut TectonicsConfig| c.continent_noise_octaves = 17),
    ];
    for config in cases {
        assert!(matches!(
            TectonicsLayer::generate(&graph, &config, 0),
            Err(WorldgenError::InvalidParameter { .. })
        ));
    }
}

fn flat_graphs() -> Vec<WorldGraph> {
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
        Tessellation::TorusHex {
            max_cells: 5000,
            aspect_ratio: 1.5,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::RingHex {
            max_cells: 5000,
            width_ratio: 0.3,
            overshoot: 0.2,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::WrapHex {
            max_cells: 5000,
            aspect_ratio: 1.5,
            jitter: DEFAULT_JITTER,
        },
    ];
    tessellations
        .into_iter()
        .map(|t| WorldGraph::new(t, 1, None).unwrap())
        .collect()
}

#[test]
fn flat_topologies_raise_margins_and_landforms() {
    let config = with(|c: &mut TectonicsConfig| c.transform_threshold = 0.3);
    for graph in flat_graphs() {
        let name = format!("{:?}", graph.tessellation());
        let layer = TectonicsLayer::generate(&graph, &config, 11).unwrap();
        assert!(layer.plate_euler_pole().is_empty(), "{name}");
        assert_eq!(layer.plate_count(), config.plate_count as usize, "{name}");
        assert!(
            layer
                .plate_velocity()
                .iter()
                .all(|v| (v.length() - 1.0).abs() < 1e-5),
            "{name}"
        );
        // Open borders are not margins: only a neighbor on another plate makes one.
        let plate = layer.cell_plate();
        for i in 0..graph.cell_count() {
            let on_margin = graph
                .neighbors(CellId(i))
                .any(|(_, j)| plate[j.0 as usize] != plate[i as usize]);
            assert_eq!(
                layer.cell_boundary()[i as usize].is_some(),
                on_margin,
                "{name}"
            );
        }
        let kinds = layer.cell_boundary();
        assert!(kinds.contains(&Some(BoundaryKind::Convergent)), "{name}");
        assert!(kinds.contains(&Some(BoundaryKind::Divergent)), "{name}");
        let uplift = layer.cell_uplift();
        assert!(uplift.iter().all(|u| u.is_finite()), "{name}");
        assert!(
            uplift.iter().any(|&u| u > 0.1) && uplift.iter().any(|&u| u < -0.1),
            "{name}"
        );
    }
}

#[test]
fn same_seed_same_plates_on_flat_topologies() {
    let config = TectonicsConfig::default();
    for graph in flat_graphs() {
        let a = TectonicsLayer::generate(&graph, &config, 5).unwrap();
        let b = TectonicsLayer::generate(&graph, &config, 5).unwrap();
        let c = TectonicsLayer::generate(&graph, &config, 6).unwrap();
        assert_eq!(a.plate_velocity(), b.plate_velocity());
        assert_eq!(a.cell_plate(), b.cell_plate());
        assert_eq!(a.cell_uplift(), b.cell_uplift());
        assert_ne!(a.cell_plate(), c.cell_plate());
    }
}

#[test]
fn landforms_follow_the_crust_on_both_sides() {
    let graph = graph();
    let share_positive = |layer: &TectonicsLayer, kind| {
        let cells: Vec<usize> = (0..graph.cell_count() as usize)
            .filter(|&i| layer.cell_boundary()[i] == Some(kind))
            .collect();
        assert!(!cells.is_empty());
        cells
            .iter()
            .filter(|&&i| layer.cell_uplift()[i] > 0.0)
            .count() as f32
            / cells.len() as f32
    };
    // All continental: convergent margins raise collision ranges, divergent ones open rifts.
    let config = with(|c: &mut TectonicsConfig| {
        c.continental_fraction = 1.0;
        c.transform_threshold = 0.3;
    });
    let layer = TectonicsLayer::generate(&graph, &config, 11).unwrap();
    assert!((0..graph.cell_count()).all(|i| layer.crust(CellId(i)) == Crust::Continental));
    assert!(share_positive(&layer, BoundaryKind::Convergent) > 0.9);
    assert!(share_positive(&layer, BoundaryKind::Divergent) < 0.1);
    // All oceanic: divergent margins raise ridges, convergent ones trench one side only.
    let config = with(|c: &mut TectonicsConfig| {
        c.continental_fraction = 0.0;
        c.transform_threshold = 0.3;
    });
    let layer = TectonicsLayer::generate(&graph, &config, 11).unwrap();
    assert!(share_positive(&layer, BoundaryKind::Divergent) > 0.9);
    let convergent = share_positive(&layer, BoundaryKind::Convergent);
    assert!(convergent > 0.2 && convergent < 0.8, "{convergent}");
}

fn with<T: Default>(change: impl FnOnce(&mut T)) -> T {
    let mut value = T::default();
    change(&mut value);
    value
}
