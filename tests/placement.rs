//! Placement helpers: Poisson-disk sampling, neighborhood queries, cell scoring.

use world_builder::placement::{cells_within, distance_from, poisson_disk, rank_cells};
use world_builder::{CellId, DEFAULT_JITTER, Tessellation, WorldGraph, WorldgenError};

fn graph() -> WorldGraph {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 2000,
        jitter: DEFAULT_JITTER,
    };
    WorldGraph::new(tessellation, 3, None).unwrap()
}

fn mean_edge_distance(graph: &WorldGraph) -> f32 {
    let d = graph.edge_distance();
    d.iter().sum::<f32>() / d.len() as f32
}

#[test]
fn poisson_disk_keeps_the_minimum_distance_inside_the_filter() {
    let graph = graph();
    let min_distance = 4.0 * mean_edge_distance(&graph);
    let north = |c: CellId| graph.cell_latitude()[c.0 as usize] > 0.0;
    let samples = poisson_disk(&graph, min_distance, 7, north).unwrap();

    assert!(samples.len() > 1);
    assert!(samples.iter().all(|&c| north(c)));
    let distance = distance_from(&graph, &samples).unwrap();
    for &sample in &samples {
        let others: Vec<_> = samples.iter().copied().filter(|&c| c != sample).collect();
        assert!(distance_from(&graph, &others).unwrap()[sample.0 as usize] >= min_distance);
    }
    // Maximal: every accepted northern cell is closer than min_distance to a sample.
    for i in 0..graph.cell_count() {
        if north(CellId(i)) {
            assert!(distance[i as usize] < min_distance);
        }
    }
}

#[test]
fn poisson_disk_is_deterministic_per_seed() {
    let graph = graph();
    let min_distance = 3.0 * mean_edge_distance(&graph);
    let run = |seed| poisson_disk(&graph, min_distance, seed, |_| true).unwrap();
    assert_eq!(run(1), run(1));
    assert_ne!(run(1), run(2));
}

#[test]
fn cells_within_a_radius_are_sorted_and_bounded() {
    let graph = graph();
    let radius = 3.0 * mean_edge_distance(&graph);
    let cells = cells_within(&graph, CellId(10), radius).unwrap();

    assert_eq!(cells[0], (CellId(10), 0.0));
    assert!(cells.windows(2).all(|w| w[0].1 <= w[1].1));
    assert!(cells.iter().all(|&(_, d)| d <= radius));
    let distance = distance_from(&graph, &[CellId(10)]).unwrap();
    let inside = distance.iter().filter(|&&d| d <= radius).count();
    assert_eq!(cells.len(), inside);
}

#[test]
fn distance_from_nothing_is_infinite() {
    let graph = graph();
    let distance = distance_from(&graph, &[]).unwrap();
    assert!(distance.iter().all(|d| d.is_infinite()));
}

#[test]
fn rank_cells_breaks_ties_by_cell_id() {
    let graph = graph();
    let ranked = rank_cells(&graph, |c| if c.0 % 2 == 0 { 1.0 } else { 0.0 });
    assert_eq!(ranked.len(), graph.cell_count() as usize);
    assert_eq!(&ranked[..3], &[CellId(0), CellId(2), CellId(4)]);
    assert_eq!(ranked.last(), Some(&CellId((graph.cell_count() - 2) | 1)));
}

#[test]
fn invalid_inputs_are_rejected() {
    let graph = graph();
    let out = CellId(graph.cell_count());
    let invalid =
        |r: Result<_, WorldgenError>| matches!(r, Err(WorldgenError::InvalidParameter { .. }));
    assert!(invalid(cells_within(&graph, CellId(0), -1.0).map(|_| ())));
    assert!(invalid(
        cells_within(&graph, CellId(0), f32::NAN).map(|_| ())
    ));
    assert!(invalid(cells_within(&graph, out, 1.0).map(|_| ())));
    assert!(invalid(distance_from(&graph, &[out]).map(|_| ())));
    assert!(invalid(
        poisson_disk(&graph, f32::INFINITY, 0, |_| true).map(|_| ())
    ));
}
