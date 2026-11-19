//! Generic, deterministic building blocks for consumers that place things on the graph
//! (resources, fauna, sites, spawn points), which apply their own rules through closures.
//!
//! Distances are geodesic, summed over [`WorldGraph::edge_distance`], so they are in the units
//! of the topology (planet radii on spheres): express radii as fractions of the planet radius
//! or multiples of the mean edge distance, never as a number of steps.

use bergraph::VertexId;
use bergraph::graph_visit::{MultiSourceDijkstra, SearchBuffers};
use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;

use crate::seed::{PLACEMENT, sub_seed};
use crate::{CellId, WorldGraph, WorldgenError};

fn check_radius(name: &'static str, radius: f32) -> Result<(), WorldgenError> {
    if radius.is_finite() && radius >= 0.0 {
        Ok(())
    } else {
        Err(WorldgenError::InvalidParameter {
            name,
            reason: "must be finite and non-negative",
        })
    }
}

fn check_cell(graph: &WorldGraph, name: &'static str, cell: CellId) -> Result<(), WorldgenError> {
    if cell.0 < graph.cell_count() {
        Ok(())
    } else {
        Err(WorldgenError::InvalidParameter {
            name,
            reason: "must be a cell of the graph",
        })
    }
}

/// Geodesic distance of every cell within `max_distance` of the nearest source, nearest first.
/// `buffers` are reused across calls, so repeated small searches cost only the cells they reach.
fn reach(
    graph: &WorldGraph,
    buffers: &mut SearchBuffers<u32>,
    sources: &[CellId],
    max_distance: f64,
) -> impl Iterator<Item = (CellId, f32)> {
    MultiSourceDijkstra::new(max_distance)
        .visit_with(
            buffers,
            graph.topology(),
            sources.iter().map(|c| VertexId::new(c.0 as usize)),
            |e| f64::from(graph.edge_distance()[e.key.id()]),
        )
        .expect("sources are checked cells of the graph")
        .into_iter()
        .map(|(v, at)| (CellId(v.id() as u32), at.distance as f32))
}

/// Cells within geodesic `radius` of `cell` (itself included, at distance 0), with their
/// distance, nearest first.
pub fn cells_within(
    graph: &WorldGraph,
    cell: CellId,
    radius: f32,
) -> Result<Vec<(CellId, f32)>, WorldgenError> {
    check_cell(graph, "cell", cell)?;
    check_radius("radius", radius)?;
    Ok(reach(
        graph,
        &mut SearchBuffers::default(),
        &[cell],
        f64::from(radius),
    )
    .collect())
}

/// Shortest geodesic distance of every cell from the nearest of `sources` (e.g. the coast),
/// indexed by `CellId`; `f32::INFINITY` where no source is reachable or `sources` is empty.
pub fn distance_from(graph: &WorldGraph, sources: &[CellId]) -> Result<Vec<f32>, WorldgenError> {
    for &source in sources {
        check_cell(graph, "sources", source)?;
    }
    let mut distance = vec![f32::INFINITY; graph.cell_count() as usize];
    for (cell, d) in reach(graph, &mut SearchBuffers::default(), sources, f64::INFINITY) {
        distance[cell.0 as usize] = d;
    }
    Ok(distance)
}

/// Poisson-disk sampling on the graph: a maximal random set of cells accepted by `filter`, each
/// at geodesic distance at least `min_distance` from the others. The same `seed` gives the same
/// cells.
pub fn poisson_disk(
    graph: &WorldGraph,
    min_distance: f32,
    seed: u64,
    filter: impl Fn(CellId) -> bool,
) -> Result<Vec<CellId>, WorldgenError> {
    check_radius("min_distance", min_distance)?;
    let mut candidates: Vec<CellId> = (0..graph.cell_count())
        .map(CellId)
        .filter(|&c| filter(c))
        .collect();
    let mut rng = Pcg64::seed_from_u64(sub_seed(seed, PLACEMENT));
    for i in (1..candidates.len()).rev() {
        // shortcut: modulo bias of at most len / 2^64, negligible for any graph size.
        let j = (rng.next_u64() % (i as u64 + 1)) as usize;
        candidates.swap(i, j);
    }

    let mut blocked = vec![false; graph.cell_count() as usize];
    let mut samples = Vec::new();
    let mut buffers = SearchBuffers::default();
    for cell in candidates {
        if blocked[cell.0 as usize] {
            continue;
        }
        samples.push(cell);
        for (near, d) in reach(graph, &mut buffers, &[cell], f64::from(min_distance)) {
            blocked[near.0 as usize] |= d < min_distance;
        }
        blocked[cell.0 as usize] = true;
    }
    Ok(samples)
}

/// All cells ranked by `utility`, highest first; ties go to the lower `CellId`, and a NaN
/// utility is ordered by `f32::total_cmp` (above every number when positive).
pub fn rank_cells(graph: &WorldGraph, utility: impl Fn(CellId) -> f32) -> Vec<CellId> {
    let mut scored: Vec<(f32, CellId)> = (0..graph.cell_count())
        .map(|i| (utility(CellId(i)), CellId(i)))
        .collect();
    scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, cell)| cell).collect()
}
