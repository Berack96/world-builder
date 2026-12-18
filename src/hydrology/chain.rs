//! Thin arms of the lakes turned into rivers: the core of a lake, its cells on a cycle of the
//! lake, stays a lake; the arms hanging off it by bridges become descending rivers along the
//! shortest path from each inflow to an outflow.

use std::collections::BTreeMap;

use bergraph::Graph;
use bergraph::graph_edges::{AdjCsr, GraphEdgeStorage};
use bergraph::graph_view::GraphView;
use bergraph::graph_visit::{Bridges, ConnectedComponents};

use super::NONE;
use super::flood::Drainage;
use crate::{CellId, WorldGraph};

/// Straightens the lake arms of `drainage` that have both an inflow and an outflow, setting
/// their elevation along each path from the inflow down to the outflow.
pub(super) fn straighten(
    graph: &WorldGraph,
    elevation: &mut [f32],
    drainage: &mut Drainage,
    is_ocean: &[bool],
) {
    let n = elevation.len();
    let lake = drainage.lake.clone();
    let lake_level = &drainage.lake_level;
    let visible = &drainage.visible;

    // Materialize a compact subgraph of only the lake cells so Bridges/ConnectedComponents run in
    // O(lake cells) instead of scanning the entire world graph.
    let in_lake = graph.topology().filtered_view(
        |v, _| lake[v.id()] != NONE,
        |e| lake[e.from.id()] == lake[e.to.id()],
    );
    let (sub_graph, lake_cells) =
        Graph::<(), AdjCsr<(), u32, u32>>::compact_csr_undirected(&in_lake)
            .expect("lake subgraph fits u32");
    if sub_graph.is_empty() {
        return;
    }
    let mut bridge = vec![false; sub_graph.edges().count()];
    for (_, _, edge_key) in Bridges.visit_edges(&sub_graph) {
        bridge[edge_key.id()] = true;
        if let Some(twin) = sub_graph.edges().twin(edge_key) {
            bridge[twin.id()] = true;
        }
    }
    let cycles = sub_graph.filtered_view(|_, _| true, |e| !bridge[e.key.id()]);
    let mut core = vec![false; n];
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); lake_level.len()];
    for component in ConnectedComponents.visit(&cycles) {
        let is_core = component.len() >= 2;
        for &v in &component {
            let global = lake_cells[v.id()].id() as u32;
            core[global as usize] = is_core;
            members[lake[global as usize] as usize].push(global);
        }
    }
    let surface = |i: usize| {
        if lake[i] == NONE {
            elevation[i]
        } else {
            lake_level[lake[i] as usize]
        }
    };

    // Paths from every inflow to its nearest outflow, all found on the lakes as they were.
    let mut paths: Vec<(u32, Vec<u32>, f32, f32)> = Vec::new();
    let mut search = Search {
        previous: vec![NONE; n],
        seen: vec![0; n],
        stamp: 0,
    };
    for (id, cells) in members.iter().enumerate() {
        let id = id as u32;
        let mut inlets = BTreeMap::new();
        let mut outlets = BTreeMap::new();
        for &c in cells.iter().filter(|&&c| !core[c as usize]) {
            let anchor =
                |anchors: &mut BTreeMap<u32, f32>, height: f32, keep: fn(f32, f32) -> f32| {
                    anchors
                        .entry(c)
                        .and_modify(|h| *h = keep(*h, height))
                        .or_insert(height);
                };
            for (_, j) in graph.neighbors(CellId(c)) {
                let j = j.0 as usize;
                if lake[j] == id {
                    if core[j] {
                        anchor(&mut inlets, lake_level[id as usize], f32::min);
                        anchor(&mut outlets, lake_level[id as usize], f32::max);
                    }
                } else if !is_ocean[j] {
                    if visible[j] && drainage.down[j] == c {
                        anchor(&mut inlets, surface(j), f32::min);
                    }
                    if visible[c as usize] && drainage.down[c as usize] == j as u32 {
                        anchor(&mut outlets, surface(j), f32::max);
                    }
                }
            }
        }
        if outlets.is_empty() {
            continue;
        }
        for (&inlet, &high) in &inlets {
            let arm = |i: usize| lake[i] == id && !core[i];
            let Some(path) = search.nearest(graph, inlet, arm, &outlets) else {
                continue;
            };
            let low = outlets[path.last().expect("paths are not empty")];
            // The interpolation must descend, or the river would climb out of the lake.
            if path.len() >= 2 && high >= low {
                paths.push((id, path, high, low));
            }
        }
    }

    let mut assigned = vec![false; n];
    for (id, path, high, low) in paths {
        let tail = *path.last().expect("paths are not empty") as usize;
        let current = drainage.down[tail];
        let receiver = if assigned[tail] || (current != NONE && lake[current as usize] != id) {
            current
        } else {
            match graph
                .neighbors(CellId(tail as u32))
                .find(|&(_, j)| lake[j.0 as usize] == id && core[j.0 as usize])
            {
                Some((_, j)) => j.0,
                None => continue,
            }
        };
        // Skip a path its receiver drains back into, which would close a cycle.
        search.stamp += 1;
        for &c in &path {
            search.seen[c as usize] = search.stamp;
        }
        let mut cursor = receiver;
        while cursor != NONE && search.seen[cursor as usize] != search.stamp {
            cursor = drainage.down[cursor as usize];
        }
        if cursor != NONE {
            continue;
        }
        let last = (path.len() - 1) as f32;
        for (k, pair) in path.windows(2).enumerate() {
            let c = pair[0] as usize;
            elevation[c] = low + (high - low) * (last - k as f32) / last;
            drainage.down[c] = pair[1];
            drainage.lake[c] = NONE;
            assigned[c] = true;
        }
        elevation[tail] = low;
        drainage.down[tail] = receiver;
        drainage.lake[tail] = NONE;
        assigned[tail] = true;
    }
}

/// Breadth-first search with buffers shared by all the searches.
struct Search {
    previous: Vec<u32>,
    seen: Vec<u32>,
    stamp: u32,
}

impl Search {
    /// Shortest path, in steps, from `start` through the cells `inside` accepts to the nearest
    /// of `goals`, both ends included.
    fn nearest(
        &mut self,
        graph: &WorldGraph,
        start: u32,
        inside: impl Fn(usize) -> bool,
        goals: &BTreeMap<u32, f32>,
    ) -> Option<Vec<u32>> {
        self.stamp += 1;
        self.seen[start as usize] = self.stamp;
        self.previous[start as usize] = NONE;
        let mut queue = vec![start];
        let mut next = 0;
        while let Some(&c) = queue.get(next) {
            next += 1;
            if goals.contains_key(&c) {
                let mut path = vec![c];
                while let Some(&p) = path.last().map(|&p| &self.previous[p as usize])
                    && p != NONE
                {
                    path.push(p);
                }
                path.reverse();
                return Some(path);
            }
            for (_, j) in graph.neighbors(CellId(c)) {
                let j = j.0 as usize;
                if self.seen[j] != self.stamp && inside(j) {
                    self.seen[j] = self.stamp;
                    self.previous[j] = c;
                    queue.push(j as u32);
                }
            }
        }
        None
    }
}
