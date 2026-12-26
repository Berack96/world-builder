//! Coarser graph of the same tessellation and latitudes the climate is solved on, with the
//! moves of cell values between it and the graph of the world.

use core::ops::{Add, Mul};

use glam::Vec3;

use crate::{CellId, Tessellation, WorldGraph, WorldgenError, par};

/// Fine cells located per run of the nearest-cell walk, each run starting from coarse cell 0.
const CHUNK: usize = 4096;

/// Radius of the interpolation, as a multiple of the longest edge of the nearest coarse cell.
const REACH: f32 = 1.25;

pub(crate) struct Coarse {
    pub(super) graph: WorldGraph,
    /// Nearest coarse cell of each fine cell.
    nearest: Vec<u32>,
    /// Squared reach of the interpolation around each coarse cell.
    reach2: Vec<f32>,
    /// Period of a flat domain on its `x` and `y` axes, zero on an open axis.
    period: Vec3,
}

impl Coarse {
    /// Graph of the tessellation and latitudes of `fine` with `cells` cells, and the nearest
    /// coarse cell of each fine cell.
    pub(super) fn new(fine: &WorldGraph, cells: usize) -> Result<Self, WorldgenError> {
        let mut tessellation = fine.tessellation();
        tessellation.set_max_cells(cells);
        let period = match tessellation {
            Tessellation::TorusHex { aspect_ratio, .. }
            | Tessellation::VoronoiTorus { aspect_ratio, .. } => {
                Vec3::new(2.0 * aspect_ratio, 2.0, 0.0)
            }
            Tessellation::WrapHex { aspect_ratio, .. }
            | Tessellation::VoronoiWrap { aspect_ratio, .. } => {
                Vec3::new(2.0 * aspect_ratio, 0.0, 0.0)
            }
            _ => Vec3::ZERO,
        };
        let graph = WorldGraph::new_with_latitudes(tessellation, fine.latitudes(), 0, None)?;
        let mut coarse = Self {
            graph,
            nearest: Vec::new(),
            reach2: Vec::new(),
            period,
        };
        let positions = fine.cell_position();
        let runs = par::map(positions.len().div_ceil(CHUNK), |k| {
            let mut c = 0;
            positions[k * CHUNK..((k + 1) * CHUNK).min(positions.len())]
                .iter()
                .map(|&p| {
                    c = coarse.walk(p, c);
                    c
                })
                .collect::<Vec<u32>>()
        });
        coarse.nearest = runs.concat();
        coarse.reach2 = par::map(coarse.graph.cell_count() as usize, |c| {
            let longest = coarse
                .graph
                .neighbors(CellId(c as u32))
                .map(|(edge, _)| coarse.graph.edge_distance()[edge.id()])
                .fold(0.0f32, f32::max);
            (REACH * longest).powi(2)
        });
        Ok(coarse)
    }

    /// Squared distance between two points of the surface, across the seams of a periodic domain.
    #[inline]
    fn distance2(&self, p: Vec3, q: Vec3) -> f32 {
        let mut d = p - q;
        if self.period != Vec3::ZERO {
            if self.period.x > 0.0 && d.x.abs() > 0.5 * self.period.x {
                d.x -= self.period.x * d.x.signum();
            }
            if self.period.y > 0.0 && d.y.abs() > 0.5 * self.period.y {
                d.y -= self.period.y * d.y.signum();
            }
        }
        d.length_squared()
    }

    /// Coarse cell nearest to `p`, walking from `c` towards closer neighbors (ties to the lower
    /// id): on a Delaunay graph the walk only stops at the nearest cell.
    fn walk(&self, p: Vec3, mut c: u32) -> u32 {
        let positions = self.graph.cell_position();
        loop {
            let mut best = (self.distance2(p, positions[c as usize]), c);
            for (_, j) in self.graph.neighbors(CellId(c)) {
                let d = self.distance2(p, positions[j.0 as usize]);
                if d < best.0 || (d == best.0 && j.0 < best.1) {
                    best = (d, j.0);
                }
            }
            if best.1 == c {
                return c;
            }
            c = best.1;
        }
    }

    /// Area-weighted mean of the fine `values` over each coarse cell; a coarse cell no fine
    /// cell is nearest to takes the mean of its neighbors.
    pub(super) fn restrict<T>(&self, fine: &WorldGraph, values: &[T]) -> Vec<T>
    where
        T: Copy + Default + Add<Output = T> + Mul<f32, Output = T>,
    {
        let n = self.graph.cell_count() as usize;
        let (mut sum, mut weight) = (vec![T::default(); n], vec![0.0f32; n]);
        for (i, &c) in self.nearest.iter().enumerate() {
            sum[c as usize] = sum[c as usize] + values[i] * fine.cell_area()[i];
            weight[c as usize] += fine.cell_area()[i];
        }
        (0..n)
            .map(|c| {
                if weight[c] > 0.0 {
                    return sum[c] * (1.0 / weight[c]);
                }
                let (mut s, mut w) = (T::default(), 0.0);
                for (_, j) in self.graph.neighbors(CellId(c as u32)) {
                    let j = j.0 as usize;
                    if weight[j] > 0.0 {
                        s = s + sum[j] * (1.0 / weight[j]);
                        w += 1.0;
                    }
                }
                if w > 0.0 { s * (1.0 / w) } else { s }
            })
            .collect()
    }

    /// Whether at least half of the area of each coarse cell is in `mask`.
    pub(super) fn restrict_mask(&self, fine: &WorldGraph, mask: &[bool]) -> Vec<bool> {
        let n = self.graph.cell_count() as usize;
        let (mut sum, mut weight) = (vec![0.0f32; n], vec![0.0f32; n]);
        let areas = fine.cell_area();
        for (i, &c) in self.nearest.iter().enumerate() {
            let a = areas[i];
            if mask[i] {
                sum[c as usize] += a;
            }
            weight[c as usize] += a;
        }
        (0..n)
            .map(|c| {
                let share = if weight[c] > 0.0 {
                    sum[c] * (1.0 / weight[c])
                } else {
                    let (mut s, mut w) = (0.0f32, 0.0f32);
                    for (_, j) in self.graph.neighbors(CellId(c as u32)) {
                        let j = j.0 as usize;
                        if weight[j] > 0.0 {
                            s += sum[j] * (1.0 / weight[j]);
                            w += 1.0;
                        }
                    }
                    if w > 0.0 { s * (1.0 / w) } else { s }
                };
                share >= 0.5
            })
            .collect()
    }

    /// Weights that carry coarse values to each fine cell: a weighted mean over the nearest
    /// coarse cell and its neighbors, by `(1 - d²/r²)²` within the reach `r`. With `kinds`,
    /// the coarse and fine kind of each cell (e.g. ocean), only cells of the fine cell's kind
    /// count, if any is in reach.
    pub(super) fn weights(&self, fine: &WorldGraph, kinds: Option<(&[bool], &[bool])>) -> Weights {
        let positions = self.graph.cell_position();
        let runs = par::map(self.nearest.len().div_ceil(CHUNK), |k| {
            let cells = k * CHUNK..((k + 1) * CHUNK).min(self.nearest.len());
            let (mut entries, mut counts) = (
                Vec::with_capacity(cells.len() * 4),
                Vec::with_capacity(cells.len()),
            );
            for i in cells {
                let p = fine.cell_position()[i];
                let c = self.nearest[i];
                let r2 = self.reach2[c as usize];
                let start = entries.len();
                let around = self.graph.neighbors(CellId(c)).map(|(_, j)| j.0);
                for j in core::iter::once(c).chain(around) {
                    let x = (1.0 - self.distance2(p, positions[j as usize]) / r2).max(0.0);
                    if x > 0.0 {
                        entries.push((j, x * x));
                    }
                }
                let same =
                    |j: u32| kinds.is_none_or(|(coarse, fine)| coarse[j as usize] == fine[i]);
                if entries[start..].iter().any(|&(j, _)| same(j)) {
                    let mut kept = start;
                    for e in start..entries.len() {
                        if same(entries[e].0) {
                            entries[kept] = entries[e];
                            kept += 1;
                        }
                    }
                    entries.truncate(kept);
                }
                if entries.len() == start {
                    entries.push((c, 1.0));
                }
                let total: f32 = entries[start..].iter().map(|e| e.1).sum();
                for e in &mut entries[start..] {
                    e.1 /= total;
                }
                counts.push((entries.len() - start) as u32);
            }
            (entries, counts)
        });
        let mut offsets = Vec::with_capacity(self.nearest.len() + 1);
        offsets.push(0);
        let total_entries: usize = runs.iter().map(|(run, _)| run.len()).sum();
        let mut entries = Vec::with_capacity(total_entries);
        for (run, counts) in runs {
            entries.extend(run);
            for count in counts {
                offsets.push(offsets[offsets.len() - 1] + count);
            }
        }
        Weights { offsets, entries }
    }
}

/// Coarse cells and their weights for each fine cell, from [`Coarse::weights`].
pub(crate) struct Weights {
    offsets: Vec<u32>,
    entries: Vec<(u32, f32)>,
}

impl Weights {
    /// Coarse `values` carried to each fine cell.
    pub(super) fn apply<T>(&self, values: &[T]) -> Vec<T>
    where
        T: Copy + Default + Add<Output = T> + Mul<f32, Output = T> + Send + Sync,
    {
        par::map(self.offsets.len() - 1, |i| {
            self.entries[self.offsets[i] as usize..self.offsets[i + 1] as usize]
                .iter()
                .fold(T::default(), |sum, &(j, w)| sum + values[j as usize] * w)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DEFAULT_JITTER;

    #[test]
    fn walks_reach_the_nearest_cell_and_weights_keep_constants() {
        for tessellation in [
            Tessellation::GoldbergSphere {
                max_cells: 10_000,
                jitter: DEFAULT_JITTER,
            },
            Tessellation::VoronoiTorus {
                max_cells: 10_000,
                aspect_ratio: 2.0,
            },
            Tessellation::VoronoiPlane {
                max_cells: 10_000,
                aspect_ratio: 2.0,
            },
            Tessellation::VoronoiWrap {
                max_cells: 10_000,
                aspect_ratio: 2.0,
            },
        ] {
            let fine = WorldGraph::new(tessellation, 1, None).unwrap();
            let coarse = Coarse::new(&fine, 1000).unwrap();
            let sites = coarse.graph.cell_position();
            for (i, &c) in coarse.nearest.iter().enumerate() {
                let p = fine.cell_position()[i];
                let closest = sites
                    .iter()
                    .map(|&q| coarse.distance2(p, q))
                    .fold(f32::INFINITY, f32::min);
                assert_eq!(coarse.distance2(p, sites[c as usize]), closest);
            }
            for (c, &p) in sites.iter().enumerate() {
                for (edge, j) in coarse.graph.neighbors(CellId(c as u32)) {
                    let d = coarse.distance2(p, sites[j.0 as usize]).sqrt();
                    assert!(d <= 1.001 * coarse.graph.edge_distance()[edge.id()]);
                }
            }
            let ones = vec![1.0f32; sites.len()];
            for value in coarse.weights(&fine, None).apply(&ones) {
                assert!((value - 1.0).abs() < 1e-5);
            }
        }
    }
}
