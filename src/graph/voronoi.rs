//! Generators of the free `Voronoi*` tessellations and their Delaunay triangulations, built
//! with `delaunator`, or on flat domains from the grid the generators are stratified on.

use delaunator::Point;
use glam::{DVec2, DVec3};
use rand_core::SeedableRng;
use rand_pcg::Pcg64;

use super::{dual, flat, goldberg};
use crate::seed::unit;
use crate::{WorldgenError, par};

/// Generators of a `VoronoiSphere` and their counterclockwise Delaunay triangles, in Z-order:
/// a perturbed Fibonacci lattice of `count` points, relaxed `lloyd_iterations` times.
pub(super) fn sphere(
    count: usize,
    seed: u64,
    lloyd_iterations: u32,
) -> Result<(Vec<DVec3>, Vec<[u32; 3]>), WorldgenError> {
    let golden_angle = core::f64::consts::PI * (3.0 - libm::sqrt(5.0));
    // A fifth of the mean spacing keeps the perturbed points apart.
    let radius = 0.2 * libm::sqrt(4.0 * core::f64::consts::PI / count as f64);
    let mut rng = Pcg64::seed_from_u64(seed);
    let offsets: Vec<(f64, f64)> = (0..count)
        .map(|_| {
            // Uniform offset in the unit disc, by rejection in the square.
            loop {
                let (dx, dy) = (2.0 * unit(&mut rng) - 1.0, 2.0 * unit(&mut rng) - 1.0);
                if dx * dx + dy * dy <= 1.0 {
                    break (dx, dy);
                }
            }
        })
        .collect();
    let mut points: Vec<DVec3> = par::map(count, |k| {
        let y = 1.0 - (2 * k + 1) as f64 / count as f64;
        let r = libm::sqrt(1.0 - y * y);
        let angle = k as f64 * golden_angle;
        let p = DVec3::new(r * libm::cos(angle), y, r * libm::sin(angle));
        let (dx, dy) = offsets[k];
        let (tangent, bitangent) = dual::tangent_frame(p);
        (p + radius * (dx * tangent + dy * bitangent)).normalize()
    });
    // Lloyd steps on the points in Z-order for memory locality, point 0 kept first as the
    // projection pole; the centroids do not depend on the numbering.
    let mut order = goldberg::z_order_permutation(&points);
    let first = order.iter().position(|&i| i == 0).unwrap_or(0);
    order[..=first].rotate_right(1);
    let mut sorted: Vec<DVec3> = order.iter().map(|&i| points[i as usize]).collect();
    // Lloyd steps move the points little: flips repair the previous triangulation, which
    // gives the same triangles as a new one, and a new one is built only if they fail.
    let mut mesh: Option<Triangulation> = None;
    for step in 0..=lloyd_iterations {
        let inside = |[a, b, c, d]: [u32; 4]| {
            let [a, b, c, d] = [a, b, c, d].map(|v| sorted[v as usize]);
            (b - a).cross(c - a).dot(d - a) > 0.0
        };
        let ccw = |[a, b, c]: [u32; 3]| {
            let [a, b, c] = [a, b, c].map(|v| sorted[v as usize]);
            a.dot(b.cross(c)) > 0.0
        };
        let repaired = mesh
            .as_mut()
            .is_some_and(|m| m.flip_to_delaunay(inside, ccw));
        if !repaired {
            mesh = Some(sphere_delaunay(&sorted)?);
        }
        if step < lloyd_iterations {
            let triangles = &mesh.as_ref().expect("built above").triangles;
            dual::relax(&mut sorted, triangles);
        }
    }
    for (k, &i) in order.iter().enumerate() {
        points[i as usize] = sorted[k];
    }
    let triangles = mesh
        .expect("built above")
        .triangles
        .into_iter()
        .map(|t| t.map(|v| order[v as usize]))
        .collect();
    let (points, mut triangles) = goldberg::z_order(points, triangles);
    sort_triangles(&mut triangles);
    Ok((points, triangles))
}

/// Triangles in order of their corners, each starting at its lowest one: a canonical order,
/// and one with memory locality on points in Z-order.
fn sort_triangles(triangles: &mut [[u32; 3]]) {
    par::for_each_mut(triangles, |_, t| {
        let lowest = if t[0] <= t[1] && t[0] <= t[2] {
            0
        } else if t[1] <= t[2] {
            1
        } else {
            2
        };
        t.rotate_left(lowest);
    });
    par::sort_unstable(triangles);
}

/// No neighbor across a side.
const NONE: u32 = u32::MAX;

/// Triangles with the twin of each half-edge: half-edge `3t + k` runs from corner k to corner
/// k + 1 of triangle t.
struct Triangulation {
    triangles: Vec<[u32; 3]>,
    twin: Vec<u32>,
}

impl Triangulation {
    fn new(triangles: Vec<[u32; 3]>) -> Self {
        let vertices = triangles
            .iter()
            .flatten()
            .max()
            .map_or(0, |&v| v as usize + 1);
        // The twin is found among the half-edges leaving its end, gathered by counting sort.
        let mut offsets = vec![0u32; vertices + 1];
        for &v in triangles.iter().flatten() {
            offsets[v as usize + 1] += 1;
        }
        for k in 0..vertices {
            offsets[k + 1] += offsets[k];
        }
        let mut leaving = vec![0u32; offsets[vertices] as usize];
        let mut next = offsets.clone();
        for (h, &v) in triangles.iter().flatten().enumerate() {
            leaving[next[v as usize] as usize] = h as u32;
            next[v as usize] += 1;
        }
        let corner = |h: u32| triangles[h as usize / 3][h as usize % 3];
        let twin = par::map(3 * triangles.len(), |h| {
            let h = h as u32;
            let (from, to) = (corner(h), corner(after(h)));
            leaving[offsets[to as usize] as usize..offsets[to as usize + 1] as usize]
                .iter()
                .copied()
                .find(|&g| corner(after(g)) == from)
                .unwrap_or(NONE)
        });
        Self { triangles, twin }
    }

    /// The same triangulation with the triangles in the order of [`sort_triangles`].
    fn sorted(self) -> Self {
        let lowest = |t: [u32; 3]| {
            if t[0] <= t[1] && t[0] <= t[2] {
                0
            } else if t[1] <= t[2] {
                1
            } else {
                2
            }
        };
        let mut order: Vec<([u32; 3], u32)> = par::map(self.triangles.len(), |i| {
            let mut t = self.triangles[i];
            let k = lowest(t);
            t.rotate_left(k);
            (t, i as u32)
        });
        par::sort_unstable(&mut order);
        // Old half-edge 3t + k is new half-edge 3 position(t) + k - lowest(t).
        let mut base = vec![0u32; self.triangles.len()];
        for (new, &(_, old)) in order.iter().enumerate() {
            base[old as usize] = 3 * new as u32;
        }
        let moved = |h: u32| {
            let t = h as usize / 3;
            base[t] + (h % 3 + 3 - lowest(self.triangles[t]) as u32) % 3
        };
        let mut twin = vec![NONE; self.twin.len()];
        for (h, &o) in self.twin.iter().enumerate() {
            twin[moved(h as u32) as usize] = if o == NONE { NONE } else { moved(o) };
        }
        let triangles = order.into_iter().map(|(t, _)| t).collect();
        Self { triangles, twin }
    }

    /// Lawson flips until every side is Delaunay, where `inside([a, b, c, d])` tells if `d` is
    /// inside the circumcircle of `a b c` and `ccw` if a triangle is counterclockwise. False,
    /// with the triangulation left broken, if a triangle is or would become clockwise, or the
    /// flips do not settle.
    fn flip_to_delaunay(
        &mut self,
        inside: impl Fn([u32; 4]) -> bool + Sync,
        ccw: impl Fn([u32; 3]) -> bool + Sync,
    ) -> bool {
        let Self { triangles, twin } = self;
        const CHUNK: usize = 8192;
        let all_ccw = par::map(triangles.len().div_ceil(CHUNK), |c| {
            let start = c * CHUNK;
            let end = (start + CHUNK).min(triangles.len());
            triangles[start..end].iter().all(|&t| ccw(t))
        })
        .into_iter()
        .all(|ok| ok);
        if !all_ccw {
            return false;
        }
        let corner = |t: &[[u32; 3]], h: u32| t[h as usize / 3][h as usize % 3];
        // Filter in parallel to only the edges that currently fail the Delaunay test.
        let mut stack: Vec<u32> = par::map(twin.len().div_ceil(CHUNK), |c| {
            let start = c * CHUNK;
            let end = (start + CHUNK).min(twin.len());
            let mut bad = Vec::new();
            for h in start as u32..end as u32 {
                let o = twin[h as usize];
                if o == NONE || h >= o {
                    continue;
                }
                let (h1, h2, o2) = (after(h), after(after(h)), after(after(o)));
                let (a, b, c, d) = (
                    corner(triangles, h),
                    corner(triangles, h1),
                    corner(triangles, h2),
                    corner(triangles, o2),
                );
                if inside([a, b, c, d]) {
                    bad.push(h);
                }
            }
            bad
        })
        .into_iter()
        .flatten()
        .collect();
        let mut budget = 4 * triangles.len();
        while let Some(h) = stack.pop() {
            let o = twin[h as usize];
            if o == NONE {
                continue;
            }
            let (t, u) = (h as usize / 3, o as usize / 3);
            let (h1, h2, o1, o2) = (after(h), after(after(h)), after(o), after(after(o)));
            let (a, b, c) = (
                corner(triangles, h),
                corner(triangles, h1),
                corner(triangles, h2),
            );
            let d = corner(triangles, o2);
            if !inside([a, b, c, d]) {
                continue;
            }
            if budget == 0 || !ccw([a, d, c]) || !ccw([d, b, c]) {
                return false;
            }
            budget -= 1;
            // a b c and b a d become a d c and d b c.
            let outer = [
                twin[o1 as usize],
                twin[h2 as usize],
                twin[o2 as usize],
                twin[h1 as usize],
            ];
            triangles[t] = [a, d, c];
            triangles[u] = [d, b, c];
            let (t0, u0) = (3 * t as u32, 3 * u as u32);
            let sides = [
                (t0, outer[0]),
                (t0 + 2, outer[1]),
                (u0, outer[2]),
                (u0 + 1, outer[3]),
            ];
            for (side, across) in sides {
                twin[side as usize] = across;
                if across != NONE {
                    twin[across as usize] = side;
                }
                stack.push(side);
            }
            twin[t0 as usize + 1] = u0 + 2;
            twin[u0 as usize + 2] = t0 + 1;
        }
        true
    }
}

/// Next half-edge of the same triangle.
fn after(h: u32) -> u32 {
    h - h % 3 + (h + 1) % 3
}

/// Counterclockwise Delaunay triangulation of points on the unit sphere: the planar
/// triangulation of their stereographic projection from point 0, closed by a fan from point 0
/// to its hull, with the twins of delaunator's half-edges.
fn sphere_delaunay(points: &[DVec3]) -> Result<Triangulation, WorldgenError> {
    let pole = points[0];
    // Seen from outside, the frame of the antipode keeps the triangles counterclockwise.
    let (tangent, bitangent) = dual::tangent_frame(-pole);
    let projected: Vec<Point> = points[1..]
        .iter()
        .map(|p| {
            let scale = 1.0 / (1.0 - p.dot(pole));
            Point {
                x: p.dot(tangent) * scale,
                y: p.dot(bitangent) * scale,
            }
        })
        .collect();
    let planar = delaunator::triangulate(&projected);
    let id = |i: usize| (i + 1) as u32;
    // delaunator's triangles and hull run clockwise with the y axis up.
    let mut triangles: Vec<[u32; 3]> = planar
        .triangles
        .as_chunks::<3>()
        .0
        .iter()
        .map(|&[a, b, c]| [id(a), id(c), id(b)])
        .collect();
    let hull = &planar.hull;
    let inner = triangles.len();
    triangles.extend((0..hull.len()).map(|k| [id(hull[k]), id(hull[(k + 1) % hull.len()]), 0]));
    // A closed triangulation has 2n - 4 triangles: none is missing nor repeated.
    if triangles.len() + 4 != 2 * points.len() {
        return Err(WorldgenError::DegenerateMesh(
            "the generators have no spherical triangulation",
        ));
    }
    // Side j of a delaunator triangle is side 2 - j of the reversed one.
    let ours = |e: usize| (e - e % 3 + 2 - e % 3) as u32;
    let mut twin = vec![NONE; 3 * triangles.len()];
    let mut hull_side = vec![NONE; points.len()];
    for (e, &o) in planar.halfedges.iter().enumerate() {
        if o == delaunator::EMPTY {
            hull_side[planar.triangles[e]] = ours(e);
        } else {
            twin[ours(e) as usize] = ours(o);
        }
    }
    let m = hull.len();
    for k in 0..m {
        let fan = 3 * (inner + k);
        // The fan side hull[k] -> hull[k + 1] faces the delaunator hull side leaving hull[k].
        let side = hull_side[hull[k]];
        twin[fan] = side;
        twin[side as usize] = fan as u32;
        twin[fan + 1] = (3 * (inner + (k + 1) % m) + 2) as u32;
        twin[fan + 2] = (3 * (inner + (k + m - 1) % m) + 1) as u32;
    }
    Ok(Triangulation { triangles, twin })
}

/// Fewest border spacings across each side of a flat domain.
const SPAN: f64 = 5.0;

/// Generators of a flat `Voronoi*` tessellation of `[-half.x, half.x] x [-half.y, half.y]`,
/// periodic on the axes with a non-zero `period`, and their Voronoi dual: about `count` points
/// stratified on a grid plus evenly spaced points on the open borders, relaxed
/// `lloyd_iterations` times.
pub(super) fn flat(
    half: DVec2,
    period: DVec2,
    count: usize,
    seed: u64,
    lloyd_iterations: u32,
) -> Result<flat::Flat, WorldgenError> {
    let radius = 0.75 * libm::sqrt(4.0 * half.x * half.y / count as f64);
    if 2.0 * half.min_element() < SPAN * radius {
        return Err(WorldgenError::InvalidParameter {
            name: "max_cells",
            reason: "too few cells for the domain and its ratio",
        });
    }
    let (mut points, boundary, cells) = stratified(half, period, radius, count, seed);
    // As on the sphere, flips repair the triangulation after each Lloyd step; the triangles
    // are put in the same canonical order as a new triangulation.
    let mut mesh: Option<Triangulation> = None;
    for step in 0..=lloyd_iterations {
        let offset =
            |from: u32, to: u32| flat::wrap(points[to as usize] - points[from as usize], period);
        let inside = |[a, b, c, d]: [u32; 4]| {
            let (b, c, d) = (offset(a, b), offset(a, c), offset(a, d));
            let lift = |p: DVec2| p.length_squared();
            b.perp_dot(c) * lift(d) - b.perp_dot(d) * lift(c) + c.perp_dot(d) * lift(b) < 0.0
        };
        let ccw = |[a, b, c]: [u32; 3]| offset(a, b).perp_dot(offset(a, c)) > 0.0;
        if mesh.is_none() {
            // The grid triangulation flipped to Delaunay, in the canonical order of a new one.
            let border = boundary.iter().filter(|&&b| b).count();
            mesh = grid_triangles(&points, border, cells, half, period, inside)
                .map(Triangulation::new)
                .filter(|m| m.triangles.len() == euler(points.len(), border, period))
                .and_then(|mut m| m.flip_to_delaunay(inside, ccw).then(|| m.sorted()));
        } else if !mesh
            .as_mut()
            .is_some_and(|m| m.flip_to_delaunay(inside, ccw))
        {
            mesh = None;
        }
        if mesh.is_none() {
            let triangles = flat_delaunay(&points, &boundary, half, period, 4.0 * radius)?;
            mesh = Some(Triangulation::new(triangles));
        }
        if step < lloyd_iterations {
            let triangles = &mesh.as_ref().expect("built above").triangles;
            let relaxed = flat::relax(&points, &boundary, triangles, period);
            points = shorten_inverting_moves(&points, relaxed, triangles, period);
        }
    }
    let mut triangles = mesh.expect("built above").triangles;
    sort_triangles(&mut triangles);
    flat::dual(points, boundary, &triangles, period)
}

/// `relaxed` with the corners of the triangles it would turn clockwise moved half as far from
/// `points`, repeatedly: a first Lloyd step from scattered points turns a few triangles over,
/// which Lawson flips cannot repair, and triangulating again costs as much as the first time.
fn shorten_inverting_moves(
    points: &[DVec2],
    mut relaxed: Vec<DVec2>,
    triangles: &[[u32; 3]],
    period: DVec2,
) -> Vec<DVec2> {
    for _ in 0..8 {
        let offset =
            |from: u32, to: u32| flat::wrap(relaxed[to as usize] - relaxed[from as usize], period);
        let mut inverted: Vec<u32> = triangles
            .iter()
            .filter(|&&[a, b, c]| offset(a, b).perp_dot(offset(a, c)) <= 0.0)
            .flatten()
            .copied()
            .collect();
        if inverted.is_empty() {
            break;
        }
        inverted.sort_unstable();
        inverted.dedup();
        for v in inverted {
            let (from, to) = (points[v as usize], relaxed[v as usize]);
            relaxed[v as usize] = flat::wrap(from + 0.5 * flat::wrap(to - from, period), period);
        }
    }
    relaxed
}

/// About `count` points, one uniform in each cell of a grid over the domain, and points on the
/// open borders, at most `radius` apart; true for the border points; the grid size.
fn stratified(
    half: DVec2,
    period: DVec2,
    radius: f64,
    count: usize,
    seed: u64,
) -> (Vec<DVec2>, Vec<bool>, [usize; 2]) {
    let open = DVec2::new(f64::from(period.x == 0.0), f64::from(period.y == 0.0));
    // Evenly spaced values along an axis, ends included only on an open axis.
    let spaced = |half: f64, open: bool| {
        let segments = libm::ceil(2.0 * half / radius).max(1.0) as usize;
        let step = 2.0 * half / segments as f64;
        (0..segments + usize::from(open)).map(move |k| -half + k as f64 * step)
    };
    let mut points = Vec::new();
    if open.y > 0.0 {
        for x in spaced(half.x, open.x > 0.0) {
            points.extend([DVec2::new(x, -half.y), DVec2::new(x, half.y)]);
        }
    }
    if open.x > 0.0 {
        for y in spaced(half.y, open.y > 0.0).filter(|y| y.abs() < half.y) {
            points.extend([DVec2::new(-half.x, y), DVec2::new(half.x, y)]);
        }
    }
    let border = points.len();

    // Inner points keep the height of an equilateral triangle from the open borders.
    let inner = half - open * radius * libm::sqrt(0.75);
    let side = libm::sqrt(4.0 * inner.x * inner.y / count.saturating_sub(border).max(1) as f64);
    let cells = (2.0 * inner / side).floor().max(DVec2::ONE);
    let size = 2.0 * inner / cells;
    let mut rng = Pcg64::seed_from_u64(seed);
    for y in 0..cells.y as u32 {
        for x in 0..cells.x as u32 {
            // Points kept in the middle 60% of their cell: one Lloyd step then evens them out.
            let j = |u: f64| 0.5 + 0.6 * (u - 0.5);
            let cell = DVec2::new(
                f64::from(x) + j(unit(&mut rng)),
                f64::from(y) + j(unit(&mut rng)),
            );
            points.push(-inner + cell * size);
        }
    }
    let boundary = (0..points.len()).map(|i| i < border).collect();
    (points, boundary, [cells.x as usize, cells.y as usize])
}

/// Triangles of a flat domain: each quad of neighboring grid points split along its Delaunay
/// diagonal, and the strips between the grid and the open borders zipped by their position
/// along the border. `None` on a grid too small for its quads to be told apart.
fn grid_triangles(
    points: &[DVec2],
    border: usize,
    [columns, rows]: [usize; 2],
    half: DVec2,
    period: DVec2,
    inside: impl Fn([u32; 4]) -> bool,
) -> Option<Vec<[u32; 3]>> {
    if columns < 3 || rows < 3 {
        return None;
    }
    let open = (period.x == 0.0, period.y == 0.0);
    let id = |x: usize, y: usize| (border + (y % rows) * columns + x % columns) as u32;
    let mut triangles = Vec::with_capacity(2 * points.len());
    for y in 0..rows - usize::from(open.1) {
        for x in 0..columns - usize::from(open.0) {
            let [a, b, c, d] = [id(x, y), id(x + 1, y), id(x + 1, y + 1), id(x, y + 1)];
            if inside([a, b, c, d]) {
                triangles.extend([[a, b, d], [b, c, d]]);
            } else {
                triangles.extend([[a, b, c], [a, c, d]]);
            }
        }
    }
    let (w, h) = (2.0 * half.x, 2.0 * half.y);
    match open {
        (false, false) => {}
        (false, true) => {
            // Bottom strip with the border along increasing x, top strip along decreasing x.
            for (row, sign) in [(0, 1.0), (rows - 1, -1.0)] {
                let along = |p: DVec2| (sign * p.x + half.x).rem_euclid(w);
                let outer = (0..border as u32)
                    .filter(|&i| sign * points[i as usize].y < 0.0)
                    .map(|i| (along(points[i as usize]), i))
                    .collect();
                let inner = (0..columns)
                    .map(|x| id(x, row))
                    .map(|i| (along(points[i as usize]), i))
                    .collect();
                zip(outer, inner, w, &mut triangles);
            }
        }
        (true, true) => {
            // Counterclockwise around the border from its lower left corner.
            let along = |p: DVec2| {
                if p.y == -half.y {
                    p.x + half.x
                } else if p.x == half.x {
                    w + p.y + half.y
                } else if p.y == half.y {
                    w + h + half.x - p.x
                } else {
                    2.0 * w + h + half.y - p.y
                }
            };
            let outer = (0..border as u32)
                .map(|i| (along(points[i as usize]), i))
                .collect();
            let (right, top) = (columns - 1, rows - 1);
            let side = |x: usize, y: usize, t: f64| (t, id(x, y));
            let inner = [side(0, 0, 0.0)]
                .into_iter()
                .chain((1..right).map(|x| (points[id(x, 0) as usize].x + half.x, id(x, 0))))
                .chain([side(right, 0, w)])
                .chain(
                    (1..top).map(|y| (w + points[id(right, y) as usize].y + half.y, id(right, y))),
                )
                .chain([side(right, top, w + h)])
                .chain(
                    (1..right)
                        .rev()
                        .map(|x| (w + h + half.x - points[id(x, top) as usize].x, id(x, top))),
                )
                .chain([side(0, top, 2.0 * w + h)])
                .chain(
                    (1..top)
                        .rev()
                        .map(|y| (2.0 * w + h + half.y - points[id(0, y) as usize].y, id(0, y))),
                )
                .collect();
            zip(outer, inner, 2.0 * (w + h), &mut triangles);
        }
        (true, false) => return None,
    }
    Some(triangles)
}

/// Counterclockwise triangles of the strip between two closed chains `(position, point)`, the
/// outer one with the strip on its left and the inner one with it on its right, positions
/// in `[0, length)` along both chains.
fn zip(
    mut outer: Vec<(f64, u32)>,
    mut inner: Vec<(f64, u32)>,
    length: f64,
    triangles: &mut Vec<[u32; 3]>,
) {
    outer.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    inner.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let (m, k) = (outer.len(), inner.len());
    let at = |chain: &[(f64, u32)], i: usize| {
        let n = chain.len();
        chain[i % n].0 + if i >= n { length } else { 0.0 }
    };
    let (mut a, mut b) = (0, 0);
    while a < m || b < k {
        if b == k || (a < m && at(&outer, a + 1) <= at(&inner, b + 1)) {
            triangles.push([outer[a].1, outer[(a + 1) % m].1, inner[b % k].1]);
            a += 1;
        } else {
            triangles.push([outer[a % m].1, inner[(b + 1) % k].1, inner[b].1]);
            b += 1;
        }
    }
}

/// Triangles of a flat domain by Euler: 2n on the torus, minus one per border point, minus 2
/// more on the plane.
fn euler(n: usize, border: usize, period: DVec2) -> usize {
    2 * n - border - if period == DVec2::ZERO { 2 } else { 0 }
}

/// Counterclockwise Delaunay triangles of flat points in `[-half.x, half.x] x [-half.y, half.y]`,
/// periodic on the axes with a non-zero `period`: the points within `margin` of the domain are
/// replicated on the neighboring periods, and only the triangles touching the original copy
/// are kept, once each.
fn flat_delaunay(
    points: &[DVec2],
    boundary: &[bool],
    half: DVec2,
    period: DVec2,
    margin: f64,
) -> Result<Vec<[u32; 3]>, WorldgenError> {
    let n = points.len();
    let copies = |period: f64| if period > 0.0 { 3 } else { 1 };
    let mut replicated: Vec<Point> = points.iter().map(|p| Point { x: p.x, y: p.y }).collect();
    let mut origin: Vec<u32> = (0..n as u32).collect();
    let window = half + margin;
    for &dy in &[0.0, -1.0, 1.0][..copies(period.y)] {
        for &dx in &[0.0, -1.0, 1.0][..copies(period.x)] {
            if dx == 0.0 && dy == 0.0 {
                continue;
            }
            let shift = DVec2::new(dx, dy) * period;
            for (i, &p) in points.iter().enumerate() {
                let q = p + shift;
                if q.x.abs() <= window.x && q.y.abs() <= window.y {
                    replicated.push(Point { x: q.x, y: q.y });
                    origin.push(i as u32);
                }
            }
        }
    }
    let planar = delaunator::triangulate(&replicated);
    let mut triangles: Vec<[u32; 3]> = planar
        .triangles
        .as_chunks::<3>()
        .0
        .iter()
        .filter(|t| t.iter().any(|&v| v < n))
        // delaunator's triangles run clockwise with the y axis up.
        .map(|&[a, b, c]| {
            let t = [origin[a], origin[c], origin[b]];
            let first = (0..3).min_by_key(|&k| t[k]).unwrap_or(0);
            [t[first], t[(first + 1) % 3], t[(first + 2) % 3]]
        })
        .collect();
    par::sort_unstable(&mut triangles);
    triangles.dedup();
    let border = boundary.iter().filter(|&&b| b).count();
    if triangles.len() != euler(n, border, period)
        || triangles
            .iter()
            .any(|t| t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
    {
        return Err(WorldgenError::DegenerateMesh(
            "the generators have no triangulation of the domain",
        ));
    }
    Ok(triangles)
}
