//! Flat grids in parametric coordinates `(u, v)`, open or periodic on each axis: hexagonal and
//! square lattices, jitter, Lloyd relaxation, Voronoi dual with bounded border cells and Z-order.

use glam::{DVec2, DVec3};
use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;

use super::dual;
use crate::{WorldgenError, par};

/// Cells, polygons and edges of a flat grid.
pub(super) struct Flat {
    /// Period of the `u` and `v` axes, 0 on an open axis.
    pub period: DVec2,
    pub points: Vec<DVec2>,
    pub boundary: Vec<bool>,
    /// Polygon corners, wrapped into the domain on periodic axes.
    pub corners: Vec<DVec2>,
    /// Corners of each cell polygon, counterclockwise.
    pub polygons: Vec<Vec<u32>>,
    /// Undirected edges `[a, b, x, y]`: cells `a` and `b`, corners `x` and `y` of their shared side.
    pub edges: Vec<[u32; 4]>,
}

/// Distance in `v` within which a torus cell lies on a pole row.
const POLE_ROW: f64 = 1e-9;

/// Surface the parametric coordinates are embedded in.
#[derive(Clone, Copy)]
pub(super) enum Surface {
    /// Plane `z = 0` with `(x, y) = (u, v)`.
    Plane,
    /// Flat torus `(u, v, 0)` with `v` in [-1, 1].
    Torus,
    /// Cylinder of radius 1, `(cos u, v, sin u)`, with its borders at `v = ±y_max`.
    Ring { y_max: f64 },
}

impl Surface {
    /// Embedded position of `p`.
    pub fn position(self, p: DVec2) -> DVec3 {
        match self {
            Self::Plane | Self::Torus => p.extend(0.0),
            Self::Ring { .. } => DVec3::new(libm::cos(p.x), p.y, libm::sin(p.x)),
        }
    }

    /// Unit vectors of increasing `u` and `v` at `p`.
    pub fn axes(self, p: DVec2) -> (DVec3, DVec3) {
        match self {
            Self::Plane | Self::Torus => (DVec3::X, DVec3::Y),
            Self::Ring { .. } => (DVec3::new(-libm::sin(p.x), 0.0, libm::cos(p.x)), DVec3::Y),
        }
    }

    /// East and north unit vectors at `p`.
    pub fn basis(self, p: DVec2) -> (DVec3, DVec3) {
        let (u, v) = self.axes(p);
        match self {
            // North points towards increasing latitude, so it flips where v is in (0, 1); the
            // pole rows, within rounding of v = 0 and v = ±1, keep the unflipped fallback.
            Self::Torus if p.y > POLE_ROW && p.y < 1.0 - POLE_ROW => (-u, -v),
            _ => (u, v),
        }
    }

    /// Latitude of `p` in [-1, 1].
    pub fn latitude(self, p: DVec2) -> f64 {
        match self {
            Self::Plane => p.y,
            Self::Torus => libm::cos(core::f64::consts::PI * p.y),
            Self::Ring { y_max } => p.y / y_max,
        }
        .clamp(-1.0, 1.0)
    }
}

/// Minimum image of `d` on the periodic axes; applied to a point, wraps it into the domain.
pub(super) fn wrap(d: DVec2, period: DVec2) -> DVec2 {
    let axis = |d: f64, period: f64| {
        if period > 0.0 {
            let periods = d / period;
            // Same as rounding to 0 below half a period (`+ 0.0` turns -0.0 into 0.0 as well).
            if periods.abs() < 0.5 {
                d + 0.0
            } else {
                d - period * periods.round()
            }
        } else {
            d
        }
    };
    DVec2::new(axis(d.x, period.x), axis(d.y, period.y))
}

/// Columns and rows of a grid of at most `max_cells` cells with `columns / rows` close to
/// `ratio`, both multiples of `step` and at least `min`.
pub(super) fn grid_size(
    max_cells: usize,
    ratio: f64,
    step: usize,
    min: (usize, usize),
) -> Result<(usize, usize), WorldgenError> {
    let rows = ((max_cells as f64 / ratio).sqrt() as usize / step * step).max(min.1);
    let columns = ((ratio * rows as f64).round() as usize).min(max_cells / rows) / step * step;
    if columns < min.0 {
        return Err(WorldgenError::InvalidParameter {
            name: "max_cells",
            reason: "too few cells for the grid and its ratio",
        });
    }
    // Six half-edges per cell must fit the u32 edge ids.
    if (columns * rows) as u128 * 6 > u128::from(u32::MAX) {
        return Err(WorldgenError::InvalidParameter {
            name: "max_cells",
            reason: "too many cells for u32 edge ids",
        });
    }
    Ok((columns, rows))
}

/// Hexagonal grid of `columns x rows` cells `step` apart, odd rows shifted by half a column,
/// centered on the origin; the first and last columns and rows of an open axis are its border.
/// Border cells are not jittered nor relaxed, so straight borders stay straight.
pub(super) fn hex(
    columns: usize,
    rows: usize,
    step: DVec2,
    period: DVec2,
    jitter: f64,
    seed: u64,
    lloyd_iterations: u32,
) -> Result<Flat, WorldgenError> {
    let origin = -0.5
        * DVec2::new(
            if period.x > 0.0 {
                period.x
            } else {
                (columns as f64 - 0.5) * step.x
            },
            if period.y > 0.0 {
                period.y
            } else {
                (rows - 1) as f64 * step.y
            },
        );
    let mut points = Vec::with_capacity(columns * rows);
    let mut boundary = Vec::with_capacity(columns * rows);
    for r in 0..rows {
        for c in 0..columns {
            let shift = (r % 2) as f64 * 0.5;
            let p = origin + DVec2::new(c as f64 + shift, r as f64) * step;
            points.push(wrap(p, period));
            boundary.push(
                (period.x == 0.0 && (c == 0 || c == columns - 1))
                    || (period.y == 0.0 && (r == 0 || r == rows - 1)),
            );
        }
    }

    let id = |c: usize, r: usize| ((r % rows) * columns + c % columns) as u32;
    let mut triangles = Vec::with_capacity(2 * columns * rows);
    for r in 0..rows - usize::from(period.y == 0.0) {
        for c in 0..columns - usize::from(period.x == 0.0) {
            if r % 2 == 0 {
                triangles.push([id(c, r), id(c + 1, r), id(c, r + 1)]);
                triangles.push([id(c + 1, r), id(c + 1, r + 1), id(c, r + 1)]);
            } else {
                triangles.push([id(c, r), id(c + 1, r), id(c + 1, r + 1)]);
                triangles.push([id(c, r), id(c + 1, r + 1), id(c, r + 1)]);
            }
        }
    }

    if jitter > 0.0 {
        jitter_points(&mut points, &boundary, &triangles, period, jitter, seed);
    }
    for _ in 0..lloyd_iterations {
        points = relax(&points, &boundary, &triangles, period);
    }
    dual(points, boundary, &triangles, period)
}

/// One Lloyd iteration: each non-border point moved to the centroid of its polygon. Only
/// border points have border corners in [`dual`], so the others need just their triangles.
pub(super) fn relax(
    points: &[DVec2],
    boundary: &[bool],
    triangles: &[[u32; 3]],
    period: DVec2,
) -> Vec<DVec2> {
    let corners = circumcenters(points, triangles, period);
    // Triangles around each point, gathered by counting sort.
    let mut offsets = vec![0u32; points.len() + 1];
    for triangle in triangles {
        for &v in triangle {
            offsets[v as usize + 1] += 1;
        }
    }
    for k in 0..points.len() {
        offsets[k + 1] += offsets[k];
    }
    let mut fans = vec![0u32; offsets[points.len()] as usize];
    let mut next = offsets.clone();
    for (t, triangle) in triangles.iter().enumerate() {
        for &v in triangle {
            fans[next[v as usize] as usize] = t as u32;
            next[v as usize] += 1;
        }
    }
    par::map(points.len(), |i| {
        if boundary[i] {
            return points[i];
        }
        let mut polygon = fans[offsets[i] as usize..offsets[i + 1] as usize].to_vec();
        sort_around(points[i], &mut polygon, &corners, period);
        wrap(centroid(points[i], &polygon, &corners, period).1, period)
    })
}

/// Circumcenter of each counterclockwise triangle.
fn circumcenters(points: &[DVec2], triangles: &[[u32; 3]], period: DVec2) -> Vec<DVec2> {
    let local = |from: DVec2, to: DVec2| from + wrap(to - from, period);
    par::map(triangles.len(), |t| {
        let t = triangles[t];
        let a = points[t[0] as usize];
        let b = local(a, points[t[1] as usize]) - a;
        let c = local(a, points[t[2] as usize]) - a;
        let (b2, c2) = (b.length_squared(), c.length_squared());
        let center = DVec2::new(c.y * b2 - b.y * c2, b.x * c2 - c.x * b2) / (2.0 * b.perp_dot(c));
        wrap(a + center, period)
    })
}

/// Sorts the corners of the polygon of point `p` counterclockwise, by angle and then by id.
fn sort_around(p: DVec2, polygon: &mut Vec<u32>, corners: &[DVec2], period: DVec2) {
    let angle = |c: u32| {
        let d = wrap(corners[c as usize] - p, period);
        dual::pseudo_angle(d.y, d.x)
    };
    // Each angle computed once, not at every comparison.
    let mut keyed: Vec<(f64, u32)> = polygon.iter().map(|&c| (angle(c), c)).collect();
    keyed.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    polygon.clear();
    polygon.extend(keyed.iter().map(|&(_, c)| c));
}

/// Grid of `columns x rows` rectangles covering `[-a, a] x [-1, 1]`, 4-connected.
pub(super) fn square(columns: usize, rows: usize, a: f64) -> Flat {
    let step = DVec2::new(2.0 * a / columns as f64, 2.0 / rows as f64);
    let origin = DVec2::new(-a, -1.0);
    let node = |c: usize, r: usize| (r * (columns + 1) + c) as u32;
    let corners = (0..=rows)
        .flat_map(|r| (0..=columns).map(move |c| origin + DVec2::new(c as f64, r as f64) * step))
        .collect();
    let mut points = Vec::with_capacity(columns * rows);
    let mut boundary = Vec::with_capacity(columns * rows);
    let mut polygons = Vec::with_capacity(columns * rows);
    let mut edges = Vec::with_capacity(2 * columns * rows);
    for r in 0..rows {
        for c in 0..columns {
            let i = (r * columns + c) as u32;
            points.push(origin + (DVec2::new(c as f64, r as f64) + 0.5) * step);
            boundary.push(c == 0 || r == 0 || c == columns - 1 || r == rows - 1);
            polygons.push(vec![
                node(c, r),
                node(c + 1, r),
                node(c + 1, r + 1),
                node(c, r + 1),
            ]);
            if c + 1 < columns {
                edges.push([i, i + 1, node(c + 1, r), node(c + 1, r + 1)]);
            }
            if r + 1 < rows {
                edges.push([i, i + columns as u32, node(c, r + 1), node(c + 1, r + 1)]);
            }
        }
    }
    Flat {
        period: DVec2::ZERO,
        points,
        boundary,
        corners,
        polygons,
        edges,
    }
}

/// Moves every non-border point by a uniform random offset in a disc of radius `jitter` times
/// the mean edge length.
fn jitter_points(
    points: &mut [DVec2],
    boundary: &[bool],
    triangles: &[[u32; 3]],
    period: DVec2,
    jitter: f64,
    seed: u64,
) {
    let total: f64 = triangles
        .iter()
        .flat_map(|t| (0..3).map(move |k| (t[k], t[(k + 1) % 3])))
        .map(|(a, b)| wrap(points[b as usize] - points[a as usize], period).length())
        .sum();
    let radius = jitter * total / (3 * triangles.len()) as f64;

    let mut rng = Pcg64::seed_from_u64(seed);
    let mut unit = || (rng.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64);
    for (point, _) in points.iter_mut().zip(boundary).filter(|(_, b)| !**b) {
        let angle = core::f64::consts::TAU * unit();
        let distance = radius * libm::sqrt(unit());
        let offset = DVec2::new(libm::cos(angle), libm::sin(angle)) * distance;
        *point = wrap(*point + offset, period);
    }
}

/// Voronoi dual of a counterclockwise triangulation: circumcenters as corners and, on an open
/// border, the midpoints of the border edges and the convex border points.
pub(super) fn dual(
    points: Vec<DVec2>,
    boundary: Vec<bool>,
    triangles: &[[u32; 3]],
    period: DVec2,
) -> Result<Flat, WorldgenError> {
    let local = |from: DVec2, to: DVec2| from + wrap(to - from, period);
    let mut corners = circumcenters(&points, triangles, period);

    let mut polygons = vec![Vec::with_capacity(6); points.len()];
    for (t, triangle) in triangles.iter().enumerate() {
        for &vertex in triangle {
            polygons[vertex as usize].push(t as u32);
        }
    }
    // Midpoints of the border edges leaving and entering each border point.
    let mut border = vec![[u32::MAX; 2]; points.len()];
    let mut edges = Vec::with_capacity(3 * triangles.len() / 2 + 1);
    // The half-edges of each point come from the triangles around it, before any midpoint
    // joins its polygon: `a -> b` is on the left of the triangle where `b` follows `a`, and
    // `b -> a` of the one where `b` precedes it.
    let (mut fan, mut out) = (Vec::new(), Vec::new());
    for a in 0..points.len() as u32 {
        fan.clear();
        fan.extend(
            polygons[a as usize]
                .iter()
                .take_while(|&&t| (t as usize) < triangles.len()),
        );
        let around = |t: u32, step: usize| {
            let triangle = triangles[t as usize];
            let k = triangle.iter().position(|&v| v == a).unwrap_or(0);
            triangle[(k + step) % 3]
        };
        out.clear();
        out.extend(fan.iter().map(|&t| (around(t, 1), t)));
        out.sort_unstable();
        for &(b, t) in &out {
            let (pa, center) = (points[a as usize], corners[t as usize]);
            if let Some(opposite) = fan.iter().copied().find(|&o| around(o, 2) == b) {
                if a < b {
                    // Delaunay: the far vertex of the opposite triangle lies outside the
                    // circumcircle.
                    let far = triangles[opposite as usize]
                        .into_iter()
                        .find(|&v| v != a && v != b)
                        .ok_or(WorldgenError::DegenerateMesh("a triangle repeats a vertex"))?;
                    let radius = wrap(pa - center, period).length_squared();
                    if wrap(points[far as usize] - center, period).length_squared()
                        < radius * (1.0 - 1e-12)
                    {
                        return Err(WorldgenError::DegenerateMesh(
                            "the triangulation is not Delaunay",
                        ));
                    }
                    edges.push([a, b, t, opposite]);
                }
            } else {
                let pb = local(pa, points[b as usize]);
                if (pb - pa).perp_dot(local(pa, center) - pa) <= 0.0 {
                    return Err(WorldgenError::DegenerateMesh(
                        "a border triangle has its circumcenter outside the grid",
                    ));
                }
                let midpoint = corners.len() as u32;
                corners.push(wrap((pa + pb) * 0.5, period));
                edges.push([a, b, t, midpoint]);
                border[a as usize][0] = midpoint;
                border[b as usize][1] = midpoint;
                polygons[a as usize].push(midpoint);
                polygons[b as usize].push(midpoint);
            }
        }
    }

    par::for_each_mut(&mut polygons, |i, polygon| {
        sort_around(points[i], polygon, &corners, period);
    });
    for (i, polygon) in polygons.iter_mut().enumerate() {
        let p = points[i];
        let offset = |c: u32| wrap(corners[c as usize] - p, period);
        let [out, into] = border[i];
        if let Some(start) = polygon.iter().position(|&c| c == out) {
            // The fan of triangles runs from the leaving border edge to the entering one.
            polygon.rotate_left(start);
            if (-offset(into)).perp_dot(offset(out)) > 0.0 {
                polygon.push(corners.len() as u32);
                corners.push(p);
            }
        }
    }

    Ok(Flat {
        period,
        points,
        boundary,
        corners,
        polygons,
        edges,
    })
}

/// Area and area-weighted centroid of the polygon of `cell`, near its point.
pub(super) fn area_and_centroid(flat: &Flat, cell: usize) -> (f64, DVec2) {
    centroid(
        flat.points[cell],
        &flat.polygons[cell],
        &flat.corners,
        flat.period,
    )
}

/// Area and area-weighted centroid of `polygon` around point `p`, near `p`.
fn centroid(p: DVec2, polygon: &[u32], corners: &[DVec2], period: DVec2) -> (f64, DVec2) {
    let corner = |k: usize| wrap(corners[polygon[k % polygon.len()] as usize] - p, period);
    let mut area = 0.0;
    let mut weighted = DVec2::ZERO;
    for k in 0..polygon.len() {
        let (a, b) = (corner(k), corner(k + 1));
        let fan = 0.5 * a.perp_dot(b);
        area += fan;
        weighted += fan * (a + b) / 3.0;
    }
    (area, p + weighted / area)
}

/// Renumbers the cells along a Morton Z-order curve, so that close cells are close in memory.
pub(super) fn z_order(mut flat: Flat) -> Flat {
    let (min, max) = flat
        .points
        .iter()
        .fold((DVec2::INFINITY, DVec2::NEG_INFINITY), |(lo, hi), &p| {
            (lo.min(p), hi.max(p))
        });
    let extent = (max - min).max(DVec2::splat(f64::MIN_POSITIVE));
    let spread = |x: f64| {
        let mut v = (x.clamp(0.0, 1.0) * 65535.0) as u32;
        v = (v | (v << 8)) & 0x00ff_00ff;
        v = (v | (v << 4)) & 0x0f0f_0f0f;
        v = (v | (v << 2)) & 0x3333_3333;
        (v | (v << 1)) & 0x5555_5555
    };
    // Code and index packed in one unique key: an unstable sort gives the same order.
    let mut keys: Vec<u64> = flat
        .points
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let q = (p - min) / extent;
            u64::from(spread(q.x) | (spread(q.y) << 1)) << 32 | i as u64
        })
        .collect();
    keys.sort_unstable();
    let order: Vec<u32> = keys.into_iter().map(|key| key as u32).collect();
    let mut new_index = vec![0u32; order.len()];
    for (new, &old) in order.iter().enumerate() {
        new_index[old as usize] = new as u32;
    }
    flat.points = order.iter().map(|&o| flat.points[o as usize]).collect();
    flat.boundary = order.iter().map(|&o| flat.boundary[o as usize]).collect();
    flat.polygons = order
        .iter()
        .map(|&o| std::mem::take(&mut flat.polygons[o as usize]))
        .collect();
    for edge in &mut flat.edges {
        edge[0] = new_index[edge[0] as usize];
        edge[1] = new_index[edge[1] as usize];
    }
    flat
}
