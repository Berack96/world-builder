//! Generators of the free `Voronoi*` tessellations and their Delaunay triangulations, built
//! with `delaunator`.

use delaunator::Point;
use glam::{DVec2, DVec3, IVec2};
use rand_core::SeedableRng;
use rand_pcg::Pcg64;

use super::{dual, flat, goldberg};
use crate::WorldgenError;
use crate::seed::unit;

/// Generators of a `VoronoiSphere` and their counterclockwise Delaunay triangles, in Z-order:
/// a perturbed Fibonacci lattice of `count` points, relaxed `lloyd_iterations` times.
pub(super) fn sphere(
    count: usize,
    seed: u64,
    lloyd_iterations: u32,
) -> Result<(Vec<DVec3>, Vec<[u32; 3]>), WorldgenError> {
    let golden_angle = core::f64::consts::PI * (3.0 - libm::sqrt(5.0));
    // A quarter of the mean spacing keeps the perturbed points apart.
    let radius = 0.25 * libm::sqrt(4.0 * core::f64::consts::PI / count as f64);
    let mut rng = Pcg64::seed_from_u64(seed);
    let mut points: Vec<DVec3> = (0..count)
        .map(|k| {
            let y = 1.0 - (2 * k + 1) as f64 / count as f64;
            let r = libm::sqrt(1.0 - y * y);
            let angle = k as f64 * golden_angle;
            let p = DVec3::new(r * libm::cos(angle), y, r * libm::sin(angle));
            // Uniform offset in the unit disc, by rejection in the square.
            let (dx, dy) = loop {
                let (dx, dy) = (2.0 * unit(&mut rng) - 1.0, 2.0 * unit(&mut rng) - 1.0);
                if dx * dx + dy * dy <= 1.0 {
                    break (dx, dy);
                }
            };
            let (tangent, bitangent) = dual::tangent_frame(p);
            (p + radius * (dx * tangent + dy * bitangent)).normalize()
        })
        .collect();
    // Lloyd steps on the points in Z-order for memory locality, point 0 kept first as the
    // projection pole; the centroids do not depend on the numbering.
    let mut order = goldberg::z_order_permutation(&points);
    let first = order.iter().position(|&i| i == 0).unwrap_or(0);
    order[..=first].rotate_right(1);
    let mut sorted: Vec<DVec3> = order.iter().map(|&i| points[i as usize]).collect();
    for _ in 0..lloyd_iterations {
        let triangles = sphere_delaunay(&sorted)?;
        dual::relax(&mut sorted, &triangles);
    }
    for (k, &i) in order.iter().enumerate() {
        points[i as usize] = sorted[k];
    }
    let triangles = sphere_delaunay(&points)?;
    Ok(goldberg::z_order(points, triangles))
}

/// Counterclockwise Delaunay triangles of points on the unit sphere: the planar triangulation
/// of their stereographic projection from point 0, closed by a fan from point 0 to its hull.
fn sphere_delaunay(points: &[DVec3]) -> Result<Vec<[u32; 3]>, WorldgenError> {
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
    triangles.extend((0..hull.len()).map(|k| [id(hull[k]), id(hull[(k + 1) % hull.len()]), 0]));
    // A closed triangulation has 2n - 4 triangles: none is missing nor repeated.
    if triangles.len() + 4 != 2 * points.len() {
        return Err(WorldgenError::DegenerateMesh(
            "the generators have no spherical triangulation",
        ));
    }
    Ok(triangles)
}

/// Fewest Poisson disk radii across each side of a flat domain.
const SPAN: f64 = 5.0;

/// Generators of a flat `Voronoi*` tessellation of `[-half.x, half.x] x [-half.y, half.y]`,
/// periodic on the axes with a non-zero `period`, and their Voronoi dual: about `count` Poisson
/// disk samples plus evenly spaced points on the open borders, relaxed `lloyd_iterations` times.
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
    let (mut points, mut boundary) = poisson(half, period, radius, seed);
    for _ in 0..lloyd_iterations {
        let triangles = flat_delaunay(&points, &boundary, half, period, 4.0 * radius)?;
        let mesh = flat::dual(points, boundary, &triangles, period)?;
        points = flat::relaxed(&mesh);
        boundary = mesh.boundary;
    }
    let triangles = flat_delaunay(&points, &boundary, half, period, 4.0 * radius)?;
    flat::dual(points, boundary, &triangles, period)
}

/// Poisson disk samples at least `radius` apart (Bridson), with the minimum image on periodic
/// axes, and points on the open borders, at most `radius` apart; true for the border points.
fn poisson(half: DVec2, period: DVec2, radius: f64, seed: u64) -> (Vec<DVec2>, Vec<bool>) {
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
    let inside = |p: DVec2| p.x.abs() <= inner.x && p.y.abs() <= inner.y;
    // Grid of cells at most radius / sqrt(2) wide, each holding at most one inner point.
    let cells = (2.0 * half * core::f64::consts::SQRT_2 / radius)
        .ceil()
        .max(DVec2::ONE);
    let size = 2.0 * half / cells;
    let reach = (radius / size).ceil().as_ivec2();
    let cells = cells.as_ivec2();
    let cell_of = |p: DVec2| {
        // Truncating instead of flooring only changes negative values, which clamp to 0 anyway.
        ((p + half) / size).as_ivec2().clamp(IVec2::ZERO, cells - 1)
    };
    // The point in each cell, infinitely far when there is none.
    let mut grid = vec![DVec2::INFINITY; (cells.x * cells.y) as usize];
    let mut rng = Pcg64::seed_from_u64(seed);

    // Grid offsets that can hold a point closer than `radius`, nearest first.
    let mut offsets: Vec<IVec2> = (-reach.y..=reach.y)
        .flat_map(|dy| (-reach.x..=reach.x).map(move |dx| IVec2::new(dx, dy)))
        .filter(|o| ((o.abs() - 1).max(IVec2::ZERO).as_dvec2() * size).length() < radius)
        .collect();
    offsets.sort_by_key(|o| (o.length_squared(), o.y, o.x));
    let steps: Vec<i32> = offsets.iter().map(|o| o.y * cells.x + o.x).collect();
    let far_enough = |grid: &[DVec2], p: DVec2| {
        let c = cell_of(p);
        // Away from the grid edges no offset wraps and every point in reach is its own nearest
        // image, so a flat index step is enough.
        if c.cmpge(reach).all() && (c + reach).cmplt(cells).all() {
            let base = c.y * cells.x + c.x;
            return steps
                .iter()
                .all(|&k| (grid[(base + k) as usize] - p).length_squared() >= radius * radius);
        }
        offsets.iter().all(|&o| {
            let mut n = c + o;
            for (n, cells, open) in [(&mut n.x, cells.x, open.x), (&mut n.y, cells.y, open.y)] {
                if !(0..cells).contains(n) {
                    if open > 0.0 {
                        return true;
                    }
                    // Offsets reach less than one period, so one wrap is enough.
                    *n += if *n < 0 { cells } else { -cells };
                }
            }
            let mut d = grid[(n.y * cells.x + n.x) as usize] - p;
            // Minimum image on the periodic axes.
            for (d, half, period) in [(&mut d.x, half.x, period.x), (&mut d.y, half.y, period.y)] {
                if period > 0.0 && d.abs() > half {
                    *d -= period * d.signum();
                }
            }
            d.length_squared() >= radius * radius
        })
    };

    if inner.x > 0.0 && inner.y > 0.0 {
        let first = (DVec2::new(unit(&mut rng), unit(&mut rng)) * 2.0 - 1.0) * inner;
        let c = cell_of(first);
        grid[(c.y * cells.x + c.x) as usize] = first;
        points.push(first);
    }
    // Each inner point, in insertion order, throws its candidates once.
    let mut next = border;
    while next < points.len() {
        let center = points[next];
        next += 1;
        for _ in 0..30 {
            // Uniform in the annulus [radius, 2 radius], by rejection in the square.
            let offset = loop {
                let d = (DVec2::new(unit(&mut rng), unit(&mut rng)) * 2.0 - 1.0) * 2.0 * radius;
                if (radius * radius..=4.0 * radius * radius).contains(&d.length_squared()) {
                    break d;
                }
            };
            let candidate = flat::wrap(center + offset, period);
            if inside(candidate) && far_enough(&grid, candidate) {
                let c = cell_of(candidate);
                grid[(c.y * cells.x + c.x) as usize] = candidate;
                points.push(candidate);
            }
        }
    }
    let boundary = (0..points.len()).map(|i| i < border).collect();
    (points, boundary)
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
    triangles.sort_unstable();
    triangles.dedup();
    // Euler: 2n triangles on the torus, minus one per border point, minus 2 more on the plane.
    let border = boundary.iter().filter(|&&b| b).count();
    let expected = 2 * n - border - if period == DVec2::ZERO { 2 } else { 0 };
    if triangles.len() != expected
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
