//! Graph of a mesh given by the caller: checks on its cells and sides, and their metrics.

use bergraph::graph_view::GraphView;
use bergraph::{GraphBuilder, VertexId};
use glam::{DVec2, DVec3, Vec3};
use serde::{Deserialize, Serialize};

use super::latitude::{self, Latitudes};
use super::{CellId, Tessellation, WorldGraph, WorldGraphData, dual};
use crate::progress::{BuildStep, GraphStep, Progress};
use crate::tectonics::MAX_PARAMETER;
use crate::{WorldgenError, par};

/// Relative rounding of the `f32` coordinates.
const ROUNDING: f64 = f32::EPSILON as f64;

/// Smallest area of a cell, well above where the products of `f32` areas vanish.
const MIN_AREA: f64 = 1e-20;

/// Smallest side and distance between neighbors: their ratios stay finite and positive in `f32`.
const MIN_LENGTH: f64 = 1e-18;

/// Cells of any orientable surface, for [`WorldGraph::from_mesh`].
///
/// Lengths are in planet radii, the unit of every distance in the configuration: a planet has a
/// radius of about 1, a map spans about 2 from south to north. North is towards `+Y`, and
/// coordinates are within ±1000. On a map with relief, up must not be `Y`: east would follow the
/// slope of each cell.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CellMesh {
    /// Center of each cell, inside its polygon. Slopes and flows are most accurate when the line
    /// between two neighboring centers is perpendicular to their side, as in a Voronoi diagram.
    pub centers: Vec<Vec3>,
    /// Corners of the polygons, shared by index: two cells are neighbors if they have the same
    /// two corners in a row.
    pub corners: Vec<Vec3>,
    /// Indices into `corners` of the convex polygon of each cell, counterclockwise seen from
    /// above the ground: from outside on a planet.
    pub polygons: Vec<Vec<u32>>,
}

impl WorldGraph {
    /// Builds the graph of a custom `mesh`: a disc, an island, an irregular planet. Cells keep
    /// their order, and a side with a cell on one side only is an open border.
    ///
    /// A closed mesh that surrounds the origin is a planet: latitude is the angle seen from the
    /// origin and plates rotate around it. On any other mesh latitude is linear in `y`, as on a
    /// flat map. Overlaps between cells that are not neighbors are not detected. Between
    /// neighbors with normals more than 90° apart the edge direction can point away from their side,
    /// and the mesh is rejected if one center is straight above the other cell's.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::DegenerateMesh`] if the cells are not convex polygons around their
    /// centers, consistently oriented, sharing at most one side per pair and connected through
    /// their sides, or a coordinate is out of range; [`WorldgenError::InvalidParameter`] if
    /// `latitudes` is out of range or does not apply to the surface.
    pub fn from_mesh(mesh: CellMesh, latitudes: Latitudes) -> Result<Self, WorldgenError> {
        Self::from_mesh_with(mesh, latitudes, &mut Progress::none())
    }

    /// [`Self::from_mesh`], reporting its steps to `progress`.
    pub(crate) fn from_mesh_with(
        mesh: CellMesh,
        latitudes: Latitudes,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        progress.step(BuildStep::Graph(GraphStep::Mesh));
        let (cell_polygon_offsets, cell_polygon_vertices) = check_indices(&mesh)?;
        let CellMesh {
            centers,
            corners,
            polygons,
        } = mesh;
        let n = centers.len();
        let shapes = par::map(n, |i| {
            let p = centers[i].as_dvec3();
            let polygon = polygons[i].iter();
            let polygon: Vec<DVec3> = polygon
                .map(|&v| corners[v as usize].as_dvec3() - p)
                .collect();
            shape(p, &polygon)
        });
        let shapes = shapes.into_iter().collect::<Result<Vec<_>, _>>()?;
        let (mesh_edges, cell_is_boundary) = sides(&polygons)?;
        drop(polygons);

        progress.step(BuildStep::Graph(GraphStep::Metrics));
        let edges: Vec<_> = mesh_edges
            .iter()
            .map(|e| {
                let [a, b] = [e[0], e[1]].map(|v| VertexId::new(v as usize));
                (a, b, ())
            })
            .collect();
        let (topology, ids) = GraphBuilder::new()
            .with_vertices(vec![(); n])
            .build_csr_undirected::<u32>(&edges)
            .map_err(|_| WorldgenError::DegenerateMesh("too many cells"))?;
        drop(edges);

        let half_edges = 2 * mesh_edges.len();
        let mut edge_distance = vec![0.0; half_edges];
        let mut edge_shared_length = vec![0.0; half_edges];
        let mut edge_direction = vec![Vec3::ZERO; half_edges];
        let csr = topology.edges();
        for (&[a, b, x, y], &id) in mesh_edges.iter().zip(&ids) {
            let (x, y) = (
                corners[x as usize].as_dvec3(),
                corners[y as usize].as_dvec3(),
            );
            // Corners closer than their rounding can coincide, as on the short sides of a fine
            // Voronoi diagram: such a side still has a length.
            let side = (x - y).length().max(ROUNDING * x.abs().max_element());
            if side < MIN_LENGTH {
                return Err(WorldgenError::DegenerateMesh(
                    "two neighbors share a side of almost no length",
                ));
            }
            let twin = csr.twin(id).expect("the graph is undirected");
            if shapes[a as usize].0.dot(shapes[b as usize].0) < -1.0 + 1e-6 {
                return Err(WorldgenError::DegenerateMesh(
                    "two neighbors are folded onto each other",
                ));
            }
            for (e, i, j) in [(id.id(), a, b), (twin.id(), b, a)] {
                let chord = centers[j as usize].as_dvec3() - centers[i as usize].as_dvec3();
                let normal = shapes[i as usize].0;
                let direction = (chord - normal * normal.dot(chord)).normalize_or_zero();
                if direction == DVec3::ZERO {
                    return Err(WorldgenError::DegenerateMesh(
                        "a neighbor is straight above a cell or on its center",
                    ));
                }
                let distance = chord.length();
                if distance < MIN_LENGTH {
                    return Err(WorldgenError::DegenerateMesh(
                        "the centers of two neighbors almost coincide",
                    ));
                }
                edge_distance[e] = distance as f32;
                edge_shared_length[e] = side as f32;
                edge_direction[e] = direction.as_vec3();
            }
        }

        let frames = par::map(n, |i| {
            let p = centers[i].as_dvec3().normalize_or_zero();
            latitude::around_pole(p, shapes[i].0, DVec3::Y)
        });
        let mut graph = Self {
            tessellation: Tessellation::Mesh,
            latitudes: Latitudes::Surface,
            cell_count: n as u32,
            topology,
            edge_distance,
            edge_shared_length,
            edge_direction,
            cell_position: centers,
            cell_normal: shapes.iter().map(|s| s.0.as_vec3()).collect(),
            cell_tangent_east: frames.iter().map(|f| f.1).collect(),
            cell_tangent_north: frames.iter().map(|f| f.2).collect(),
            cell_area: shapes.iter().map(|s| s.1 as f32).collect(),
            cell_latitude: frames.iter().map(|f| f.0).collect(),
            cell_is_boundary,
            dual_vertices: corners,
            cell_polygon_offsets,
            cell_polygon_vertices,
        };
        graph.check()?;
        if !graph.is_connected() {
            return Err(WorldgenError::DegenerateMesh(
                "the cells are not all connected through shared sides",
            ));
        }
        let sphere = graph.is_sphere();
        latitudes.validate(sphere, false)?;
        if !sphere {
            graph.level_latitudes(latitudes)?;
        }
        graph.assign_latitudes(latitudes);
        Ok(graph)
    }

    /// Graph of the mesh in `data`: its derived fields are computed again, never trusted.
    pub(super) fn from_mesh_data(data: WorldGraphData) -> Result<Self, WorldgenError> {
        let (offsets, vertices) = (data.cell_polygon_offsets, data.cell_polygon_vertices);
        let polygons = offsets.windows(2).map(|w| {
            let polygon = vertices.get(w[0] as usize..w[1] as usize);
            polygon.map(<[u32]>::to_vec)
        });
        let polygons = polygons
            .collect::<Option<_>>()
            .filter(|_| {
                offsets.first() == Some(&0)
                    && offsets.last().map(|&o| o as usize) == Some(vertices.len())
            })
            .ok_or(WorldgenError::DegenerateMesh(
                "array lengths or indices do not match",
            ))?;
        let mesh = CellMesh {
            centers: data.cell_position,
            corners: data.dual_vertices,
            polygons,
        };
        Self::from_mesh(mesh, data.latitudes)
    }

    /// Whether the surface is a planet around the origin: a spherical tessellation, or a closed
    /// mesh with the origin inside, which its cells cover once in every direction.
    pub(crate) fn is_sphere(&self) -> bool {
        match self.tessellation {
            Tessellation::Mesh => {
                if self.cell_is_boundary.contains(&true) {
                    return false;
                }
                let direction = |p: Vec3| p.as_dvec3().normalize_or_zero();
                let solid_angles = par::map(self.cell_position.len(), |i| {
                    let p = direction(self.cell_position[i]);
                    let polygon = self.cell_polygon(CellId(i as u32));
                    let corner = |k: usize| {
                        direction(self.dual_vertices[polygon[k % polygon.len()] as usize])
                    };
                    (0..polygon.len())
                        .map(|k| dual::triangle_area(p, corner(k), corner(k + 1)))
                        .sum::<f64>()
                });
                // The whole sphere with the origin inside, 0 with it outside.
                solid_angles.iter().sum::<f64>() > core::f64::consts::TAU
            }
            tessellation => latitude::is_sphere(tessellation),
        }
    }

    /// Sets the latitudes linear in `y`, from -1 at the lowest corner to 1 at the highest.
    fn level_latitudes(&mut self, latitudes: Latitudes) -> Result<(), WorldgenError> {
        let corners = self.cell_polygon_vertices.iter();
        let (south, north) = corners
            .map(|&v| f64::from(self.dual_vertices[v as usize].y))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
                (lo.min(y), hi.max(y))
            });
        if south == north && !matches!(latitudes, Latitudes::Constant(_)) {
            return Err(WorldgenError::InvalidParameter {
                name: "latitudes",
                reason: "a mesh without extent on the y axis needs a constant latitude",
            });
        }
        for (latitude, p) in self.cell_latitude.iter_mut().zip(&self.cell_position) {
            let t = (f64::from(p.y) - south) / (north - south);
            *latitude = (2.0 * t - 1.0).clamp(-1.0, 1.0) as f32;
        }
        Ok(())
    }

    fn is_connected(&self) -> bool {
        let mut seen = vec![false; self.cell_count as usize];
        seen[0] = true;
        let mut stack = vec![CellId(0)];
        while let Some(cell) = stack.pop() {
            for (_, j) in self.neighbors(cell) {
                if !std::mem::replace(&mut seen[j.0 as usize], true) {
                    stack.push(j);
                }
            }
        }
        !seen.contains(&false)
    }
}

/// Checks the lengths, coordinates and indices of `mesh`, and returns its polygons in CSR layout.
fn check_indices(mesh: &CellMesh) -> Result<(Vec<u32>, Vec<u32>), WorldgenError> {
    let invalid = |reason| Err(WorldgenError::DegenerateMesh(reason));
    if mesh.centers.len() != mesh.polygons.len() {
        return invalid("a mesh needs one polygon per center");
    }
    if mesh.centers.len() < 2 {
        return invalid("a mesh needs at least two cells");
    }
    let mut points = mesh.centers.iter().chain(&mesh.corners);
    if !points.all(|p| p.abs().cmple(Vec3::splat(MAX_PARAMETER)).all()) {
        return invalid("a coordinate is not within ±1000");
    }
    // Also bounds the cells and half-edges, which are fewer.
    let total: usize = mesh.polygons.iter().map(Vec::len).sum();
    if u32::try_from(total).is_err() {
        return invalid("too many polygon corners for u32 ids");
    }
    let mut offsets = Vec::with_capacity(mesh.polygons.len() + 1);
    offsets.push(0);
    let mut vertices = Vec::with_capacity(total);
    let mut sorted = Vec::new();
    for polygon in &mesh.polygons {
        if polygon.len() < 3 {
            return invalid("a polygon has fewer than three corners");
        }
        if polygon.iter().any(|&v| v as usize >= mesh.corners.len()) {
            return invalid("a polygon has a corner that does not exist");
        }
        sorted.clone_from(polygon);
        sorted.sort_unstable();
        if sorted.windows(2).any(|w| w[0] == w[1]) {
            return invalid("a polygon repeats a corner");
        }
        vertices.extend_from_slice(polygon);
        offsets.push(vertices.len() as u32);
    }
    Ok((offsets, vertices))
}

/// Unit normal and area of the convex `polygon`, given relative to its center `p`.
fn shape(p: DVec3, polygon: &[DVec3]) -> Result<(DVec3, f64), WorldgenError> {
    let len = polygon.len();
    let doubled = (0..len).fold(DVec3::ZERO, |sum, k| {
        sum + polygon[k].cross(polygon[(k + 1) % len])
    });
    let normal = doubled.normalize_or_zero();
    let area = 0.5 * doubled.length();
    if normal == DVec3::ZERO || area < MIN_AREA {
        return Err(WorldgenError::DegenerateMesh("a cell has almost no area"));
    }
    // Corners a rounding of their `f32` coordinates away from a convex polygon are accepted.
    let largest = polygon.iter().fold(p.abs().max_element(), |m, &c| {
        m.max((p + c).abs().max_element())
    });
    let slack = 4.0 * ROUNDING * largest;
    let (u, v) = dual::tangent_frame(normal);
    let flat: Vec<DVec2> = polygon
        .iter()
        .map(|c| DVec2::new(c.dot(u), c.dot(v)))
        .collect();
    // On a curved surface the center is above its corners, though by less than their distance.
    let height = polygon.iter().map(|c| c.dot(normal)).sum::<f64>() / len as f64;
    if flat.iter().all(|c| c.length() < height.abs()) {
        return Err(WorldgenError::DegenerateMesh(
            "a cell center is far from the plane of its polygon",
        ));
    }
    let mean = flat.iter().sum::<DVec2>() / len as f64;
    let mut winding = 0;
    for k in 0..len {
        let (a, b, c) = (flat[k], flat[(k + 1) % len], flat[(k + 2) % len]);
        let (side, next) = (b - a, c - b);
        let turn = side.perp_dot(next);
        let turn_slack = slack * (side.length() + next.length());
        // A side that goes back over the previous one turns by neither side.
        if turn < -turn_slack || (turn <= turn_slack && side.dot(next) < -turn_slack) {
            return Err(WorldgenError::DegenerateMesh(
                "a cell polygon is not convex",
            ));
        }
        if a.perp_dot(b) < -slack * (a.length() + b.length()) {
            return Err(WorldgenError::DegenerateMesh(
                "a cell center is outside its polygon",
            ));
        }
        let (a, b) = (a - mean, b - mean);
        if a.y <= 0.0 && b.y > 0.0 && a.perp_dot(b) > 0.0 {
            winding += 1;
        } else if a.y > 0.0 && b.y <= 0.0 && a.perp_dot(b) < 0.0 {
            winding -= 1;
        }
    }
    if winding != 1 {
        return Err(WorldgenError::DegenerateMesh(
            "a cell polygon crosses itself",
        ));
    }
    Ok((normal, area))
}

/// Undirected edges `[a, b, x, y]` in order, with cells `a < b` and the corners `x` and `y` of
/// their shared side, and whether each cell has an open side.
fn sides(polygons: &[Vec<u32>]) -> Result<(Vec<[u32; 4]>, Vec<bool>), WorldgenError> {
    // Corners in increasing order, whether the polygon runs along them that way, and the cell.
    let mut sides: Vec<(u32, u32, bool, u32)> = Vec::new();
    for (i, polygon) in polygons.iter().enumerate() {
        for (k, &a) in polygon.iter().enumerate() {
            let b = polygon[(k + 1) % polygon.len()];
            sides.push((a.min(b), a.max(b), a < b, i as u32));
        }
    }
    par::sort_unstable(&mut sides);
    let mut edges = Vec::with_capacity(sides.len() / 2);
    let mut boundary = vec![false; polygons.len()];
    for side in sides.chunk_by(|s, t| (s.0, s.1) == (t.0, t.1)) {
        match *side {
            [(_, _, _, i)] => boundary[i as usize] = true,
            [(x, y, false, i), (_, _, true, j)] => edges.push([i.min(j), i.max(j), x, y]),
            [_, _] => {
                return Err(WorldgenError::DegenerateMesh(
                    "two neighbors have opposite orientations",
                ));
            }
            _ => {
                return Err(WorldgenError::DegenerateMesh(
                    "more than two cells share a side",
                ));
            }
        }
    }
    par::sort_unstable(&mut edges);
    if edges.windows(2).any(|w| w[0][..2] == w[1][..2]) {
        return Err(WorldgenError::DegenerateMesh(
            "two cells share more than one side",
        ));
    }
    Ok((edges, boundary))
}
