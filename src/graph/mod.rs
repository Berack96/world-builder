//! Metric graph of the world surface: topology, edge metrics, cell geometry and the dual
//! polygons for rendering.

mod dual;
mod flat;
mod goldberg;
mod icosphere;
mod latitude;
mod mesh;
mod quad;
mod voronoi;

use bergraph::graph_edges::{AdjCsr, GraphEdgeStorage};
use bergraph::graph_view::GraphView;
use bergraph::{Graph, GraphBuilder, VertexId};
use glam::{DVec2, DVec3, Vec3};
use serde::ser::SerializeStruct;
use serde::{Deserialize, Serialize, Serializer};

use crate::progress::{BuildStep, GraphStep, Progress};
use crate::{WorldgenError, par};

pub use latitude::Latitudes;
pub use mesh::CellMesh;

/// Dense identifier of a cell (node of the dual graph).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Dense identifier of an oriented half-edge (i -> j): its id in the `bergraph` CSR.
pub type EdgeId = bergraph::EdgeId<u32>;

/// Recommended jitter: builds a Delaunay mesh up to a million cells, while from about 0.15
/// some triangles flip on meshes that large.
pub const DEFAULT_JITTER: f32 = 0.1;

/// Geometrically valid topological presets (regular, jittered and free Voronoi).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub enum Tessellation {
    /// Goldberg polyhedron on a sphere: hexagons + 12 pentagons.
    /// `jitter` in [0.0, 0.5) perturbs the generators before the dual extraction.
    GoldbergSphere {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Perturbation of the generators, as a fraction of the mean cell distance.
        jitter: f32,
    },
    /// Equi-angular projected spherical cube: quadrilateral cells + 8 vertices of valence 3.
    QuadSphere {
        /// Upper bound on the number of cells.
        max_cells: usize,
    },
    /// Finite planar hexagonal grid with open borders and optional jitter in [0.0, 0.5).
    PlanarHex {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
        /// Perturbation of the generators, as a fraction of the mean cell distance.
        jitter: f32,
    },
    /// Finite 4-connected planar square grid with open borders.
    PlanarSquare {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
    },
    /// Hexagonal grid periodic on both axes (toroidal topology).
    TorusHex {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
        /// Perturbation of the generators, as a fraction of the mean cell distance.
        jitter: f32,
    },
    /// Cylindrical topology (Ringworld): periodic on the longitudinal axis, closed at the borders.
    RingHex {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Width of the ring over its circumference.
        width_ratio: f32,
        /// How far beyond `y = ±1` the borders may go before the rows are squashed to stay
        /// within `±(1 + overshoot)`: below that the hexagons are regular. Rings that would
        /// need their rows squashed below 0.6 of the regular spacing are rejected.
        overshoot: f32,
        /// Perturbation of the generators, as a fraction of the mean cell distance.
        jitter: f32,
    },
    /// Sphere tessellated with Blue Noise sampling + Lloyd relaxation + spherical Voronoi.
    VoronoiSphere {
        /// Approximate number of cells.
        max_cells: usize,
    },
    /// Finite plane tessellated with stratified sampling + planar Voronoi.
    VoronoiPlane {
        /// Approximate number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
    },
    /// Two-dimensional torus tessellated with periodic stratified sampling + Voronoi.
    VoronoiTorus {
        /// Approximate number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
    },
    /// Cylindrical ring tessellated with stratified sampling periodic in longitude.
    VoronoiRing {
        /// Approximate number of cells.
        max_cells: usize,
        /// Width of the ring over its circumference.
        width_ratio: f32,
        /// How far beyond `y = ±1` the borders may go: wider rings are cut to
        /// `±(1 + overshoot)`, since free cells are never squashed.
        overshoot: f32,
    },
    /// Flat hexagonal map on the plane `z = 0`, periodic on `x` (east-west) with open borders at
    /// the poles.
    WrapHex {
        /// Upper bound on the number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
        /// Perturbation of the generators, as a fraction of the mean cell distance.
        jitter: f32,
    },
    /// Flat map like `WrapHex`, tessellated with stratified sampling periodic on `x` + Voronoi.
    VoronoiWrap {
        /// Approximate number of cells.
        max_cells: usize,
        /// Width over height of the domain.
        aspect_ratio: f32,
    },
    /// Custom cells: the tessellation of the graphs of [`WorldGraph::from_mesh`], which
    /// [`WorldGraph::new`] cannot build.
    Mesh,
}

impl Tessellation {
    /// Sets the cell budget, keeping the other parameters.
    pub(crate) fn set_max_cells(&mut self, cells: usize) {
        match self {
            Self::GoldbergSphere { max_cells, .. }
            | Self::QuadSphere { max_cells }
            | Self::PlanarHex { max_cells, .. }
            | Self::PlanarSquare { max_cells, .. }
            | Self::TorusHex { max_cells, .. }
            | Self::RingHex { max_cells, .. }
            | Self::VoronoiSphere { max_cells }
            | Self::VoronoiPlane { max_cells, .. }
            | Self::VoronoiTorus { max_cells, .. }
            | Self::VoronoiRing { max_cells, .. }
            | Self::WrapHex { max_cells, .. }
            | Self::VoronoiWrap { max_cells, .. } => *max_cells = cells,
            Self::Mesh => {}
        }
    }
}

/// Metric and geometric graph of the world surface (SoA + CSR layout). Cell fields are indexed
/// by [`CellId`], edge fields by [`EdgeId::id`].
#[derive(Debug, Clone, Deserialize)]
#[serde(try_from = "WorldGraphData")]
pub struct WorldGraph {
    tessellation: Tessellation,
    latitudes: Latitudes,
    cell_count: u32,
    topology: Graph<(), AdjCsr>,
    edge_distance: Vec<f32>,
    edge_shared_length: Vec<f32>,
    edge_direction: Vec<Vec3>,
    cell_position: Vec<Vec3>,
    cell_normal: Vec<Vec3>,
    cell_tangent_east: Vec<Vec3>,
    cell_tangent_north: Vec<Vec3>,
    cell_area: Vec<f32>,
    cell_latitude: Vec<f32>,
    cell_is_boundary: Vec<bool>,
    dual_vertices: Vec<Vec3>,
    cell_polygon_offsets: Vec<u32>,
    cell_polygon_vertices: Vec<u32>,
}

impl Serialize for WorldGraph {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        // Binary formats read the fields by position, so there none can be left out.
        let skip = serializer.is_human_readable() && self.latitudes.is_surface();
        let mut s = serializer.serialize_struct("WorldGraph", 17 - usize::from(skip))?;
        s.serialize_field("tessellation", &self.tessellation)?;
        if skip {
            s.skip_field("latitudes")?;
        } else {
            s.serialize_field("latitudes", &self.latitudes)?;
        }
        s.serialize_field("cell_count", &self.cell_count)?;
        s.serialize_field("topology", &self.topology)?;
        s.serialize_field("edge_distance", &self.edge_distance)?;
        s.serialize_field("edge_shared_length", &self.edge_shared_length)?;
        s.serialize_field("edge_direction", &self.edge_direction)?;
        s.serialize_field("cell_position", &self.cell_position)?;
        s.serialize_field("cell_normal", &self.cell_normal)?;
        s.serialize_field("cell_tangent_east", &self.cell_tangent_east)?;
        s.serialize_field("cell_tangent_north", &self.cell_tangent_north)?;
        s.serialize_field("cell_area", &self.cell_area)?;
        s.serialize_field("cell_latitude", &self.cell_latitude)?;
        s.serialize_field("cell_is_boundary", &self.cell_is_boundary)?;
        s.serialize_field("dual_vertices", &self.dual_vertices)?;
        s.serialize_field("cell_polygon_offsets", &self.cell_polygon_offsets)?;
        s.serialize_field("cell_polygon_vertices", &self.cell_polygon_vertices)?;
        s.end()
    }
}

/// Serialized fields of a [`WorldGraph`], checked before they become one.
#[derive(Deserialize)]
struct WorldGraphData {
    tessellation: Tessellation,
    #[serde(default)]
    latitudes: Latitudes,
    cell_count: u32,
    topology: Graph<(), AdjCsr>,
    edge_distance: Vec<f32>,
    edge_shared_length: Vec<f32>,
    edge_direction: Vec<Vec3>,
    cell_position: Vec<Vec3>,
    cell_normal: Vec<Vec3>,
    cell_tangent_east: Vec<Vec3>,
    cell_tangent_north: Vec<Vec3>,
    cell_area: Vec<f32>,
    cell_latitude: Vec<f32>,
    cell_is_boundary: Vec<bool>,
    dual_vertices: Vec<Vec3>,
    cell_polygon_offsets: Vec<u32>,
    cell_polygon_vertices: Vec<u32>,
}

impl TryFrom<WorldGraphData> for WorldGraph {
    type Error = WorldgenError;

    fn try_from(data: WorldGraphData) -> Result<Self, Self::Error> {
        if data.tessellation == Tessellation::Mesh {
            return Self::from_mesh_data(data);
        }
        data.latitudes.validate(
            latitude::is_sphere(data.tessellation),
            latitude::is_torus(data.tessellation),
        )?;
        let graph = Self {
            tessellation: data.tessellation,
            latitudes: data.latitudes,
            cell_count: data.cell_count,
            topology: data.topology,
            edge_distance: data.edge_distance,
            edge_shared_length: data.edge_shared_length,
            edge_direction: data.edge_direction,
            cell_position: data.cell_position,
            cell_normal: data.cell_normal,
            cell_tangent_east: data.cell_tangent_east,
            cell_tangent_north: data.cell_tangent_north,
            cell_area: data.cell_area,
            cell_latitude: data.cell_latitude,
            cell_is_boundary: data.cell_is_boundary,
            dual_vertices: data.dual_vertices,
            cell_polygon_offsets: data.cell_polygon_offsets,
            cell_polygon_vertices: data.cell_polygon_vertices,
        };
        graph.check()?;
        Ok(graph)
    }
}

impl WorldGraph {
    /// Builds the graph of `tessellation`; `lloyd_iterations` overrides the default number of
    /// Lloyd relaxation iterations (0 for regular grids and `GoldbergSphere`, 1 for the other
    /// jittered grids and Voronoi ones), each
    /// one a pass over every cell; `QuadSphere` and `PlanarSquare` are never relaxed.
    ///
    /// Above [`DEFAULT_JITTER`] triangles can flip, more likely the more cells there are, and
    /// the build then fails with [`WorldgenError::DegenerateMesh`] for some seeds.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] for out-of-range parameters,
    /// [`WorldgenError::DegenerateMesh`] if the mesh breaks its invariants.
    pub fn new(
        tessellation: Tessellation,
        seed: u64,
        lloyd_iterations: Option<u32>,
    ) -> Result<Self, WorldgenError> {
        Self::new_with_latitudes(tessellation, Latitudes::Surface, seed, lloyd_iterations)
    }

    /// [`Self::new`], with the latitudes, east and north of the cells assigned by `latitudes`.
    ///
    /// # Errors
    ///
    /// As [`Self::new`], and [`WorldgenError::InvalidParameter`] if `latitudes` is out of range
    /// or does not apply to the surface of `tessellation`.
    pub fn new_with_latitudes(
        tessellation: Tessellation,
        latitudes: Latitudes,
        seed: u64,
        lloyd_iterations: Option<u32>,
    ) -> Result<Self, WorldgenError> {
        Self::new_with(
            tessellation,
            latitudes,
            seed,
            lloyd_iterations,
            &mut Progress::none(),
        )
    }

    /// [`Self::new_with_latitudes`], reporting its steps to `progress`.
    pub(crate) fn new_with(
        tessellation: Tessellation,
        latitudes: Latitudes,
        seed: u64,
        lloyd_iterations: Option<u32>,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        latitudes.validate(
            latitude::is_sphere(tessellation),
            latitude::is_torus(tessellation),
        )?;
        let mut graph = Self::tessellate(tessellation, seed, lloyd_iterations, progress)?;
        graph.assign_latitudes(latitudes);
        Ok(graph)
    }

    /// Graph of `tessellation` with [`Latitudes::Surface`].
    fn tessellate(
        tessellation: Tessellation,
        seed: u64,
        lloyd_iterations: Option<u32>,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        progress.step(BuildStep::Graph(GraphStep::Mesh));
        let check_jitter = |jitter: f32| match (0.0..0.5).contains(&jitter) {
            true => Ok(f64::from(jitter)),
            false => Err(WorldgenError::InvalidParameter {
                name: "jitter",
                reason: "must be in [0.0, 0.5)",
            }),
        };
        let check_voronoi_cells = |max_cells: usize| {
            if max_cells < 12 {
                return Err(WorldgenError::InvalidParameter {
                    name: "max_cells",
                    reason: "too few cells for a Voronoi tessellation",
                });
            }
            // About six half-edges per cell must fit the u32 edge ids.
            if max_cells as u128 * 6 > u128::from(u32::MAX) {
                return Err(WorldgenError::InvalidParameter {
                    name: "max_cells",
                    reason: "too many cells for u32 edge ids",
                });
            }
            Ok(())
        };
        let check_ratio = |name, ratio: f32| match ratio.is_finite() && ratio > 0.0 {
            true => Ok(f64::from(ratio)),
            false => Err(WorldgenError::InvalidParameter {
                name,
                reason: "must be finite and positive",
            }),
        };
        let check_overshoot = |overshoot: f32| match overshoot.is_finite() && overshoot >= 0.0 {
            true => Ok(1.0 + f64::from(overshoot)),
            false => Err(WorldgenError::InvalidParameter {
                name: "overshoot",
                reason: "must be finite and non-negative",
            }),
        };
        let lloyd = |jitter: f64| lloyd_iterations.unwrap_or(u32::from(jitter > 0.0));
        let voronoi_flat = |max_cells: usize, half: DVec2, period: DVec2| {
            check_voronoi_cells(max_cells)?;
            voronoi::flat(half, period, max_cells, seed, lloyd_iterations.unwrap_or(1))
        };
        let sqrt_3 = 3f64.sqrt();
        let (max_cells, jitter) = match tessellation {
            Tessellation::GoldbergSphere { max_cells, jitter } => (max_cells, jitter),
            Tessellation::QuadSphere { max_cells } => {
                if max_cells < 6 {
                    return Err(WorldgenError::InvalidParameter {
                        name: "max_cells",
                        reason: "a QuadSphere has at least 6 cells",
                    });
                }
                let side = (max_cells / 6).isqrt() as u128;
                // Four half-edges per cell must fit the u32 edge ids.
                if 6 * side * side * 4 > u128::from(u32::MAX) {
                    return Err(WorldgenError::InvalidParameter {
                        name: "max_cells",
                        reason: "too many cells for u32 edge ids",
                    });
                }
                return Self::from_sphere(progress, tessellation, quad::generate(side as u32));
            }
            Tessellation::VoronoiSphere { max_cells } => {
                check_voronoi_cells(max_cells)?;
                let (points, triangles) =
                    voronoi::sphere(max_cells, seed, lloyd_iterations.unwrap_or(1))?;
                return Self::from_sphere(
                    progress,
                    tessellation,
                    dual::voronoi(points, &triangles)?,
                );
            }
            Tessellation::PlanarHex {
                max_cells,
                aspect_ratio,
                jitter,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let jitter = check_jitter(jitter)?;
                let (columns, rows) = flat::grid_size(max_cells, a * sqrt_3 / 2.0, 1, (2, 2))?;
                let step = DVec2::new(2.0 * a / (columns as f64 - 0.5), 2.0 / (rows - 1) as f64);
                let mesh = flat::hex(
                    columns,
                    rows,
                    step,
                    DVec2::ZERO,
                    jitter,
                    seed,
                    lloyd(jitter),
                )?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Plane);
            }
            Tessellation::PlanarSquare {
                max_cells,
                aspect_ratio,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let (columns, rows) = flat::grid_size(max_cells, a, 1, (2, 2))?;
                let mesh = flat::square(columns, rows, a);
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Plane);
            }
            Tessellation::TorusHex {
                max_cells,
                aspect_ratio,
                jitter,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let jitter = check_jitter(jitter)?;
                let (columns, rows) = flat::grid_size(max_cells, a * sqrt_3 / 2.0, 2, (4, 4))?;
                let period = DVec2::new(2.0 * a, 2.0);
                let step = period / DVec2::new(columns as f64, rows as f64);
                let mesh = flat::hex(columns, rows, step, period, jitter, seed, lloyd(jitter))?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Torus);
            }
            Tessellation::RingHex {
                max_cells,
                width_ratio,
                overshoot,
                jitter,
            } => {
                let width_ratio = check_ratio("width_ratio", width_ratio)?;
                let y_limit = check_overshoot(overshoot)?;
                let jitter = check_jitter(jitter)?;
                // Regular hexagons: the width is (rows - 1) row steps, the circumference
                // `columns` column steps.
                let ratio = sqrt_3 / (2.0 * width_ratio);
                let (columns, rows) = flat::grid_size(max_cells, ratio, 1, (3, 2))?;
                let side = core::f64::consts::TAU / columns as f64;
                let y_regular = (rows - 1) as f64 * side * sqrt_3 / 4.0;
                // Below 1/sqrt(3) of the regular spacing the hexagonal triangles stop being
                // Delaunay; 0.6 keeps a margin.
                if y_limit < 0.6 * y_regular {
                    return Err(WorldgenError::InvalidParameter {
                        name: "width_ratio",
                        reason: "too wide for the ring to fit within 1 + overshoot",
                    });
                }
                let y_max = y_regular.min(y_limit);
                let step = DVec2::new(side, 2.0 * y_max / (rows - 1) as f64);
                let period = DVec2::new(core::f64::consts::TAU, 0.0);
                let mesh = flat::hex(columns, rows, step, period, jitter, seed, lloyd(jitter))?;
                return Self::from_flat(
                    progress,
                    tessellation,
                    mesh,
                    flat::Surface::Ring { y_max },
                );
            }
            Tessellation::VoronoiPlane {
                max_cells,
                aspect_ratio,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let half = DVec2::new(a, 1.0);
                let mesh = voronoi_flat(max_cells, half, DVec2::ZERO)?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Plane);
            }
            Tessellation::VoronoiTorus {
                max_cells,
                aspect_ratio,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let half = DVec2::new(a, 1.0);
                let mesh = voronoi_flat(max_cells, half, 2.0 * half)?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Torus);
            }
            Tessellation::VoronoiRing {
                max_cells,
                width_ratio,
                overshoot,
            } => {
                let y_regular = core::f64::consts::PI * check_ratio("width_ratio", width_ratio)?;
                let y_max = y_regular.min(check_overshoot(overshoot)?);
                let half = DVec2::new(core::f64::consts::PI, y_max);
                let period = DVec2::new(core::f64::consts::TAU, 0.0);
                let mesh = voronoi_flat(max_cells, half, period)?;
                return Self::from_flat(
                    progress,
                    tessellation,
                    mesh,
                    flat::Surface::Ring { y_max },
                );
            }
            Tessellation::WrapHex {
                max_cells,
                aspect_ratio,
                jitter,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let jitter = check_jitter(jitter)?;
                let (columns, rows) = flat::grid_size(max_cells, a * sqrt_3 / 2.0, 1, (3, 2))?;
                let step = DVec2::new(2.0 * a / columns as f64, 2.0 / (rows - 1) as f64);
                let period = DVec2::new(2.0 * a, 0.0);
                let mesh = flat::hex(columns, rows, step, period, jitter, seed, lloyd(jitter))?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Plane);
            }
            Tessellation::VoronoiWrap {
                max_cells,
                aspect_ratio,
            } => {
                let a = check_ratio("aspect_ratio", aspect_ratio)?;
                let half = DVec2::new(a, 1.0);
                let mesh = voronoi_flat(max_cells, half, DVec2::new(2.0 * a, 0.0))?;
                return Self::from_flat(progress, tessellation, mesh, flat::Surface::Plane);
            }
            Tessellation::Mesh => {
                return Err(WorldgenError::InvalidParameter {
                    name: "tessellation",
                    reason: "a custom mesh is built with from_mesh",
                });
            }
        };
        check_jitter(jitter)?;
        if max_cells < 12 {
            return Err(WorldgenError::InvalidParameter {
                name: "max_cells",
                reason: "a GoldbergSphere has at least 12 cells",
            });
        }
        let frequency = ((max_cells - 2) / 10).isqrt() as u128;
        // Six half-edges per cell must fit the u32 edge ids.
        if (10 * frequency * frequency + 2) * 6 > u128::from(u32::MAX) {
            return Err(WorldgenError::InvalidParameter {
                name: "max_cells",
                reason: "too many cells for u32 edge ids",
            });
        }
        let lloyd_iterations = lloyd_iterations.unwrap_or(0);
        let (points, triangles) =
            goldberg::generate(frequency as u32, f64::from(jitter), seed, lloyd_iterations);
        Self::from_sphere(progress, tessellation, dual::voronoi(points, &triangles)?)
    }

    /// Graph of a spherical mesh.
    fn from_sphere(
        progress: &mut Progress,
        tessellation: Tessellation,
        mesh: dual::Mesh,
    ) -> Result<Self, WorldgenError> {
        progress.step(BuildStep::Graph(GraphStep::Metrics));
        let dual::Mesh {
            points,
            corners: centers,
            polygon_offsets: cell_polygon_offsets,
            polygon_vertices: cell_polygon_vertices,
            edges: mesh_edges,
        } = mesh;
        let edges: Vec<_> = par::map(mesh_edges.len(), |k| {
            let e = mesh_edges[k];
            (
                VertexId::new(e[0] as usize),
                VertexId::new(e[1] as usize),
                (),
            )
        });
        let (topology, ids) = GraphBuilder::new()
            .with_vertices(vec![(); points.len()])
            .build_csr_undirected::<u32>(&edges)
            .map_err(|_| WorldgenError::InvalidParameter {
                name: "max_cells",
                reason: "too many cells",
            })?;
        drop(edges);

        let half_edges = 2 * mesh_edges.len();
        let mut edge_distance = vec![0.0; half_edges];
        let mut edge_shared_length = vec![0.0; half_edges];
        let mut edge_direction = vec![Vec3::ZERO; half_edges];
        let csr = topology.edges();
        // Computed per edge on its own, then written to both half-edges in order.
        let direction = |from: DVec3, to: DVec3| {
            let chord = to - from;
            (chord - from * from.dot(chord)).normalize().as_vec3()
        };
        // In chunks, so the metrics are never all held twice.
        for (chunk, ids) in mesh_edges.chunks(1 << 16).zip(ids.chunks(1 << 16)) {
            let metrics = par::map(chunk.len(), |k| {
                let [a, b, x, y] = chunk[k];
                let (p, q) = (points[a as usize], points[b as usize]);
                let distance = dual::arc(p, q) as f32;
                let side = dual::arc(centers[x as usize], centers[y as usize]) as f32;
                (distance, side, direction(p, q), direction(q, p))
            });
            for (&(distance, side, forward, backward), &id) in metrics.iter().zip(ids) {
                let twin = csr.twin(id).expect("the graph is undirected");
                for (e, direction) in [(id.id(), forward), (twin.id(), backward)] {
                    edge_distance[e] = distance;
                    edge_shared_length[e] = side;
                    edge_direction[e] = direction;
                }
            }
        }

        let n = points.len();
        // Computed per cell on its own; the first non-convex cell in order is the error.
        let cells = par::map(n, |i| {
            let p = points[i];
            let polygon = &cell_polygon_vertices
                [cell_polygon_offsets[i] as usize..cell_polygon_offsets[i + 1] as usize];
            let len = polygon.len();
            let convex = (0..len).all(|k| {
                let corner = |j: usize| centers[polygon[(k + j) % len] as usize];
                dual::is_counterclockwise(corner(0), corner(1), corner(2))
                    && dual::is_counterclockwise(p, corner(0), corner(1))
            });
            if !convex {
                return None;
            }
            let area = dual::area_and_centroid(p, polygon, &centers).0 as f32;
            let east = DVec3::Y.cross(p);
            let east = if east.length_squared() < 1e-12 {
                DVec3::X
            } else {
                east.normalize()
            };
            let lat = (libm::asin(p.y.clamp(-1.0, 1.0)) * core::f64::consts::FRAC_2_PI) as f32;
            Some((
                area,
                east.as_vec3(),
                p.cross(east).as_vec3(),
                p.as_vec3(),
                lat,
            ))
        });
        let mut cell_area = Vec::with_capacity(n);
        let mut cell_tangent_east = Vec::with_capacity(n);
        let mut cell_tangent_north = Vec::with_capacity(n);
        let mut cell_position = Vec::with_capacity(n);
        let mut cell_latitude = Vec::with_capacity(n);
        for cell in cells {
            let Some((area, east, north, pos, lat)) = cell else {
                return Err(WorldgenError::DegenerateMesh(
                    "a cell polygon is not convex",
                ));
            };
            cell_area.push(area);
            cell_tangent_east.push(east);
            cell_tangent_north.push(north);
            cell_position.push(pos);
            cell_latitude.push(lat);
        }

        let dual_vertices = par::map(centers.len(), |i| centers[i].as_vec3());
        let graph = Self {
            tessellation,
            latitudes: Latitudes::Surface,
            cell_count: n as u32,
            topology,
            edge_distance,
            edge_shared_length,
            edge_direction,
            cell_normal: cell_position.clone(),
            cell_latitude,
            cell_position,
            cell_tangent_east,
            cell_tangent_north,
            cell_area,
            cell_is_boundary: vec![false; n],
            dual_vertices,
            cell_polygon_offsets,
            cell_polygon_vertices,
        };
        graph.check()?;
        Ok(graph)
    }

    /// Graph of a flat grid embedded in `surface`, renumbered along a Z-order curve.
    fn from_flat(
        progress: &mut Progress,
        tessellation: Tessellation,
        mesh: flat::Flat,
        surface: flat::Surface,
    ) -> Result<Self, WorldgenError> {
        progress.step(BuildStep::Graph(GraphStep::Metrics));
        let mesh = flat::z_order(mesh);
        let edges: Vec<_> = par::map(mesh.edges.len(), |k| {
            let e = mesh.edges[k];
            (
                VertexId::new(e[0] as usize),
                VertexId::new(e[1] as usize),
                (),
            )
        });
        let (topology, ids) = GraphBuilder::new()
            .with_vertices(vec![(); mesh.points.len()])
            .build_csr_undirected::<u32>(&edges)
            .map_err(|_| WorldgenError::InvalidParameter {
                name: "max_cells",
                reason: "too many cells",
            })?;
        drop(edges);
        let offset = |from: DVec2, to: DVec2| flat::wrap(to - from, mesh.period);

        let half_edges = 2 * mesh.edges.len();
        let mut edge_distance = vec![0.0; half_edges];
        let mut edge_shared_length = vec![0.0; half_edges];
        let mut edge_direction = vec![Vec3::ZERO; half_edges];
        let csr = topology.edges();
        // Computed per edge on its own, from each end, then written to both half-edges in order.
        let from = |a: usize, b: usize| {
            let (p, (du, dv)) = (mesh.points[a], surface.axes(mesh.points[a]));
            let delta = offset(p, mesh.points[b]);
            let direction = (delta.x * du + delta.y * dv).normalize().as_vec3();
            (delta.length() as f32, direction)
        };
        // In chunks, so the metrics are never all held twice.
        for (chunk, ids) in mesh.edges.chunks(1 << 16).zip(ids.chunks(1 << 16)) {
            let metrics = par::map(chunk.len(), |k| {
                let [a, b, x, y] = chunk[k].map(|v| v as usize);
                let side = offset(mesh.corners[x], mesh.corners[y]).length() as f32;
                (side, from(a, b), from(b, a))
            });
            for (&(side, forward, backward), &id) in metrics.iter().zip(ids) {
                let twin = csr.twin(id).expect("the graph is undirected");
                for (e, (distance, direction)) in [(id.id(), forward), (twin.id(), backward)] {
                    edge_distance[e] = distance;
                    edge_shared_length[e] = side;
                    edge_direction[e] = direction;
                }
            }
        }

        let n = mesh.points.len();
        // Computed per cell on its own; the first non-convex cell in order is the error.
        let cells = par::map(n, |i| {
            let p = mesh.points[i];
            let polygon = &mesh.polygon_vertices
                [mesh.polygon_offsets[i] as usize..mesh.polygon_offsets[i + 1] as usize];
            let corner = |k: usize| offset(p, mesh.corners[polygon[k % polygon.len()] as usize]);
            // Border points can lie on their own polygon, so only the corners turn strictly.
            let convex = (0..polygon.len()).all(|k| {
                let (a, b, c) = (corner(k), corner(k + 1), corner(k + 2));
                (b - a).perp_dot(c - b) > 0.0 && a.perp_dot(b) >= 0.0
            });
            if !convex {
                return None;
            }
            let (east, north) = surface.basis(p);
            Some((
                flat::area_and_centroid(&mesh, i).0 as f32,
                east.cross(north).as_vec3(),
                east.as_vec3(),
                north.as_vec3(),
                surface.position(p).as_vec3(),
                surface.latitude(p) as f32,
            ))
        });
        let mut cell_area = Vec::with_capacity(n);
        let mut cell_normal = Vec::with_capacity(n);
        let mut cell_tangent_east = Vec::with_capacity(n);
        let mut cell_tangent_north = Vec::with_capacity(n);
        let mut cell_position = Vec::with_capacity(n);
        let mut cell_latitude = Vec::with_capacity(n);
        for cell in cells {
            let Some((area, normal, east, north, pos, lat)) = cell else {
                return Err(WorldgenError::DegenerateMesh(
                    "a cell polygon is not convex",
                ));
            };
            cell_area.push(area);
            cell_normal.push(normal);
            cell_tangent_east.push(east);
            cell_tangent_north.push(north);
            cell_position.push(pos);
            cell_latitude.push(lat);
        }

        let dual_vertices = par::map(mesh.corners.len(), |i| {
            surface.position(mesh.corners[i]).as_vec3()
        });
        let graph = Self {
            tessellation,
            latitudes: Latitudes::Surface,
            cell_count: n as u32,
            topology,
            edge_distance,
            edge_shared_length,
            edge_direction,
            cell_position,
            cell_normal,
            cell_tangent_east,
            cell_tangent_north,
            cell_area,
            cell_latitude,
            cell_is_boundary: mesh.boundary,
            dual_vertices,
            cell_polygon_offsets: mesh.polygon_offsets,
            cell_polygon_vertices: mesh.polygon_vertices,
        };
        graph.check()?;
        Ok(graph)
    }

    /// Checks array lengths, indices, finite values and the strict positivity of areas,
    /// distances and sides.
    fn check(&self) -> Result<(), WorldgenError> {
        let n = self.cell_count as usize;
        let half_edges = self.topology.edges().all().count();
        let check_chunks = |len: usize, f: &(dyn Fn(usize, usize) -> bool + Sync)| -> bool {
            const CHUNK: usize = 16_384;
            par::map(len.div_ceil(CHUNK), |c| {
                let start = c * CHUNK;
                let end = (start + CHUNK).min(len);
                f(start, end)
            })
            .into_iter()
            .all(|ok| ok)
        };
        let dual_len = self.dual_vertices.len();
        let lengths_match = self.topology.len() == n
            && [
                self.cell_position.len(),
                self.cell_normal.len(),
                self.cell_tangent_east.len(),
                self.cell_tangent_north.len(),
            ]
            .iter()
            .chain(&[
                self.cell_area.len(),
                self.cell_latitude.len(),
                self.cell_is_boundary.len(),
            ])
            .all(|&len| len == n)
            && self.edge_distance.len() == half_edges
            && self.edge_shared_length.len() == half_edges
            && self.edge_direction.len() == half_edges
            && self.cell_polygon_offsets.len() == n + 1
            && self.cell_polygon_offsets.first() == Some(&0)
            && self.cell_polygon_offsets.last().map(|&o| o as usize)
                == Some(self.cell_polygon_vertices.len())
            && check_chunks(n, &|s, e| {
                self.cell_polygon_offsets[s..=e]
                    .windows(2)
                    .all(|w| w[0] <= w[1])
            })
            && check_chunks(self.cell_polygon_vertices.len(), &|s, e| {
                self.cell_polygon_vertices[s..e]
                    .iter()
                    .all(|&v| (v as usize) < dual_len)
            });
        if !lengths_match {
            return Err(WorldgenError::DegenerateMesh(
                "array lengths or indices do not match",
            ));
        }
        let finite_vec3 = |field: &[Vec3]| {
            check_chunks(field.len(), &|s, e| {
                field[s..e].iter().all(|v| v.is_finite())
            })
        };
        let finite = finite_vec3(&self.edge_direction)
            && finite_vec3(&self.cell_position)
            && finite_vec3(&self.cell_normal)
            && finite_vec3(&self.cell_tangent_east)
            && finite_vec3(&self.cell_tangent_north)
            && finite_vec3(&self.dual_vertices)
            && check_chunks(self.cell_latitude.len(), &|s, e| {
                self.cell_latitude[s..e].iter().all(|l| l.is_finite())
            });
        if !finite {
            return Err(WorldgenError::DegenerateMesh("a value is not finite"));
        }
        if !check_chunks(self.cell_area.len(), &|s, e| {
            self.cell_area[s..e]
                .iter()
                .all(|&a| a > 0.0 && a.is_finite())
        }) {
            return Err(WorldgenError::DegenerateMesh(
                "a cell has a non-positive area",
            ));
        }
        if !check_chunks(self.edge_distance.len(), &|s, e| {
            self.edge_distance[s..e]
                .iter()
                .all(|&d| d > 0.0 && d.is_finite())
        }) {
            return Err(WorldgenError::DegenerateMesh(
                "two neighbors have a non-positive distance",
            ));
        }
        if !check_chunks(self.edge_shared_length.len(), &|s, e| {
            self.edge_shared_length[s..e]
                .iter()
                .all(|&l| l > 0.0 && l.is_finite())
        }) {
            return Err(WorldgenError::DegenerateMesh(
                "two neighbors share a degenerate side",
            ));
        }
        Ok(())
    }

    /// Sign of the basis of `cell` in the frame of planar plate velocities: the torus flips its
    /// basis where `north.y = -1`, while a plate keeps one velocity.
    pub(crate) fn plate_frame(&self, cell: CellId) -> f32 {
        match self.tessellation {
            Tessellation::Mesh => 1.0,
            _ => self.cell_tangent_north[cell.0 as usize].y,
        }
    }

    /// The tessellation the graph was built from, [`Tessellation::Mesh`] for a custom mesh.
    pub fn tessellation(&self) -> Tessellation {
        self.tessellation
    }

    /// How the latitudes of the cells were assigned.
    pub fn latitudes(&self) -> Latitudes {
        self.latitudes
    }

    /// Number of cells.
    pub fn cell_count(&self) -> u32 {
        self.cell_count
    }

    /// Adjacency: vertex `i` is `CellId(i)`, each half-edge key is its [`EdgeId`] and
    /// `AdjCsr::twin` gives the reverse half-edge.
    pub fn topology(&self) -> &Graph<(), AdjCsr> {
        &self.topology
    }

    /// Half-edges leaving `cell`, with the neighbor they reach.
    pub fn neighbors(&self, cell: CellId) -> impl Iterator<Item = (EdgeId, CellId)> + '_ {
        self.topology
            .edges()
            .of(VertexId::new(cell.0 as usize))
            .map(|edge| (edge.key, CellId(edge.to.id() as u32)))
    }

    /// Geodesic/metric distance between the generators of i and j (d_ij > 0); on a custom mesh,
    /// the length of the straight line between them.
    pub fn edge_distance(&self) -> &[f32] {
        &self.edge_distance
    }

    /// Length of the polygon side shared by i and j (l_ij > 0).
    pub fn edge_shared_length(&self) -> &[f32] {
        &self.edge_shared_length
    }

    /// Unit direction from i to j in the tangent plane of i, seam-aware (û_ij).
    pub fn edge_direction(&self) -> &[Vec3] {
        &self.edge_direction
    }

    /// Position of each generator in the embedding space of the topology.
    pub fn cell_position(&self) -> &[Vec3] {
        &self.cell_position
    }

    /// Unit surface normal of each cell, `east x north`: outward on the sphere, `+Z` on the
    /// flat maps and torus, towards the axis on the ring, and on a custom mesh towards the side its
    /// polygon is counterclockwise from.
    pub fn cell_normal(&self) -> &[Vec3] {
        &self.cell_normal
    }

    /// Local tangent unit vector pointing East.
    pub fn cell_tangent_east(&self) -> &[Vec3] {
        &self.cell_tangent_east
    }

    /// Local tangent unit vector pointing North.
    pub fn cell_tangent_north(&self) -> &[Vec3] {
        &self.cell_tangent_north
    }

    /// Surface area of each cell (A_i > 0).
    pub fn cell_area(&self) -> &[f32] {
        &self.cell_area
    }

    /// Latitude in [-1.0 (South Pole), +1.0 (North Pole)], as assigned by [`Latitudes`].
    pub fn cell_latitude(&self) -> &[f32] {
        &self.cell_latitude
    }

    /// True for cells on the outer border of a non-closed topology.
    pub fn cell_is_boundary(&self) -> &[bool] {
        &self.cell_is_boundary
    }

    /// Corners of the cell polygons. On the torus and on flat maps that wrap they are wrapped
    /// into the domain, so a polygon across a seam needs its corners unwrapped around its cell position.
    pub fn dual_vertices(&self) -> &[Vec3] {
        &self.dual_vertices
    }

    /// Indices into [`dual_vertices`](Self::dual_vertices) of the polygon of `cell`, ordered
    /// counterclockwise with respect to its normal.
    pub fn cell_polygon(&self, cell: CellId) -> &[u32] {
        let i = cell.0 as usize;
        let range =
            self.cell_polygon_offsets[i] as usize..self.cell_polygon_offsets[i + 1] as usize;
        &self.cell_polygon_vertices[range]
    }
}
