# Technical Specification: Multi-Topology Planet Generation Library

> **Instructions for the LLM:** This document is the architectural, mathematical and operational specification of `world-builder`: a pure, deterministic and fast Rust library, independent of any rendering or game engine, that generates worlds on multiple spatial topologies — regular, perturbed or fully irregular — through a single pipeline on a metric graph.

## 1. Vision and Architectural Principles

The goal is a standalone Rust crate, `world-builder`, that generates complete planets and worlds — from the geometric tessellation up to tectonics, elevation, climate, ocean currents, hydrology, biomes and geographic regions — supporting different topologies and degrees of organicity through a single implementation of the geophysical algorithms. Game-specific logic (resources, sites, spawn points) stays out of the library: it offers generic helpers on the graph, and every consumer applies its own rules.

### Design Pillars

1. **Metric Graph Abstraction (`WorldGraph`):** The simulation algorithms must never assume a 2D Cartesian grid, a regular hexagonal grid or a sphere. They work only on an undirected graph (represented as symmetric directed edges) enriched with precomputed metric and differential properties (areas $A_i$, distances $d_{ij}$, shared side lengths $l_{ij}$, edge directions $\hat{u}_{ij}$). The adjacency and the generic graph algorithms (Dijkstra, BFS, connected components, ...) come from the `bergraph` library (§7); `world-builder` adds the geometry and the geophysics on top of it.

2. **Typed Topological Presets (`Tessellation`):** To avoid geometrically impossible combinations (e.g. a sphere tessellated only with hexagons violates the Euler characteristic $\chi = V - E + F = 2$), the user selects a valid structural preset bounded by a maximum number of cells (`max_cells`), choosing between:
   * **Regular or Perturbed (*Jittered*) Grids:** fixed combinatorial topology, with the option to randomly perturb the centers (`jitter`) to break the checkerboard effect while keeping cells nearly uniform.
   * **Free Tessellations (*Irregular Voronoi / Blue Noise*):** no underlying lattice; the centers are stratified on a grid (one uniform point in the middle 60% of each grid cell) and relaxed with Lloyd's algorithm, producing fully organic convex polygonal cells.

3. **Data-Oriented Layout (SoA - Structure of Arrays):** All cell and edge fields are stored in contiguous vectors (`Vec<T>`) indexed by `CellId(u32)` and `EdgeId::id()` (`bergraph`'s dense `u32` edge id) to maximize CPU cache locality, enable deterministic parallelism and reduce the memory footprint.

4. **Vector Transport on Manifolds (Tangent Frames):** To simulate winds, ocean currents and plate drift uniformly on spheres, planes, tori and rings, every cell exposes a local orthonormal tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.

5. **Bit-for-Bit Determinism:** Given the same `seed` and configuration, the library must produce exactly the same result on every platform (Windows, Linux, macOS, WASM), with or without parallelism. This requires the rules of §6.4.

6. **Speed and Optional Parallelism:** Generation must be fast on a single thread and scale on multiple threads through the `parallel` Cargo feature (`rayon`), on by default and with as many threads as the system makes available (one on WASM), without changing the output. GPU computation is a non-goal: the heaviest steps (Priority-Flood, Dijkstra, topological sorts) are sequential and irregular, the per-cell work is too light to pay for the data transfer, and GPU floating point results differ between vendors and drivers, which would break determinism.

## 2. Data Contracts and Rust API

The crate must expose an ergonomic API based on the Builder pattern, separating the construction of the topology from the physical simulation. The structs below show the data layout: in the implementation the fields of `WorldGraph` are private and exposed through read-only accessors, so that consumers cannot break its invariants.

```rust
use bergraph::{Graph, graph_edges::AdjCsr};
use glam::Vec3; // with glam's "serde" feature
use serde::{Deserialize, Serialize};

/// Dense identifier of a cell (node of the dual graph).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Dense identifier of an oriented half-edge (i -> j): its id in the `bergraph` CSR.
pub type EdgeId = bergraph::EdgeId<u32>;

/// Recommended jitter: builds a Delaunay mesh up to a million cells; from ≈ 0.15 some triangles flip.
pub const DEFAULT_JITTER: f32 = 0.1;

/// Geometrically valid topological presets (regular, jittered and free Voronoi).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum Tessellation {
    // --- Regular / Jittered Grids ---
    /// Goldberg polyhedron on a sphere: hexagons + 12 pentagons.
    /// `jitter` in [0.0, 0.5) perturbs the generators before the dual extraction (see §3.1).
    GoldbergSphere { max_cells: usize, jitter: f32 },
    /// Projected/relaxed spherical cube: quadrilateral cells + 8 vertices of valence 3.
    QuadSphere { max_cells: usize },
    /// Finite planar hexagonal grid with open borders and optional jitter in [0.0, 0.5).
    PlanarHex { max_cells: usize, aspect_ratio: f32, jitter: f32 },
    /// Finite 4-connected planar square grid with open borders.
    PlanarSquare { max_cells: usize, aspect_ratio: f32 },
    /// Hexagonal grid periodic on both axes (toroidal topology).
    TorusHex { max_cells: usize, aspect_ratio: f32, jitter: f32 },
    /// Cylindrical topology (Ringworld): periodic on the longitudinal axis, closed at the borders.
    RingHex { max_cells: usize, width_ratio: f32, overshoot: f32, jitter: f32 },

    // --- Free Tessellations (Blue Noise + Voronoi Dual) ---
    /// Sphere tessellated with Blue Noise sampling + Lloyd relaxation + spherical Voronoi.
    VoronoiSphere { max_cells: usize },
    /// Finite plane tessellated with stratified sampling + planar Voronoi.
    VoronoiPlane { max_cells: usize, aspect_ratio: f32 },
    /// Two-dimensional torus tessellated with periodic stratified sampling + Voronoi.
    VoronoiTorus { max_cells: usize, aspect_ratio: f32 },
    /// Cylindrical ring tessellated with stratified sampling periodic in longitude.
    VoronoiRing { max_cells: usize, width_ratio: f32, overshoot: f32 },
}

/// Metric and geometric graph of the world surface (SoA + CSR layout).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorldGraph {
    tessellation: Tessellation,
    cell_count: u32,

    // --- Adjacency: bergraph graph with Compressed Sparse Row storage ---
    /// Vertex i is cell `CellId(i)`; bergraph's vertex filters receive its `VertexId`, equal to the
    /// cell index, so they read the SoA fields below. Every half-edge (i -> j) carries its `EdgeId` as the key of bergraph's
    /// edge views, indexing the edge fields below, and `AdjCsr::twin` gives its twin (j -> i).
    topology: Graph<(), AdjCsr>,

    // --- Edge Metric Properties ---
    /// Geodesic/metric distance between the generators of i and j (d_ij > 0).
    edge_distance: Vec<f32>,
    /// Length of the polygon side shared by i and j (l_ij > 0).
    edge_shared_length: Vec<f32>,
    /// Unit direction from i to j in the tangent plane of i, seam-aware (û_ij).
    edge_direction: Vec<Vec3>,

    // --- Cell Geometric and Differential Properties ---
    /// Position of the generator in the embedding space of the topology (see §3).
    cell_position: Vec<Vec3>,
    /// Outward unit surface normal.
    cell_normal: Vec<Vec3>,
    /// Local tangent unit vector pointing East (orthogonal to cell_normal).
    cell_tangent_east: Vec<Vec3>,
    /// Local tangent unit vector pointing North (orthogonal to cell_normal and cell_tangent_east).
    cell_tangent_north: Vec<Vec3>,
    /// Surface area of the cell (A_i > 0).
    cell_area: Vec<f32>,
    /// Physical latitude normalized in [-1.0 (South Pole), +1.0 (North Pole)].
    cell_latitude: Vec<f32>,
    /// True if the cell lies on the outer border of a non-closed topology.
    cell_is_boundary: Vec<bool>,

    // --- Dual Geometry for Rendering (Cell Polygons) ---
    /// 3D vertices of the dual polygons (cell corners).
    dual_vertices: Vec<Vec3>,
    /// Offset in `cell_polygon_vertices` for every cell (length: cell_count + 1).
    cell_polygon_offsets: Vec<u32>,
    /// Indices into `dual_vertices`, ordered counterclockwise with respect to `cell_normal`.
    cell_polygon_vertices: Vec<u32>,
}

/// Complete output of the planet generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneratedWorld {
    pub seed: u64,
    pub graph: WorldGraph,
    pub tectonics: TectonicsLayer,
    pub elevation: ElevationLayer,
    pub climate: ClimateLayer,
    pub hydrology: HydrologyLayer,
    pub biomes: BiomeLayer,
    pub regions: RegionLayer,
}
```

`WorldgenConfig` is a plain Rust struct with sensible defaults, deriving `Serialize`/`Deserialize` so that consumers can load it from any format they choose; the library does not read configuration files.

### Builder Signature

```rust
pub struct PlanetBuilder {
    seed: u64,
    tessellation: Tessellation,
    config: WorldgenConfig,
    lloyd_iterations: Option<u32>,
}

impl PlanetBuilder {
    pub fn new(tessellation: Tessellation, seed: u64) -> Self;
    pub fn with_config(mut self, config: WorldgenConfig) -> Self;
    /// Overrides the number of Lloyd relaxation iterations
    /// (default: 0 for regular grids, 1 for jittered, 2 for `VoronoiSphere`,
    /// 3 for the flat Voronoi ones).
    pub fn with_lloyd_relaxation(mut self, iterations: u32) -> Self;
    /// Validates the parameters and the mesh invariants: out-of-range values and degenerate
    /// meshes return an error instead of a broken world.
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError>;
    /// `build`, calling `on_event` as each step of each stage starts: a `BuildEvent` with the
    /// stage and step (nested enums) and their 1-based position and count, known from the
    /// configuration before the build.
    pub fn build_with_progress(self, on_event: impl FnMut(BuildEvent))
        -> Result<GeneratedWorld, WorldgenError>;
}
```

`PlanetBuilder` and `GeneratedWorld` are `Send`, so several worlds can also be generated at the same time on different threads.

## 3. Mathematical Specification of the Topologies

Every `Tessellation` variant must implement a deterministic constructor that fills `WorldGraph` according to the following mathematical definitions. In the planar and toroidal presets $a$ is `aspect_ratio`; the geodesic distance on the sphere uses $\operatorname{atan2}(\Vert\vec{p}_i \times \vec{p}_j\Vert, \vec{p}_i \cdot \vec{p}_j)$, which stays accurate for close points, unlike $\arccos(\vec{p}_i \cdot \vec{p}_j)$.

| Preset | Cell Count ($N$) | Embedding & Position | Distance $d_{ij}$ and Borders | Latitude $\phi_i \in [-1, 1]$ | Tangent Basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`GoldbergSphere`** | $N = 10 \cdot f^2 + 2$ with $f \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of an icosahedron subdivided at frequency $f$, with optional jitter) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | $\vec{e}_{\text{east}} = \text{norm}(\vec{y} \times \vec{n}_i)$, $\vec{e}_{\text{north}} = \vec{n}_i \times \vec{e}_{\text{east}}$ (with a fallback at the poles) |
| **`QuadSphere`** | $N = 6 \cdot s^2$ with $s \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (cube with $s \times s$ cells per face, projected with an equi-angular mapping) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`PlanarHex`** | Grid $W \times H \le \text{max\_cells}$ with nearly regular hexagons filling the domain, so $W/H \approx a \sqrt{3}/2$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (offset axial coordinates + optional jitter) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ (or $\vert p_{i,y}\vert$ if configured as a hemisphere) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`PlanarSquare`** | Grid $W \times H \le \text{max\_cells}$ with $W/H \approx a$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (4-connected) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`TorusHex`** | Periodic hexagonal grid $W \times H \le \text{max\_cells}$ ($W, H$ even) with nearly regular hexagons filling the domain, so $W/H \approx a \sqrt{3}/2$ | Parametric coordinates $(u, v) \in [-a, a] \times [-1, 1]$ wrapping on both axes + optional jitter | Euclidean distance on the domain with minimum image ($\Delta u_{\text{wrap}}, \Delta v_{\text{wrap}}$); no borders | $\phi_i = \cos(\pi \cdot v_i)$ (cyclic, continuous, seamless) | With $s = \operatorname{sgn}(\sin(\pi v_i))$: $\vec{e}_{\text{east}} = (-s, 0, 0)$, $\vec{e}_{\text{north}} = (0, -s, 0)$, $\vec{n}_i = (0, 0, 1)$ (fallback where $s = 0$, as at the sphere poles) |
| **`RingHex`** | Hexagonal cylinder $W \times H \le \text{max\_cells}$ with $H/W \approx \text{width\_ratio}$ | Cylinder of radius $1$: $(\cos\theta, y, \sin\theta)$ with regular hexagons, so $y_{\max} \approx \pi \cdot \text{width\_ratio}$; when that exceeds $1 + \text{overshoot}$ the rows are squashed to $y_{\max} = 1 + \text{overshoot}$, down to 0.6 of the regular row spacing (wider rings are rejected, since the hexagonal triangles stop being Delaunay below $1/\sqrt{3}$) + optional jitter | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |
| **`VoronoiSphere`** | $N \approx \text{max\_cells}$ points sampled with spherical Blue Noise | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of a spherical Delaunay triangulation, valence typically $k \in [4, 9]$) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`VoronoiPlane`** | $N \approx \text{max\_cells}$ points stratified in $[-a, a] \times [-1, 1]$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (Voronoi polygons clipped to the rectangle) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; cells clipped on the perimeter with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiTorus`** | $N \approx \text{max\_cells}$ points stratified periodically on $[-a, a] \times [-1, 1]$ | Parametric coordinates $(u, v) \in [-a, a] \times [-1, 1]$ wrapping periodically on both axes | Euclidean distance with minimum image; no borders | $\phi_i = \cos(\pi \cdot v_i)$ | Same as `TorusHex` |
| **`VoronoiRing`** | $N \approx \text{max\_cells}$ points stratified periodically in $\theta$ | Cylinder of radius $1$: $(\cos\theta, y, \sin\theta)$, with $y_{\max} = \min(\pi \cdot \text{width\_ratio}, 1 + \text{overshoot})$ (free cells are cut, not squashed, past the overshoot) | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |

On the torus the north vector flips across the bands $v = 0$ and $v = \pm 1$, where the latitude has its maximum and minimum: this keeps "north" pointing towards increasing $\phi_i$ everywhere, as walking through a pole does on a sphere.

### 3.1 Voronoi Dual Construction, Jitter and Circumcenters

To support both the `jitter > 0` presets and the `Voronoi*` topologies without distorting the physical computations, Stage 1 must respect these geometric constraints:

1. **User-Controlled Perturbation (*Jitter*):** In the regular presets `jitter` is set by the user in $[0.0, 0.5)$; values outside the range are rejected by `build()`. Every initial generator point $\vec{g}_i$ is moved deterministically (with a PRNG seeded from `seed`, drawn in generator order) along the local tangent plane by a random vector of magnitude $\le \text{jitter} \cdot \bar{d}$ (and projected back onto $S^2$ or the cylinder for the sphere and the ring). Since the combinatorial topology stays fixed, the triangles must stay Delaunay, but the more cells there are, the more likely it is that some pair of adjacent triangles flips: on the `GoldbergSphere`, `jitter = 0.15` already flips some on a million cells, while 0.12 does not. The recommended value is `DEFAULT_JITTER` (0.1); above it the documentation warns that the mesh can become unstable, and `build()` returns `WorldgenError::DegenerateMesh` when the invariants of §6.2 fail, instead of a broken world.
2. **Blue Noise Sampling for Free Topologies (`Voronoi*`):** Generating points with pure uniform *white noise* is **forbidden**, because it produces extremely acute triangles (*sliver triangles*) with null or inverted dual sides. The initial points must be generated with **stratified sampling** on the plane (one uniform point in the middle 60% of each cell of a grid of about $N$ cells, so no two points cluster beyond neighboring cells; the open borders get points about $0.75 \sqrt{\frac{A_{\text{tot}}}{N}}$ apart) or with a perturbed Fibonacci lattice on the sphere, followed by **one Lloyd relaxation iteration** (the starting points are already even enough that one step gives the area spread more steps gave from uniform cells).
3. **Mandatory Circumcenters (Voronoi Orthogonality):** In tessellations with `jitter > 0` or `Voronoi*`, the vertices of the dual polygons (`dual_vertices`) **must be the circumcenters** (not the barycenters) of the Delaunay triangles (spherical circumcenters $\text{norm}((\vec{p}_b - \vec{p}_a) \times (\vec{p}_c - \vec{p}_a))$ on the sphere, with the triangle oriented counterclockwise). Circumcenters guarantee that the segment joining two adjacent generators is perpendicular to the shared polygon side $l_{ij}$ ($\vec{p}_j - \vec{p}_i \perp \vec{e}_{\text{dual}}$), a condition required for the finite volume accuracy of hydrology and climate diffusion.
4. **Triangulation Algorithms per Manifold:**
   * **Flat `Voronoi*` topologies:** The generators are stratified one per cell of a grid, so the first triangulation comes from the grid itself: each quad of neighboring grid points is split along its Delaunay diagonal, the strips between the grid and the open borders are zipped by the position of their points along the border, and Lawson flips make the whole Delaunay; the triangles are then sorted in the canonical order of the fallback below, used only if the flips fail, so both give the same mesh.
   * **`VoronoiPlane`:** Direct triangulation in $\mathbb{R}^2$ with the `delaunator` crate and clipping of the Voronoi polygons along the borders of the domain.
   * **`VoronoiTorus` / `VoronoiRing`:** Periodic replication of the generator points in a $3 \times 3$ window (for the torus) or $3 \times 1$ along the longitudinal axis (for the ring), triangulation with `delaunator` and extraction of only the triangles/edges incident to the points of the central copy, mapping the replicas back to their original `CellId` and dropping duplicate triangles.
   * **`VoronoiSphere`:** The spherical Delaunay triangulation is the convex hull of the points. It is computed by stereographic projection **from one of the generators** $\vec{g}_0$ onto $\mathbb{R}^2$ (in `f64`), planar triangulation of the other points with `delaunator`, and closure of the convex hull of the projection by connecting all its vertices to $\vec{g}_0$. Projecting from a generator makes the closing fan Delaunay; projecting from an arbitrary pole would not.

## 4. Complete Generation Pipeline (7 Stages)

### Stage 1: Graph Construction and Spatial Optimization

* **Regular, Jittered and Voronoi Tessellation (`graph/icosphere.rs`, `graph/dual.rs`, `graph/goldberg.rs`):** Construction of the primal and dual mesh according to the chosen `Tessellation` preset, computing areas $A_i$, distances $d_{ij}$, shared side lengths $l_{ij}$ and edge directions $\hat{u}_{ij}$ from the circumcenters. The construction runs in `f64` and stores the results in `f32` (§6.6).
* **Lloyd Relaxation (`graph/goldberg.rs`):** $k$ iterations of *Lloyd relaxation* (moving each generator to the weighted centroid of its Voronoi polygon and projecting it back onto the manifold, wrapping on periodic topologies) to even out the areas $A_i$, both around the 12 pentagons of the `GoldbergSphere` and in the free `Voronoi*` meshes; by default one on the jittered flat grids and the `Voronoi*` meshes and none on the `GoldbergSphere`, where it costs a fifth of the graph build for an area spread (coefficient of variation) of 0.049 instead of 0.061.
* **Cache-Friendly Ordering (`graph/goldberg.rs`):** Reordering of the `CellId`s along a space-filling curve (e.g. *Morton Z-order* or local BFS) before freezing the `WorldGraph`, so that topologically close cells are contiguous in RAM.

### Stage 2: Plate Tectonics (`tectonics/`)

* **Crust and Partitioning (`partition.rs`):** The crust is per cell, not per plate, as in Viitanen's model: a fractal noise field, thresholded at the area quantile that leaves `continental_fraction` of the surface continental, gives the continents independently of the plates, so coastlines do not follow plate margins. Plates grow from $P$ random seeds with a multi-source Dijkstra whose edge cost is $d_{ij}$ perturbed by coherent noise (jagged margins) and divided by a random growth weight per plate (uneven sizes); since the cost depends on the growing plate, this Dijkstra is written here rather than taken from `bergraph`.
* **Kinematics (`mod.rs`):** Assignment to each plate of a rigid motion, its general direction only (plates are not moved):
  * On spherical topologies: Euler axis $\vec{\omega}_p$ and angular velocity; local velocity $\vec{v}_i = \vec{\omega}_p \times \vec{p}_i$.
  * On planar/periodic topologies: 2D velocity vector $\vec{v}_p$ expressed in the tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$; on the torus in the unflipped basis $(+u, +v)$, since the local one flips across $v = 0$ and $v = \pm 1$ and would reverse a plate straddling those bands.
* **Margins and Uplift (`boundaries.rs`, `uplift.rs`):** Each pair of plates is classified once, from the relative velocity at the centroids of its margin cells on each side: convergent or divergent when the share of that velocity along the direction between the centroids exceeds `transform_threshold`, transform otherwise; its strength grows with the relative speed. Along the margin the landform depends on the crust of the two sides: continent against continent raises a wide collision range on both sides; oceanic against continental makes a trench on the oceanic side and a volcanic range inland on the continental side; oceanic against oceanic makes the side diving faster towards the margin subduct (trench) and the other raise an island arc; divergent oceanic crust raises a mid-ocean ridge, divergent continental crust sinks into a rift valley; transform margins add no relief. Each landform decays with the geodesic distance from its margin cells (Gaussian, or exponential for ridges), measured only inside the same plate, with widths and offsets in planet radii.

### Stage 3: Elevation Field and Oceans (`elevation/`)

* **Field Composition (`field.rs`):** Continental freeboard sloping over a shelf across the edge of the continental crust, plus the tectonic uplift, plus ranges along the active continental margins, plus fBm noise damped where the uplift is strong. Since the crust is per cell and independent of the plates, plate margins rarely follow the coasts; an active margin is the edge of the continental crust where its plate moves it towards the ocean (the cosine between the plate velocity and the direction out of the continent above a threshold), and gets a Gaussian range at a geodesic distance inland (measured over the continental crust, up to four widths past the range), added only to cells above the sea level of the field without the ranges; relaxation then spreads them onto part of the shelf, so the coastline shifts by a few percent of the land while the area quantile keeps the land area, so continents get coastal ranges on their leading edge and lowland basins behind them, while trailing edges stay passive; relaxation towards the neighbor mean weighted by $l_{ij} / d_{ij}$; extra high-frequency noise on the highest and lowest area fractions only.
* **Sea Level and Normalization (`mod.rs`, `ocean.rs`):** Sea level found as a quantile on the cumulative area $\sum A_i$, to match exactly `ocean_ratio`; elevations normalized to $(0, 1]$ above it and $[-1, 0]$ below, clipping a small area fraction of outliers at each end. Cells below sea level are ocean when connected, below sea level, to oceanic crust, in a connected sea holding at least `min_ocean_fraction` of the sea area (the largest sea and every sea reaching the edge of a plane or a ring, which goes on beyond the map, always count, so planes and tori may have several oceans); smaller enclosed seas and the other submerged cells are inland depressions left to hydrology.
* **Fluvial Erosion (`erosion.rs`):** Stream power erosion of the normalized land towards its steady state with the relief as uplift: each iteration takes the receivers (a Priority-Flood from the submerged cells on the first one, the lowest neighbor afterwards, when the land has no depressions left), accumulates the drained area $A_i$ and solves $h_i \leftarrow (h_i + \Delta t\,U_i + f_i h_r)/(1 + f_i)$ with $f_i = \Delta t\,A^{0.5} \bar d / d_{ir}$ and a time step $\Delta t = 2$ (the implicit solve is stable at any step, so `erosion_iterations` defaults to 5), receivers first (implicit, Braun and Willett 2013). The uplift $U_i$ is the original height times seeded per-cell white noise, which the erosion amplifies into branching valleys. The eroded heights only give the drainage network: along it a valley is carved into the original land, $h_i \leftarrow \max(h_i - c\,h_i^2 \ln(A_i / A_0), 0.3\,h_i)$ for $A_i > A_0$ ($c$ = `valley_depth`, $A_0$ four mean cell areas), never below the carved receiver unless the cell already was, so ranges are dissected and lowlands barely touched. Then `sediment_passes` passes move sediment down the network, donors first: the load a cell can carry is `sediment_capacity` $\sqrt{A_i}$ times the slope to its receiver; below it the cell erodes half of the gap (never below its receiver), above it deposits half of the excess (never above its lowest donor), so the eroded ranges fill the lowland valleys. Lake outlets (cells with a lower donor) are left alone and sediment reaching a depression stays there, so no depression appears or drains and the coastline and the ocean mask do not change.

### Stage 4: Climate and Circulation (`climate/`)

* **Seasonality and Insolation (`season.rs`):** Annual mean insolation from the intrinsic latitude $\phi_i$ and the configured axial tilt (second-order Legendre fit), and the seasonal range from the difference between the daily insolation at the two solstices, damped over the ocean and, in proportion to the marine air reaching them, over the coasts.
* **Winds and Ocean Currents (`wind.rs`, `current.rs`):** Planetary wind belts (trade winds, westerlies, polar easterlies) along $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$, with smooth transitions that turn the wind poleward across each band boundary, then deflected away from higher neighbors and towards lower ones, and modulated by the land-sea thermal gradients: the wind turns towards warmer surface by the gradient of the temperature left after removing latitude, noise and altitude, taken from the sea surface temperatures carried by the currents with land at its sea-level temperature, without a first air pass, by at most 30°. The hemisphere is the sign of $\phi_i$, so the belts are defined on every topology, not only on spheres. Surface ocean circulation (`current.rs`) on ocean cells: the prevailing wind (before the thermal turn, so the sea temperatures that turn the wind are final) turned by the Ekman angle (right in the northern hemisphere, left in the southern), with the component flowing into land removed so currents run along the continental margins.
* **Temperature and Humidity (`temperature.rs`, `humidity.rs`):** Sea-level temperature from latitude plus fractal noise; the sea surface is carried by the currents while it relaxes to the local temperature; marine air carried inland by the wind pulls the coasts towards the sea temperature; altitude lapse rate on land. Humidity is the steady state of an upwind finite volume advection along the oriented edges, with the flux through the shared side $l_{ij}$: over the ocean the air moves towards its temperature-dependent capacity (evaporation), over land it rains out with distance, rains more where the wind climbs (orographic precipitation, rain shadow behind the crests) and condenses above capacity, and takes back `land_recycling` of the rain it drops (evapotranspiration, about 60% of the rain on land on Earth), which carries moisture into the continental interiors. The output includes the precipitation field and the evaporation field (actual over the ocean, potential evaporation of open water elsewhere) used by Stage 5.
* **Coarse Solver (`coarse.rs`):** Winds, currents, temperatures and the moisture cycle are smooth at the scale of the planet, so a graph with at least twice `solver_cells` solves them on a graph of the same tessellation with `solver_cells` cells (0, or a value above half the cell count, keeps them on the graph itself): relief and ocean are carried there as area-weighted means over the nearest coarse cell, and the results come back as weighted means over the nearest coarse cell and its neighbors of the same kind (land or ocean). Each cell then adds the lapse rate of its own relief and recomputes the orographic rain, precipitation and evaporation from its own slope, wind and temperature. The climate update after hydrology solves the moisture again on the same coarse graph.

### Stage 5: Hydrology (`hydrology/`)

* **Resolution of Local Minima (`flood.rs`):** **Priority-Flood** on the graph with `bergraph`'s `PriorityFlood`, seeded from the ocean cells, with elevation as priority and ties broken by the lower `CellId` for full determinism. A depression becomes a real lake (endorheic or overflowing) or is filled as spurious according to the water balance of its basin alone: a basin collecting less than the river threshold is filled as a plain, otherwise the inflow from the precipitation of Stage 4 against the evaporation over the full lake surface makes it overflow (its outlet then carries a river) or shrink to the endorheic lake where the two balance. If the world has no ocean, the lowest cell seeds the flood.
* **Drainage and Discharge (`flow.rs`):** Every emerged cell drains towards the cell that flooded it (the `from` of the Priority-Flood), stored as `downstream: Option<EdgeId>`; reversing the flood order accumulates the discharge weighted by the area $A_i$ and the local precipitation. A cell is a river from the first cell above the discharge threshold (`river_threshold` times the surface area over the square root of the cell count, at the mean precipitation over land: drainage networks grow finer tributaries as cells shrink, and this keeps the river share of the land about the same at every resolution) whose elevation reaches the minimum source elevation, down to the mouth, and each river is traced upstream along its largest tributary (off the lakes) while the discharge stays above a fraction of the threshold, so its source lies towards the high ground of the basin; Strahler order on the resulting forest.
* **Lakes (`chain.rs`):** A lake is a connected set of flooded cells at the same water level, stored as a per-cell lake id and water level, not as links between cells. Lakes with no river in or out are removed. Thin arms of a lake become rivers: the core is the set of lake cells on a cycle of the lake component (edges that are not `bergraph` `Bridges`), the arms hanging off it by bridges are straightened into descending river paths when they have both an inflow and an outflow.
* **Outlet Carving and Smoothing (`carve.rs`, `smooth.rs`):** Spurious depressions get a descending channel carved from their spill point (Barnes et al. 2014, priority-flood "by carving"), with a maximum drop per cell so it does not cut through real coastal relief, and never below sea level. A smoothing pass lowers the residual lakes and their river network by an amount that decreases with the distance from the lake. Both passes follow the first drainage, since carving drains only the depressions that are not lakes; drainage and lakes are recomputed once, after both.
* **Climate Update:** After carving and lake formation, temperature and humidity are recomputed on the cells whose elevation changed and around the lakes (lapse rate, lake evaporation); hydrology is not run again.

### Stage 6: Biomes and Geographic Regions (`biome.rs`, `region.rs`)

* **Biome Classification (`biome.rs`):** A replaceable table of biomes, each with a surface (land, ocean, lake or any) and `[min, max]` ranges of annual mean temperature, air humidity and elevation (sea depth below 0). A cell takes the biome whose surface and ranges hold it; among several, the one whose temperature range is centred closest to the cell's temperature wins, then humidity, then elevation, then the first in the table; a table that leaves a cell without a biome is rejected. Then cells whose neighbors are more than half of one other biome that fits their surface take it, sweeping the cells in order until nothing changes, so the result is stable under the same rule (every change adds agreeing neighbor pairs, so the sweeps end). The default table is Whittaker-style: oceans by depth and sea ice, lakes, mountains, and the land below them by temperature belts split by humidity.
* **Region Segmentation (`region.rs`):** Grouping with a graph flood-fill (`bergraph` `ConnectedComponents` on filtered views) of land masses (land and lakes), oceans, mountain ranges (land at or above `mountain_elevation`, lakes excluded), drainage basins (land draining to the same outlet: the last cell before the ocean, or a lake with no outlet) and biome macro-areas (connected cells of the same biome), one partition per kind, assigning each region a `RegionId` (in order of its lowest cell id), its total area and its cell count.

### Stage 7: Placement Helpers (`placement.rs`)

The library does not place resources, fauna, ruins or spawn points: those rules belong to each consumer. It provides generic, deterministic building blocks on the graph that consumers combine with their own data:

* **Graph Poisson-Disk Sampling:** selection of cells at a minimum geodesic distance from each other, restricted by a consumer-provided filter (e.g. biome, elevation, distance from rivers), with a seed.
* **Neighborhood Queries:** cells within a geodesic radius of a cell (`MultiSourceDijkstra::new(max_distance)` from that single cell), and the shortest geodesic distance from a set of cells (e.g. the coast).
* **Cell Scoring:** ranking of cells by a consumer-provided utility function, with `CellId` as deterministic tie-breaker.

## 5. Algorithmic Sources and License Constraints

When writing the Rust modules, strictly respect the following legal separation:

* **`Mindwerks/worldengine` (MIT License):** Usable as a direct reference for porting to Rust (keeping the MIT copyright header in the derived files) for:
  * Nothing for `hydrology/`: worldengine traces rivers from random droplets by steepest descent and A*, with no *Priority-Flood* and no flow accumulation, so hydrology follows CivGame (§9).
  * Moisture capacity curve over temperature (`climate/humidity.rs`); worldengine has no winds, no moisture advection and no rain shadow.
  * Biome classification matrices (`biome.rs`).
* **Fluvial erosion (`elevation/erosion.rs`):** the implicit stream power solver of Braun and Willett (2013, *A very efficient O(n), implicit and parallel method to solve the stream power equation*), with an uplift map as in Cordonnier et al. (2016, *Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion*); published algorithms, no code is ported.
* **`Mindwerks/plate-tectonics` (LGPL-3.0 License):** **Copying or translating its C++ source code is strictly forbidden**: a translation to Rust would be a derivative work and would have to be distributed under the LGPL-3.0. Its algorithm, a raster simulation where plates move and collide on a heightmap, is described in Lauri Viitanen's thesis *Physically Based Terrain Generation: Procedural Heightmap Generation Using Plate Tectonics* (2012). The algorithm and its ideas are reused, the code is not: before implementing `tectonics/` and the uplift of `elevation/`, reading the thesis and the algorithm's description is mandatory, to understand how plates interact (collision, subduction, rifting) and how mountain ranges and trenches form. The implementation is clean room: it is written from the thesis, and the C++ source is not read. The library does not simulate moving plates: it needs only each plate's general direction of motion, which decides where mountains and abysses form along the margins (§4, Stage 2).
* **Graph Library (`bergraph`):** MIT License, compatible with distributing `world-builder` under MIT.
* **Noise and PRNG (`noise`, `rand_pcg` - MIT/Apache-2.0):** Coherent noise (OpenSimplex 3D/4D, fBm) and the seeded PRNG.
* **Triangulation (`delaunator` - ISC License):** Freely usable to build the `Voronoi*` meshes on the plane, torus, ring and projected sphere.

## 6. Technical Challenges, Invariants and Code Standards

### Critical Problems to Prevent

1. **Topological Singularities and Variable Valence:**
   * The `GoldbergSphere` has 12 pentagons (5 neighbors) next to the hexagons (6 neighbors); the `QuadSphere` has 8 vertices of valence 3; in finite worlds (`Planar*`, `RingHex`, `VoronoiPlane`, `VoronoiRing`) the perimeter nodes miss neighbors; in `Voronoi*` tessellations every cell can have any valence (typically $k \in [4, 9]$, not guaranteed) and areas differ.
   * *Rule:* No algorithm may assume a fixed degree or equal areas. All diffusion, advection and erosion operators must be formulated as Finite Volume balances weighted by $l_{ij} / A_i$.

2. **Degenerate Circumcenters in Perturbed/Voronoi Meshes:**
   * If two Delaunay vertices are nearly collinear, the circumcenter can fall far from the triangle, producing inverted or zero-length dual sides ($l_{ij} \le 0$).
   * *Rule:* Keep `jitter` below the documented threshold (§3.1), use only stratified or Fibonacci sampling + Lloyd relaxation on `Voronoi*` topologies, and check in the invariants that the triangulation is Delaunay (the far vertex of each neighboring triangle lies outside the circumcircle), that every half-edge has `edge_shared_length > 0` and that the dual polygons are strictly convex and free of self-intersections; short sides are legitimate in jittered meshes, so no absolute threshold is used; `build()` fails with `WorldgenError::DegenerateMesh` otherwise.

3. **Periodic Seams (`TorusHex`, `RingHex`, `VoronoiTorus`, `VoronoiRing`):**
   * Never compute distances, directions or gradients by subtracting `cell_position[j] - cell_position[i]`. Always use `edge_distance[e.id()]`, `edge_direction[e.id()]` and the tangent vectors precomputed while building the graph.
   * For procedural noise on `TorusHex` and `VoronoiTorus`, sample in $\mathbb{R}^4$ with the mapping $(u, v) \mapsto (\frac{a}{\pi}\cos(\frac{\pi u}{a}), \frac{a}{\pi}\sin(\frac{\pi u}{a}), \frac{1}{\pi}\cos(\pi v), \frac{1}{\pi}\sin(\pi v))$, which is seamless ($C^\infty$) and keeps the local scale equal on both axes.

4. **Determinism and Parallelism:**
   * Transcendental functions (`sin`, `cos`, `atan2`, `asin`, `exp`, `powf`, ...) come from the `libm` crate, never from `std`, whose results depend on the platform's math library. Only `+ - * /` and `sqrt` are bit-exact everywhere.
   * Parallelism lives behind the `parallel` Cargo feature (`rayon`, on by default), and the output must be identical with and without it. Per-cell stages (noise, temperature, biome lookup) use `par_iter().enumerate()` writing into preallocated slices or collecting into a `Vec` ordered by `CellId`. Floating point reductions (sums, means, quantiles) never use `rayon`'s `sum`/`reduce`, whose grouping depends on the thread scheduling: they run sequentially in `CellId` order, or on fixed-size chunks whose partial results are combined in chunk order.
   * Inherently sequential steps (Priority-Flood, Dijkstra, topological sorts) stay single-threaded.
   * `HashMap`/`HashSet` are forbidden (use `BTreeMap`/`BTreeSet` or indexed `Vec`s), and so is mutating an RNG shared between threads (derive a deterministic sub-seed per cell or chunk by hashing the global `seed` and the `CellId`).
   * Float sorting uses `total_cmp` with `CellId` as tie-breaker, never `partial_cmp`.
   * Randomness comes from `rand_pcg::Pcg64` seeded per stage from the global `seed`; random directions are sampled by rejection in the cube and normalized, not with `rand_distr`, whose samplers call `std` trigonometry. Noise uses `noise`'s OpenSimplex and fBm, which need only arithmetic, `floor` and integer powers. The smooth fields (continents, plate warp, sea-level temperature, raw elevation) are sampled on a lattice of 8 nodes per unit of their highest frequency (equiangular cube map on spheres, grid on planes, periodic grid on tori) and interpolated bilinearly when the lattice has fewer than half as many nodes as there are cells; rings are always sampled at each cell.

5. **Resolution-Independent Calibration (`max_cells`):**
   * All influence radii (width of mountain ranges, coastal moderation radius, minimum distances in the placement helpers) must be expressed as fractions of the planetary radius or multiples of the mean cell distance $\bar{d} = \frac{1}{|E|}\sum d_{ij}$, never as a fixed number of BFS steps.

6. **Numerical Precision:**
   * With `f32`, distances between close cells lose precision quickly (with $10^6$ cells on a unit sphere $d_{ij} \approx 3.5 \cdot 10^{-3}$). The graph construction (positions, circumcenters, areas, distances) runs in `f64` and only the final fields are stored in `f32`; the simulation stages work on those `f32` fields.

7. **Code Conventions:**
   * Respect the project's `clippy.toml` and `rustfmt.toml` rules.
   * Document all public items (`///` and `//!`).

## 7. Architecture and Integration

`world-builder` is a standalone library, reusable by any project:

1. **No Engine Dependencies:** The crate depends on no rendering or game engine, and reads no files: configuration comes in as `WorldgenConfig`, the result goes out as `GeneratedWorld`.
2. **Rendering Data Included:** `WorldGraph` exposes the dual mesh (`dual_vertices` / `cell_polygon_vertices`, already ordered counterclockwise), so engine bindings (e.g. Godot through `gdext`) can build meshes without recomputing geometry. The bindings live in the consumer projects, not in this crate.
3. **Game Logic Outside:** Resources, fauna, sites and spawn points are computed by the consumers with the placement helpers of Stage 7.
4. **Graph Library (`bergraph`):** The adjacency of `WorldGraph` is a `bergraph::Graph` with `AdjCsr` storage, built once from the list of undirected edges, each given once, with `GraphBuilder::build_csr_undirected`, which creates both half-edges (stable counting sort: each cell keeps its neighbors in insertion order, which keeps the visits deterministic). `world-builder` uses its visits wherever they fit and implements the geophysical algorithms itself:
   * **From `bergraph`:** `MultiSourceDijkstra` (landforms around plate margins, distance from a set of cells such as the coast, cells within a radius), `Dijkstra` (single path, or the tree of paths to every cell with `visit_all`), `PriorityFlood`, `Bridges` (lake arms), `ConnectedComponents` on filtered views (region segmentation), vertex and edge filters (e.g. land only, one plate only).
   * **In `world-builder`:** the lake water balance on top of the Priority-Flood, flow accumulation and Strahler order (the drainage network is a forest given by the steepest descent, ordered by elevation), finite volume operators, Lloyd relaxation.
   * **Precision:** `bergraph`'s costs, distances and flood levels are `f64`; the `f32` fields are widened when passed in and the results narrowed back to `f32` when stored; both conversions are deterministic.
   * **Required from `bergraph`** before `world-builder` is published: a crates.io release under the name `bergraph`; until then it is a git dependency pinned to a revision.

## 8. Operational Checklist

Phases 1-5 build the whole pipeline on `GoldbergSphere`, the topology CivGame already generates (§9), so every algorithm is validated end to end before the other topologies are added in Phase 6. The algorithms work on `WorldGraph` only, so they do not change when topologies are added. Before each item, compare its CivGame and worldengine counterparts in §9.

### Phase 0: Crate Setup

* [ ] Publish `bergraph` on crates.io (§7.4).
* [x] Create the crate with its base dependencies (`bergraph` with its `serde` feature, `glam` with `serde` and `libm`, `serde`, `libm`) and the lint configuration; `rand_pcg`, `noise`, `delaunator` and the optional `rayon` behind the `parallel` feature come with the phase that first uses them.
* [x] Define `WorldgenConfig` with defaults and `WorldgenError`.
* [x] Add complete doc comments to the public modules and structs.

### Phase 1: Metric Graph (`WorldGraph`) and `GoldbergSphere`

* [x] Implement the SoA/CSR structures of `WorldGraph` (with read-only accessors) and the complete `Tessellation` enum (variants other than `GoldbergSphere` return an error until Phase 6).
* [x] Implement the user-set `jitter: f32` parameter (range check, `DEFAULT_JITTER`, documented instability threshold) and dual extraction through circumcenters.
* [x] Implement `GoldbergSphere` (icosahedral subdivision + Voronoi dual + counterclockwise ordering of the polygon vertices + polar alignment).
* [x] Implement Lloyd relaxation and Z-order spatial ordering (`graph/goldberg.rs`).
* [x] **Topological Invariant Tests**, run on `GoldbergSphere` with `jitter = 0.0` and `jitter = DEFAULT_JITTER`, and on every topology added in Phase 6:
  * Edge symmetry (`AdjCsr::twin` of `topology` is an involution: `twin(twin(e)?) == Some(e)`).
  * Strict positivity of `cell_area`, `edge_distance`, `edge_shared_length` (no degenerate or self-intersecting polygons).
  * Orthogonality and unit norm of the tangent basis $(\vec{n}_i, \vec{e}_{\text{east}}, \vec{e}_{\text{north}})$, and `edge_direction` unit and tangent.
  * No metric jumps across the periodic seams of `TorusHex`, `RingHex`, `VoronoiTorus` and `VoronoiRing`.
  * Euler characteristic ($\chi = 2$ for spheres, $\chi = 0$ for tori/rings, $\chi = 1$ for planes).

### Phase 2: Tectonics and Elevation

* [x] Read Viitanen's thesis and the description of the `plate-tectonics` algorithm (§5), without its source code: how plates interact and how mountain ranges and trenches form. Only each plate's general direction of motion is modeled.
* [x] Implement `tectonics/partition.rs` (continental crust from noise, plate growth weighted by continuous noise on the topology).
* [x] Implement the tangential velocity field per plate (Euler rotations for spheres).
* [x] Implement `tectonics/boundaries.rs` and `tectonics/uplift.rs` (collision, subduction with trench and arc, ridges, rifts and geodesic decay).
* [x] Implement `elevation/` (`field.rs`, area-quantile sea level, normalization, `ocean.rs`).
* [x] Ranges along the active continental margins in `elevation/field.rs`.
* [x] Implement `elevation/erosion.rs` (stream power drainage network with the relief as uplift, valleys carved along it into the original land, sediment moved down it).

### Phase 3: Climate and Currents

* [x] Implement `climate/season.rs` and `climate/wind.rs` (insolation from $\phi_i$ and wind vectors in the local tangent basis).
* [x] Implement `climate/current.rs` (surface ocean currents and coastal deflection).
* [x] Implement `climate/temperature.rs` and `climate/humidity.rs` (advection along the edges weighted by $l_{ij}$, rain shadow, precipitation and evaporation fields).

### Phase 4: Hydrology, Biomes and Regions

* [x] Implement `hydrology/flood.rs` (deterministic *Priority-Flood* through `bergraph` and lake water balance, calibrating Stage 4's evaporation over land, which is the potential evaporation of open water).
* [x] Implement `hydrology/flow.rs` and `hydrology/chain.rs` (discharge accumulation weighted by $A_i$, river visibility, lakes and the straightening of their arms).
* [x] Implement `hydrology/carve.rs` and `hydrology/smooth.rs` (outlet carving and residual lake smoothing), followed by the climate update.
* [x] Implement `biome.rs` (default table, replaceable).
* [x] Implement `region.rs` (geographic region segmentation).

### Phase 5: Placement Helpers and Validation

* [x] Implement `PlanetBuilder` and `GeneratedWorld` (§2), running every stage in order.
* [x] Implement `placement.rs` (graph Poisson-disk sampling, neighborhood queries, cell scoring).
* [x] Implement a standalone debug exporter (`examples/debug_export.rs`: one PNG map per layer and an `.obj` with vertex colors, to inspect plates, elevation, rivers, winds and biomes on every topology).
* [x] Add *golden hash* determinism tests, run with and without the `parallel` feature and on the CI platforms (including WASM), checking that the hashes match; extended to every topology added in Phase 6.
* [x] Add performance benchmarks, single-threaded and with `parallel`; extended to every topology added in Phase 6 (`benches/stages.rs`).

### Phase 6: Other Topologies

* [x] Implement `QuadSphere` (equi-angular spherical cube).
* [X] Plate velocities as tangent vectors on planes, tori and rings, and noise sampled in 4D on the torus (§6.3).
* [x] Implement `PlanarHex`, `PlanarSquare`, `TorusHex` and `RingHex` (with the `cell_is_boundary` flag and periodic wrapping).
* [x] Implement stratified / *Fibonacci lattice* sampling and the `delaunator` triangulation (with stereographic projection from a generator on the sphere and periodic replication on the torus/ring) for `VoronoiSphere`, `VoronoiPlane`, `VoronoiTorus` and `VoronoiRing`.

## 9. Porting from CivGame and worldengine

`world-builder` is extracted from the world generation of [CivGame](https://github.com/Berack96/CivGame) (`native/crates/civ_worldgen`, reference revision `566286c`), which generates a hexagonal sphere for one game. Its data model does not fit this library (at most 64,002 cells in `u16` ids, only 5- or 6-sided cells, positions quantized to `i16`, one metadata struct per cell, distances in BFS steps, polygons on barycenters, `std` trigonometry), so the crate is written from scratch on `WorldGraph`; its algorithms, already tuned, are ported instead of being redesigned.

**Rule:** before implementing a module, read its CivGame counterpart below and port its logic, adapting only what the data model and this specification require (geodesic distances instead of BFS steps, `EdgeId` instead of neighbor slots, areas instead of cell counts, `libm`). A module is redesigned only where the counterpart is missing or contradicts this specification, and the reason goes in the PR. The tuned values in CivGame's `config/worldgen/*.yaml` are the starting defaults of `WorldgenConfig`, converted to the units of this library.

**Second source, `Mindwerks/worldengine`:** CivGame is not the only reference. worldengine (MIT, §5) implements the same steps on a 2D pixel grid, and its algorithms have already been used and evaluated by others, so they weigh more: where it covers a step, it is the base, and CivGame is used where worldengine does not reach (margin-based tectonics, the spherical graph, the refinement of rivers and lakes) or where CivGame is measurably better. Each step is compared with both sources before it is implemented, and the PR states which one was followed and why. The algorithm is ported from pixels to the graph (the 8 neighbors become the graph neighbors, pixels become areas $A_i$, steps become $d_{ij}$); its code is translated only when that is the simplest way, with the MIT header of §5. Its modules (`worldengine/simulations/`) map to this library as follows: `erosion.py`, `hydrology.py`, `irrigation.py` to `hydrology/`; `temperature.py`, `precipitation.py`, `humidity.py` to `climate/`; `biome.py`, `icecap.py`, `permeability.py` to `biome.rs`. Its tectonics comes from `Mindwerks/plate-tectonics`, whose code is never read (§5).

| CivGame (`civ_worldgen/src/`) | `world-builder` | Port |
| :--- | :--- | :--- |
| `graph/icosphere.rs` | `graph/icosphere.rs`, `graph/dual.rs` | Icosphere subdivision written with `libm` slerps instead of `hexasphere`, whose slerps use `std` trigonometry; dual vertices on circumcenters instead of barycenters |
| `graph/poles.rs` | `graph/goldberg.rs` | A pentagon on the north pole, rotated without trigonometry |
| `graph/ordering.rs` | `graph/dual.rs` | `tangent_frame` / `order_around` for counterclockwise polygons; neighbor order comes from the CSR |
| `graph/relax.rs` | `graph/goldberg.rs` | Replaced by Lloyd relaxation on the generators (§4, Stage 1) |
| `tectonics/partition.rs` | `tectonics/partition.rs` | Noise-warped weighted growth, cost scaled by $d_{ij}$; crust per cell from noise instead of one kind per plate (Viitanen) |
| `tectonics/boundaries.rs` | `tectonics/boundaries.rs` | Per plate pair classification and strength; the landform chosen per margin cell by the crust on both sides (Viitanen) |
| `tectonics/uplift.rs` | `tectonics/uplift.rs` | Gaussian decay profiles on geodesic distances in planet radii, inside the margin's own plate |
| `elevation/` | `elevation/` | Field composition, relaxation, extreme detail, normalization, ocean quantile on area; coastline noise and freeboard blending are not needed with per-cell crust, active margin ranges are new (CivGame's per-plate crust puts subduction ranges on the coasts by itself), stream power erosion (`erosion.rs`) instead of CivGame's droplets, which carve only short grooves near the coasts; worldengine's ocean flood-fill from the sea gives the ocean mask |
| `climate/` | `climate/` | Wind bands with smooth transitions on `cell_tangent_east/north`, temperature, humidity, currents |
| `hydrology/flow.rs` | `hydrology/flow.rs` | Flood replaced by `bergraph`'s `PriorityFlood`; accumulation and river visibility kept |
| `hydrology/carve.rs`, `smooth.rs` | same names | Outlet carving and residual lake smoothing, on `f32` elevations |
| `hydrology/chain.rs` | `hydrology/chain.rs` | Lake core and arm straightening, bridges from `bergraph`'s `Bridges` |
| `hydrology/cycles.rs`, `mod.rs` (`SideMask`) | dropped | Rivers as `downstream: Option<EdgeId>` and lakes as a per-cell lake id have no cycles to close |
| `biome.rs`, `region.rs` | `biome.rs`, `region.rs` | Classification logic; regions by flood-fill instead of a fixed count |
| `resource.rs`, `site.rs`, `placement.rs` | stay in CivGame | Game logic, built on the helpers of Stage 7 |
