# Technical Specification: Multi-Topology Planet Generation Library

> **Instructions for the LLM:** This document is the architectural, mathematical and operational specification of `world-builder`: a pure, deterministic and fast Rust library, independent of any rendering or game engine, that generates worlds on multiple spatial topologies — regular, perturbed or fully irregular — through a single pipeline on a metric graph.

## 1. Vision and Architectural Principles

The goal is a standalone Rust crate, `world-builder`, that generates complete planets and worlds — from the geometric tessellation up to tectonics, elevation, climate, ocean currents, hydrology, biomes and geographic regions — supporting different topologies and degrees of organicity through a single implementation of the geophysical algorithms. Game-specific logic (resources, sites, spawn points) stays out of the library: it offers generic helpers on the graph, and every consumer applies its own rules.

### Design Pillars

1. **Metric Graph Abstraction (`WorldGraph`):** The simulation algorithms must never assume a 2D Cartesian grid, a regular hexagonal grid or a sphere. They work only on an undirected graph (represented as symmetric directed edges) enriched with precomputed metric and differential properties (areas $A_i$, distances $d_{ij}$, shared side lengths $l_{ij}$, edge directions $\hat{u}_{ij}$). The adjacency and the few graph algorithms the pipeline needs live in the crate itself (§7), shaped on this one static graph instead of a generic graph library.

2. **Typed Topological Presets (`Tessellation`):** To avoid geometrically impossible combinations (e.g. a sphere tessellated only with hexagons violates the Euler characteristic $\chi = V - E + F = 2$), the user selects a valid structural preset bounded by a maximum number of cells (`max_cells`), choosing between:
   * **Regular or Perturbed (*Jittered*) Grids:** fixed combinatorial topology, with the option to randomly perturb the centers (`jitter`) to break the checkerboard effect while keeping cells nearly uniform.
   * **Free Tessellations (*Irregular Voronoi / Blue Noise*):** no underlying lattice; the centers are sampled with *Poisson Disk Sampling* and relaxed with Lloyd's algorithm, producing fully organic convex polygonal cells.

3. **Data-Oriented Layout (SoA - Structure of Arrays):** All cell and edge fields are stored in contiguous vectors (`Vec<T>`) indexed by `CellId(u32)` and `EdgeId(u32)` to maximize CPU cache locality, enable deterministic parallelism and reduce the memory footprint.

4. **Vector Transport on Manifolds (Tangent Frames):** To simulate winds, ocean currents and plate drift uniformly on spheres, planes, tori and rings, every cell exposes a local orthonormal tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.

5. **Bit-for-Bit Determinism:** Given the same `seed` and configuration, the library must produce exactly the same result on every platform (Windows, Linux, macOS, WASM), with or without parallelism. This requires the rules of §6.4.

6. **Speed and Optional Parallelism:** Generation must be fast on a single thread and scale on multiple threads through the optional `parallel` Cargo feature (`rayon`), without changing the output. GPU computation is a non-goal: the heaviest steps (Priority-Flood, Dijkstra, topological sorts) are sequential and irregular, the per-cell work is too light to pay for the data transfer, and GPU floating point results differ between vendors and drivers, which would break determinism.

## 2. Data Contracts and Rust API

The crate must expose an ergonomic API based on the Builder pattern, separating the construction of the topology from the physical simulation. The structs below show the data layout: in the implementation the fields of `WorldGraph` are private and exposed through read-only accessors, so that consumers cannot break its invariants.

```rust
use glam::Vec3; // with glam's "serde" feature
use serde::{Deserialize, Serialize};

/// Dense identifier of a cell (node of the dual graph).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Dense identifier of an oriented half-edge (i -> j).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EdgeId(pub u32);

/// Recommended jitter: below the worst-case threshold where Delaunay triangles can flip (≈ 0.18).
pub const DEFAULT_JITTER: f32 = 0.15;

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
    RingHex { max_cells: usize, width_ratio: f32, jitter: f32 },

    // --- Free Tessellations (Blue Noise + Voronoi Dual) ---
    /// Sphere tessellated with Blue Noise sampling + Lloyd relaxation + spherical Voronoi.
    VoronoiSphere { max_cells: usize },
    /// Finite plane tessellated with Poisson Disk Sampling + planar Voronoi.
    VoronoiPlane { max_cells: usize, aspect_ratio: f32 },
    /// Two-dimensional torus tessellated with periodic Poisson Disk Sampling + Voronoi.
    VoronoiTorus { max_cells: usize, aspect_ratio: f32 },
    /// Cylindrical ring tessellated with Poisson Disk Sampling periodic in longitude.
    VoronoiRing { max_cells: usize, width_ratio: f32 },
}

/// Metric and geometric graph of the world surface (SoA + CSR layout).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorldGraph {
    tessellation: Tessellation,
    cell_count: u32,

    // --- Adjacency in Compressed Sparse Row (CSR) format ---
    /// Offset in `edge_to` for every cell (length: cell_count + 1); the half-edges of cell i
    /// are the `EdgeId`s in `cell_edge_offsets[i]..cell_edge_offsets[i + 1]`.
    cell_edge_offsets: Vec<u32>,
    /// Destination cell j of every half-edge e = (i -> j).
    edge_to: Vec<CellId>,
    /// Opposite twin half-edge (j -> i) of every half-edge (i -> j).
    edge_twin: Vec<EdgeId>,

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
    /// (default: 0 for regular grids, 1 for jittered, 3 for free Voronoi).
    pub fn with_lloyd_relaxation(mut self, iterations: u32) -> Self;
    /// Validates the parameters and the mesh invariants: out-of-range values and degenerate
    /// meshes return an error instead of a broken world.
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError>;
}
```

`PlanetBuilder` and `GeneratedWorld` are `Send`, so several worlds can also be generated at the same time on different threads.

### Re-running Stages

Consumers can edit the per-cell data of a generated world (e.g. raise a mountain in `elevation`) and regenerate only what depends on it, without rebuilding the graph or the earlier layers:

```rust
/// Pipeline stages after the graph construction, in execution order (§4).
pub enum Stage { Tectonics, Elevation, Climate, Hydrology, Biomes, Regions }

impl GeneratedWorld {
    /// Re-runs `stage` and every later stage on the current data, with the world's seed.
    pub fn regenerate_from(&mut self, stage: Stage, config: &WorldgenConfig) -> Result<(), WorldgenError>;
}
```

Re-running a stage gives the same result as `build()` on the same inputs, so it keeps the determinism of §1.

## 3. Mathematical Specification of the Topologies

Every `Tessellation` variant must implement a deterministic constructor that fills `WorldGraph` according to the following mathematical definitions. In the planar and toroidal presets $a$ is `aspect_ratio`; the geodesic distance on the sphere uses $\operatorname{atan2}(\Vert\vec{p}_i \times \vec{p}_j\Vert, \vec{p}_i \cdot \vec{p}_j)$, which stays accurate for close points, unlike $\arccos(\vec{p}_i \cdot \vec{p}_j)$.

| Preset | Cell Count ($N$) | Embedding & Position | Distance $d_{ij}$ and Borders | Latitude $\phi_i \in [-1, 1]$ | Tangent Basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`GoldbergSphere`** | $N = 10 \cdot f^2 + 2$ with $f \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of an icosahedron subdivided at frequency $f$, with optional jitter) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | $\vec{e}_{\text{east}} = \text{norm}(\vec{y} \times \vec{n}_i)$, $\vec{e}_{\text{north}} = \vec{n}_i \times \vec{e}_{\text{east}}$ (with a fallback at the poles) |
| **`QuadSphere`** | $N = 6 \cdot s^2$ with $s \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (cube with $s \times s$ cells per face, projected with an equi-angular mapping) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`PlanarHex`** | Grid $W \times H \le \text{max\_cells}$ with $W/H \approx a$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (offset axial coordinates + optional jitter) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ (or $\vert p_{i,y}\vert$ if configured as a hemisphere) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`PlanarSquare`** | Grid $W \times H \le \text{max\_cells}$ with $W/H \approx a$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (4-connected) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`TorusHex`** | Periodic hexagonal grid $W \times H \le \text{max\_cells}$ ($W, H$ even), $W/H \approx a$ | Parametric coordinates $(u, v) \in [-a, a] \times [-1, 1]$ wrapping on both axes + optional jitter | Euclidean distance on the domain with minimum image ($\Delta u_{\text{wrap}}, \Delta v_{\text{wrap}}$); no borders | $\phi_i = \cos(\pi \cdot v_i)$ (cyclic, continuous, seamless) | With $s = \operatorname{sgn}(\sin(\pi v_i))$: $\vec{e}_{\text{east}} = (-s, 0, 0)$, $\vec{e}_{\text{north}} = (0, -s, 0)$, $\vec{n}_i = (0, 0, 1)$ (fallback where $s = 0$, as at the sphere poles) |
| **`RingHex`** | Hexagonal cylinder $W \times H \le \text{max\_cells}$ with $H/W \approx \text{width\_ratio}$ | Cylinder of radius $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ + optional jitter | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |
| **`VoronoiSphere`** | $N \approx \text{max\_cells}$ points sampled with spherical Blue Noise | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of a spherical Delaunay triangulation, valence typically $k \in [4, 9]$) | Geodesic arc length; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`VoronoiPlane`** | $N \approx \text{max\_cells}$ points via 2D Poisson Disk in $[-a, a] \times [-1, 1]$ | Plane $z = 0$, $(x, y) \in [-a, a] \times [-1, 1]$ (Voronoi polygons clipped to the rectangle) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; cells clipped on the perimeter with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiTorus`** | $N \approx \text{max\_cells}$ points via periodic Poisson Disk on $[-a, a] \times [-1, 1]$ | Parametric coordinates $(u, v) \in [-a, a] \times [-1, 1]$ wrapping periodically on both axes | Euclidean distance with minimum image; no borders | $\phi_i = \cos(\pi \cdot v_i)$ | Same as `TorusHex` |
| **`VoronoiRing`** | $N \approx \text{max\_cells}$ points via Poisson Disk periodic in $\theta$ | Cylinder of radius $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |

On the torus the north vector flips across the bands $v = 0$ and $v = \pm 1$, where the latitude has its maximum and minimum: this keeps "north" pointing towards increasing $\phi_i$ everywhere, as walking through a pole does on a sphere.

### 3.1 Voronoi Dual Construction, Jitter and Circumcenters

To support both the `jitter > 0` presets and the `Voronoi*` topologies without distorting the physical computations, Stage 1 must respect these geometric constraints:

1. **User-Controlled Perturbation (*Jitter*):** In the regular presets `jitter` is set by the user in $[0.0, 0.5)$; values outside the range are rejected by `build()`. Every initial generator point $\vec{g}_i$ is moved deterministically (with a PRNG derived from `seed` and the index) along the local tangent plane by a random vector of magnitude $\le \text{jitter} \cdot \bar{d}$ (and projected back onto $S^2$ or the cylinder for the sphere and the ring). Since the combinatorial topology stays fixed, the triangles must stay Delaunay: in the worst case (two adjacent triangles squeezed together) they can flip from $\text{jitter} \approx 0.18$, producing inverted dual sides. The recommended value is `DEFAULT_JITTER` (0.15); above $\approx 0.18$ the documentation warns that the mesh can become unstable, and `build()` returns `WorldgenError::DegenerateMesh` when the invariants of §6.2 fail, instead of a broken world.
2. **Blue Noise Sampling for Free Topologies (`Voronoi*`):** Generating points with pure uniform *white noise* is **forbidden**, because it produces extremely acute triangles (*sliver triangles*) with null or inverted dual sides. The initial points must be generated with **Poisson Disk Sampling** (with minimum radius $r_{\min} \approx 0.75 \sqrt{\frac{A_{\text{tot}}}{N}}$) or with a perturbed Fibonacci lattice on the sphere, followed by at least **2–4 Lloyd relaxation iterations**.
3. **Mandatory Circumcenters (Voronoi Orthogonality):** In tessellations with `jitter > 0` or `Voronoi*`, the vertices of the dual polygons (`dual_vertices`) **must be the circumcenters** (not the barycenters) of the Delaunay triangles (spherical circumcenters $\text{norm}((\vec{p}_b - \vec{p}_a) \times (\vec{p}_c - \vec{p}_a))$ on the sphere, with the triangle oriented counterclockwise). Circumcenters guarantee that the segment joining two adjacent generators is perpendicular to the shared polygon side $l_{ij}$ ($\vec{p}_j - \vec{p}_i \perp \vec{e}_{\text{dual}}$), a condition required for the finite volume accuracy of hydrology and climate diffusion.
4. **Triangulation Algorithms per Manifold:**
   * **`VoronoiPlane`:** Direct triangulation in $\mathbb{R}^2$ with the `delaunator` crate and clipping of the Voronoi polygons along the borders of the domain.
   * **`VoronoiTorus` / `VoronoiRing`:** Periodic replication of the generator points in a $3 \times 3$ window (for the torus) or $3 \times 1$ along the longitudinal axis (for the ring), triangulation with `delaunator` and extraction of only the triangles/edges incident to the points of the central copy, mapping the replicas back to their original `CellId` and dropping duplicate triangles.
   * **`VoronoiSphere`:** The spherical Delaunay triangulation is the convex hull of the points. It is computed by stereographic projection **from one of the generators** $\vec{g}_0$ onto $\mathbb{R}^2$ (in `f64`), planar triangulation of the other points with `delaunator`, and closure of the convex hull of the projection by connecting all its vertices to $\vec{g}_0$. Projecting from a generator makes the closing fan Delaunay; projecting from an arbitrary pole would not.

## 4. Complete Generation Pipeline (7 Stages)

### Stage 1: Graph Construction and Spatial Optimization

* **Regular, Jittered and Voronoi Tessellation (`graph/icosphere.rs`, `graph/voronoi.rs`, `graph/poles.rs`):** Construction of the primal and dual mesh according to the chosen `Tessellation` preset, computing areas $A_i$, distances $d_{ij}$, shared side lengths $l_{ij}$ and edge directions $\hat{u}_{ij}$ from the circumcenters. The construction runs in `f64` and stores the results in `f32` (§6.6).
* **Lloyd Relaxation (`graph/relax.rs`):** $k$ iterations of *Lloyd relaxation* (moving each generator to the weighted centroid of its Voronoi polygon and projecting it back onto the manifold, wrapping on periodic topologies) to even out the areas $A_i$, both around the 12 pentagons of the `GoldbergSphere` and in the free `Voronoi*` meshes.
* **Cache-Friendly Ordering (`graph/ordering.rs`):** Reordering of the `CellId`s along a space-filling curve (e.g. *Morton Z-order* or local BFS) before freezing the `WorldGraph`, so that topologically close cells are contiguous in RAM.

### Stage 2: Plate Tectonics (`tectonics/`)

* **Partitioning (`partition.rs`):** Deterministic selection of $P$ plate seeds and growth with a *multi-source Dijkstra* on `WorldGraph`, perturbing the edge cost $d_{ij}$ with coherent 3D/4D noise (sampled seamlessly on the torus/ring too) to produce natural jagged margins.
* **Kinematics (`mod.rs`):** Assignment to each plate of a crust type (`Continental` vs `Oceanic`) and of a rigid motion:
  * On spherical topologies: Euler axis $\vec{\omega}_p$ and angular velocity; local velocity $\vec{v}_i = \vec{\omega}_p \times \vec{p}_i$.
  * On planar/periodic topologies: 2D velocity vector $\vec{v}_p$ expressed in the tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.
* **Margins and Uplift (`boundaries.rs`, `uplift.rs`):** For every boundary edge between different plates, computation of the convergence $c_{ij} = (\vec{v}_i - \vec{v}_j) \cdot \hat{u}_{ij}$ (with $\hat{u}_{ij}$ from `edge_direction`) and of the tangential shear. Classification into convergent margins (oceanic-continental subduction, continental-continental orogeny, island arcs), divergent margins (mid-ocean ridges, continental rifts) and transform margins. Propagation of the stress into the plates with an exponential/Gaussian decay as a function of the geodesic distance from the margin.

### Stage 3: Elevation Field and Oceans (`elevation/`)

* **Field Composition (`field.rs`, `ocean.rs`, `detail.rs`):** Combination of the base crustal height, the tectonic uplift and multi-octave fractal noise (fBm / Ridged Multifractal) sampled in the continuous space of the topology.
* **Sea Level and Quantization (`ocean.rs`, `quantize.rs`):** Sea level found as a quantile on the cumulative area $\sum A_i$, to match exactly the `ocean_ratio` parameter of `WorldgenConfig`. Optional quantization into discrete elevation bands (`quantize.rs`).

### Stage 4: Climate and Circulation (`climate/`)

* **Seasonality and Insolation (`season.rs`):** Computation of the mean solar radiation and of the seasonal range as a function of the intrinsic latitude $\phi_i$ and of the configured axial tilt.
* **Winds and Ocean Currents (`wind.rs`, `current.rs`):** Generation of the planetary wind belts (trade winds, westerlies, polar easterlies) along $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$, modulated by the land-sea thermal gradients. The deflection that turns them east or west is a function of $\phi_i$ (its sign selects the hemisphere), so it is defined on every topology, not only on spheres. Surface ocean circulation (`current.rs`) on submerged cells: currents driven by the wind field with the same latitude-based deflection, then deflected along the continental margins (warm/cold coastal currents).
* **Temperature and Humidity (`temperature.rs`, `humidity.rs`):** Per-cell temperature (latitude, altitude lapse rate, oceanic moderation and currents). Advection of humidity along the oriented edges weighted by the flux through the shared side $l_{ij}$, evaporation over the oceans and orographic precipitation on the windward slopes. The output includes the precipitation and evaporation fields used by Stage 5.

### Stage 5: Hydrology (`hydrology/`)

* **Resolution of Local Minima (`cycles.rs`):** **Priority-Flood** on the graph, seeded from the ocean cells, using a `BinaryHeap` keyed by `(OrderedFloat(elevation), CellId)` for full determinism. A depression becomes a real lake (endorheic or overflowing) or is filled as spurious according to the water balance of its basin: inflow from the precipitation of Stage 4 versus evaporation over the lake surface. If the world has no ocean, the lowest cell seeds the flood.
* **Drainage and Discharge (`flow.rs`, `chain.rs`):** Computation of the steepest descent direction $(h_i - h_j) / d_{ij}$ for every emerged cell, upstream-to-downstream topological ordering and accumulation of the water discharge weighted by the area $A_i$ and the local precipitation. Extraction of the main river chains (`chain.rs`) with Strahler order.
* **Erosion and Carving (`carve.rs`, `smooth.rs`):** Carving of river valleys proportional to discharge and slope (*stream power law*) and controlled smoothing of the longitudinal profiles.
* **Climate Update:** After carving and lake formation, temperature and humidity are recomputed on the cells whose elevation changed and around the lakes (lapse rate, lake evaporation); hydrology is not run again.

### Stage 6: Biomes and Geographic Regions (`biome.rs`, `region.rs`)

* **Biome Classification (`biome.rs`):** Deterministic mapping based on temperature, precipitation, altitude, sea depth and the presence of rivers/lakes. The library ships a default classification table; consumers can replace it with their own table or classification function.
* **Region Segmentation (`region.rs`):** Grouping with a graph flood-fill of land masses, oceans, mountain ranges, drainage basins and biome macro-areas, assigning each region a `RegionId`, its total area and topological metadata.

### Stage 7: Placement Helpers (`placement.rs`)

The library does not place resources, fauna, ruins or spawn points: those rules belong to each consumer. It provides generic, deterministic building blocks on the graph that consumers combine with their own data:

* **Graph Poisson-Disk Sampling:** selection of cells at a minimum geodesic distance from each other, restricted by a consumer-provided filter (e.g. biome, elevation, distance from rivers), with a seed.
* **Neighborhood Queries:** cells within a geodesic radius of a cell (Dijkstra bounded by distance), and the shortest geodesic distance from a set of cells (e.g. the coast).
* **Cell Scoring:** ranking of cells by a consumer-provided utility function, with `CellId` as deterministic tie-breaker.

## 5. Algorithmic Sources and License Constraints

When writing the Rust modules, strictly respect the following legal separation:

* **`Mindwerks/worldengine` (MIT License):** Usable as a direct reference for porting to Rust (keeping the MIT copyright header in the derived files) for:
  * *Priority-Flood* and *flow accumulation* (`hydrology/`).
  * Humidity diffusion and rain shadow model (`climate/humidity.rs`).
  * Biome classification matrices (`biome.rs`).
* **`Mindwerks/plate-tectonics` (LGPL-3.0 License):** **Copying or translating its C++ source code is strictly forbidden**: a translation to Rust would be a derivative work and would have to be distributed under the LGPL-3.0. Its algorithm is also a different one: a raster simulation where plates move and collide on a heightmap, described in Lauri Viitanen's thesis *Physically Based Terrain Generation: Procedural Heightmap Generation Using Plate Tectonics* (2012). The `tectonics/` module of this library is instead a kinematic model on the plate margins (§4, Stage 2), designed directly on `WorldGraph`; the thesis is background reading only.
* **Triangulation (`delaunator` - ISC License):** Freely usable to build the `Voronoi*` meshes on the plane, torus, ring and projected sphere.

## 6. Technical Challenges, Invariants and Code Standards

### Critical Problems to Prevent

1. **Topological Singularities and Variable Valence:**
   * The `GoldbergSphere` has 12 pentagons (5 neighbors) next to the hexagons (6 neighbors); the `QuadSphere` has 8 vertices of valence 3; in finite worlds (`Planar*`, `RingHex`, `VoronoiPlane`, `VoronoiRing`) the perimeter nodes miss neighbors; in `Voronoi*` tessellations every cell can have any valence (typically $k \in [4, 9]$, not guaranteed) and areas differ.
   * *Rule:* No algorithm may assume a fixed degree or equal areas. All diffusion, advection and erosion operators must be formulated as Finite Volume balances weighted by $l_{ij} / A_i$.

2. **Degenerate Circumcenters in Perturbed/Voronoi Meshes:**
   * If two Delaunay vertices are nearly collinear, the circumcenter can fall far from the triangle, producing inverted or zero-length dual sides ($l_{ij} \le 0$).
   * *Rule:* Keep `jitter` below the documented threshold (§3.1), use only *Poisson Disk Sampling* + Lloyd relaxation on `Voronoi*` topologies, and check in the invariants that every half-edge has `edge_shared_length > 1e-6` and that the dual polygons are strictly convex and free of self-intersections; `build()` fails with `WorldgenError::DegenerateMesh` otherwise.

3. **Periodic Seams (`TorusHex`, `RingHex`, `VoronoiTorus`, `VoronoiRing`):**
   * Never compute distances, directions or gradients by subtracting `cell_position[j] - cell_position[i]`. Always use `edge_distance[e]`, `edge_direction[e]` and the tangent vectors precomputed while building the graph.
   * For procedural noise on `TorusHex` and `VoronoiTorus`, sample in $\mathbb{R}^4$ with the mapping $(u, v) \mapsto (\frac{a}{\pi}\cos(\frac{\pi u}{a}), \frac{a}{\pi}\sin(\frac{\pi u}{a}), \frac{1}{\pi}\cos(\pi v), \frac{1}{\pi}\sin(\pi v))$, which is seamless ($C^\infty$) and keeps the local scale equal on both axes.

4. **Determinism and Parallelism:**
   * Transcendental functions (`sin`, `cos`, `atan2`, `asin`, `exp`, `powf`, ...) come from the `libm` crate, never from `std`, whose results depend on the platform's math library. Only `+ - * /` and `sqrt` are bit-exact everywhere.
   * Parallelism lives behind the optional `parallel` Cargo feature (`rayon`), and the output must be identical with and without it. Per-cell stages (noise, temperature, biome lookup) use `par_iter().enumerate()` writing into preallocated slices or collecting into a `Vec` ordered by `CellId`. Floating point reductions (sums, means, quantiles) never use `rayon`'s `sum`/`reduce`, whose grouping depends on the thread scheduling: they run sequentially in `CellId` order, or on fixed-size chunks whose partial results are combined in chunk order.
   * Inherently sequential steps (Priority-Flood, Dijkstra, topological sorts) stay single-threaded.
   * `HashMap`/`HashSet` are forbidden (use `BTreeMap`/`BTreeSet` or indexed `Vec`s), and so is mutating an RNG shared between threads (derive a deterministic sub-seed per cell or chunk by hashing the global `seed` and the `CellId`).
   * Float sorting uses `total_cmp` with `CellId` as tie-breaker, never `partial_cmp`.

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
4. **Internal Graph Module (`graph/`):** The crate uses no external graph library. `WorldGraph` is built once and never modified: consumers change the per-cell data of the layers, never the topology, and express gameplay constraints (blocked cells, roads, borders) as filters passed to the traversals. Its CSR is filled in one pass from the full half-edge list, keeping each cell's neighbors in counterclockwise order, and the position of a half-edge in the CSR is its `EdgeId`. On top of it, the module implements only the traversals the pipeline needs, all deterministic (heaps ordered by `total_cmp` with `CellId` as tie-breaker, results in `Vec`s indexed by `CellId`), with cell and edge filters given as closures:
   * **Multi-source Dijkstra** with the edge cost given by a closure (e.g. noise-perturbed $d_{ij}$) and an optional maximum distance: plate partitioning, distance from a set of cells such as the coast, neighborhood queries and graph Poisson-disk sampling (§4, Stage 7).
   * **BFS** and **connected component labels** (one label per cell) on the cells accepted by a filter: region segmentation.
   * Priority-Flood, flow accumulation and Strahler order (the drainage network is a forest given by the steepest descent, ordered by elevation), the finite volume operators and Lloyd relaxation live in their own modules.

## 8. Operational Checklist

### Phase 0: Crate Setup

* [ ] Create the crate with its dependencies (`glam` with `serde`, `serde`, `delaunator`, `libm`, `ordered-float`, optional `rayon` behind the `parallel` feature) and the lint configuration.
* [ ] Define `WorldgenConfig` with defaults and `WorldgenError`.
* [ ] Add complete doc comments to the public modules and structs.

### Phase 1: Metric Graph (`WorldGraph`) and Topologies (Regular, Jittered, Voronoi)

* [ ] Implement the SoA/CSR structures of `WorldGraph` (with read-only accessors) and the complete `Tessellation` enum.
* [ ] Implement the user-set `jitter: f32` parameter (range check, `DEFAULT_JITTER`, documented instability threshold) and dual extraction through circumcenters.
* [ ] Implement `GoldbergSphere` (icosahedral subdivision + Voronoi dual + counterclockwise ordering of the polygon vertices + polar alignment).
* [ ] Implement `QuadSphere` (equi-angular spherical cube).
* [ ] Implement `PlanarHex`, `PlanarSquare`, `TorusHex` and `RingHex` (with the `cell_is_boundary` flag and periodic wrapping).
* [ ] Implement *Poisson Disk* / *Fibonacci lattice* sampling and the `delaunator` triangulation (with stereographic projection from a generator on the sphere and periodic replication on the torus/ring) for `VoronoiSphere`, `VoronoiPlane`, `VoronoiTorus` and `VoronoiRing`.
* [ ] Implement Lloyd relaxation (`graph/relax.rs`) and Z-order spatial ordering (`graph/ordering.rs`).
* [ ] Implement the graph traversals of §7.4 (multi-source Dijkstra with cost closure and maximum distance, BFS, connected component labels).
* [ ] **Topological Invariant Tests:** Check on all 10 `Tessellation` variants (including tests with `jitter = 0.0` and `jitter = DEFAULT_JITTER`):
  * Edge symmetry (`edge_twin[edge_twin[e]] == e`).
  * Strict positivity of `cell_area`, `edge_distance`, `edge_shared_length` (no degenerate or self-intersecting polygons).
  * Orthogonality and unit norm of the tangent basis $(\vec{n}_i, \vec{e}_{\text{east}}, \vec{e}_{\text{north}})$, and `edge_direction` unit and tangent.
  * No metric jumps across the periodic seams of `TorusHex`, `RingHex`, `VoronoiTorus` and `VoronoiRing`.
  * Euler characteristic ($\chi = 2$ for spheres, $\chi = 0$ for tori/rings, $\chi = 1$ for planes).

### Phase 2: Tectonics and Elevation

* [ ] Implement `tectonics/partition.rs` (plate growth weighted by continuous noise on the topology).
* [ ] Implement the tangential velocity field per plate (Euler rotations for spheres, tangent vectors for planes/tori/rings).
* [ ] Implement `tectonics/boundaries.rs` and `tectonics/uplift.rs` (convergence, subduction, rifting, strike-slip and geodesic decay).
* [ ] Implement `elevation/` (`field.rs`, `ocean.rs` with area quantile, `detail.rs` with 4D noise on the torus, `quantize.rs`).

### Phase 3: Climate and Currents

* [ ] Implement `climate/season.rs` and `climate/wind.rs` (insolation from $\phi_i$ and wind vectors in the local tangent basis).
* [ ] Implement `climate/current.rs` (surface ocean currents and coastal deflection).
* [ ] Implement `climate/temperature.rs` and `climate/humidity.rs` (advection along the edges weighted by $l_{ij}$, rain shadow, precipitation and evaporation fields).

### Phase 4: Hydrology, Biomes and Regions

* [ ] Implement `hydrology/cycles.rs` (deterministic *Priority-Flood* with `CellId` tie-breaker and lake water balance).
* [ ] Implement `hydrology/flow.rs` and `hydrology/chain.rs` (discharge accumulation weighted by $A_i$, extraction of rivers and lakes).
* [ ] Implement `hydrology/carve.rs` and `hydrology/smooth.rs` (fluvial erosion and riverbed carving), followed by the climate update.
* [ ] Implement `biome.rs` (default table, replaceable) and `region.rs` (geographic region segmentation).

### Phase 5: Placement Helpers and Validation

* [ ] Implement `placement.rs` (graph Poisson-disk sampling, neighborhood queries, cell scoring).
* [ ] Implement a standalone debug exporter (e.g. `.glb` / `.obj` with vertex colors to inspect plates, elevation, rivers, winds and biomes on every topology).
* [ ] Add *golden hash* determinism tests on all 10 tessellations, run with and without the `parallel` feature and on the CI platforms (including WASM), checking that the hashes match.
* [ ] Add performance benchmarks on all 10 tessellations, single-threaded and with `parallel`.
