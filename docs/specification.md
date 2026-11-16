# Technical Specification: Multi-Topology Planet Generation Library

> **Instructions for the LLM:** This document is the architectural, mathematical and operational specification for extracting the procedural world generation engine of `CivGame` (`native/crates/civ_worldgen` and the `config/worldgen/*.yaml` schemas) and generalizing it into `world-builder`: a pure, deterministic, data-driven Rust library, independent of any rendering engine, able to work on multiple spatial topologies — regular, perturbed or fully irregular — through a single pipeline on a metric graph.

## 1. Vision and Architectural Principles

The goal is a standalone Rust crate, `world-builder`, that generates complete planets and worlds — from the geometric tessellation up to tectonics, elevation, hydrology, climate, ocean currents, biomes, geographic regions and the distribution of resources/sites — supporting different topologies and degrees of organicity through a single implementation of the geophysical algorithms.

### Design Pillars

1. **Metric Graph Abstraction (`WorldGraph`):** The simulation algorithms must never assume a 2D Cartesian grid, a regular hexagonal grid or a sphere. They work only on an undirected graph (represented as symmetric directed edges) enriched with precomputed metric and differential properties (areas $A_i$, distances $d_{ij}$, shared side lengths $l_{ij}$).

2. **Typed Topological Presets (`Tessellation`):** To avoid geometrically impossible combinations (e.g. a sphere tessellated only with hexagons violates the Euler characteristic $\chi = V - E + F = 2$), the user selects a valid structural preset bounded by a maximum number of cells (`max_cells`), choosing between:
   * **Regular or Perturbed (*Jittered*) Grids:** fixed combinatorial topology, with the option to randomly perturb the centers (`jitter`) to break the checkerboard effect while keeping cells nearly uniform.
   * **Free Tessellations (*Irregular Voronoi / Blue Noise*):** no underlying lattice; the centers are sampled with *Poisson Disk Sampling* and relaxed with Lloyd's algorithm, producing fully organic convex polygonal cells.

3. **Data-Oriented Layout (SoA - Structure of Arrays):** All cell and edge fields are stored in contiguous vectors (`Vec<T>`) indexed by `CellId(u32)` and `EdgeId(u32)` to maximize CPU cache locality, enable deterministic parallelism and reduce the memory footprint.

4. **Vector Transport on Manifolds (Tangent Frames):** To simulate winds, ocean currents and plate drift uniformly on spheres, planes, tori and rings, every cell exposes a local orthonormal tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.

5. **Bit-for-Bit Determinism:** Given the same `seed` and YAML configuration, the library must produce exactly the same result on every platform (Windows, Linux, macOS, WASM).

## 2. Data Contracts and Rust API

The crate must expose an ergonomic API based on the Builder pattern, separating the construction of the topology from the physical simulation.

```rust
use glam::{Vec2, Vec3};
use serde::{Deserialize, Serialize};

/// Dense identifier of a cell (node of the dual graph).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Dense identifier of an oriented half-edge (i -> j).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EdgeId(pub u32);

/// Geometrically valid topological presets (regular, jittered and free Voronoi).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum Tessellation {
    // --- Regular / Jittered Grids ---
    /// Goldberg polyhedron on a sphere: hexagons + 12 pentagons.
    /// `jitter` in [0.0, 0.45] perturbs the primal vertices before the dual extraction.
    GoldbergSphere { max_cells: usize, jitter: f32 },
    /// Projected/relaxed spherical cube: quadrilateral cells + 8 vertices of valence 3.
    QuadSphere { max_cells: usize },
    /// Finite planar hexagonal grid with open borders and optional jitter in [0.0, 0.45].
    PlanarHex { max_cells: usize, aspect_ratio: f32, jitter: f32 },
    /// Finite 4-connected planar square grid with open borders.
    PlanarSquare { max_cells: usize, aspect_ratio: f32 },
    /// Hexagonal grid periodic on both axes (toroidal topology).
    TorusHex { max_cells: usize, jitter: f32 },
    /// Cylindrical topology (Ringworld): periodic on the longitudinal axis, closed at the borders.
    RingHex { max_cells: usize, width_ratio: f32, jitter: f32 },

    // --- Free Tessellations (Blue Noise + Voronoi Dual) ---
    /// Sphere tessellated with Blue Noise sampling + Lloyd relaxation + spherical Voronoi.
    VoronoiSphere { max_cells: usize },
    /// Finite plane tessellated with Poisson Disk Sampling + planar Voronoi.
    VoronoiPlane { max_cells: usize, aspect_ratio: f32 },
    /// Two-dimensional torus tessellated with periodic Poisson Disk Sampling + Voronoi.
    VoronoiTorus { max_cells: usize },
    /// Cylindrical ring tessellated with Poisson Disk Sampling periodic in longitude.
    VoronoiRing { max_cells: usize, width_ratio: f32 },
}

/// Metric and geometric graph of the world surface (SoA + CSR layout).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorldGraph {
    pub tessellation: Tessellation,
    pub cell_count: u32,

    // --- Adjacency in Compressed Sparse Row (CSR) format ---
    /// Offset in `edge_to` for every cell (length: cell_count + 1).
    pub cell_edge_offsets: Vec<u32>,
    /// Destination cell j of every half-edge e = (i -> j).
    pub edge_to: Vec<CellId>,
    /// Opposite twin half-edge (j -> i) of every half-edge (i -> j).
    pub edge_twin: Vec<EdgeId>,

    // --- Edge Metric Properties ---
    /// Geodesic/metric distance between the centroids/generators of i and j (d_ij > 0).
    pub edge_distance: Vec<f32>,
    /// Length of the polygon side shared by i and j (l_ij > 0).
    pub edge_shared_length: Vec<f32>,

    // --- Cell Geometric and Differential Properties ---
    /// Position of the centroid in the embedding space (normalized in [-1, 1]^3).
    pub cell_position: Vec<Vec3>,
    /// Outward unit surface normal.
    pub cell_normal: Vec<Vec3>,
    /// Local tangent unit vector pointing East (orthogonal to cell_normal).
    pub cell_tangent_east: Vec<Vec3>,
    /// Local tangent unit vector pointing North (orthogonal to cell_normal and cell_tangent_east).
    pub cell_tangent_north: Vec<Vec3>,
    /// Surface area of the cell (A_i > 0).
    pub cell_area: Vec<f32>,
    /// Physical latitude normalized in [-1.0 (South Pole), +1.0 (North Pole)].
    pub cell_latitude: Vec<f32>,
    /// True if the cell lies on the outer border of a non-closed topology.
    pub cell_is_boundary: Vec<bool>,

    // --- Dual Geometry for Rendering (Cell Polygons) ---
    /// 3D vertices of the dual polygons (cell corners).
    pub dual_vertices: Vec<Vec3>,
    /// Offset in `cell_polygon_vertices` for every cell (length: cell_count + 1).
    pub cell_polygon_offsets: Vec<u32>,
    /// Indices into `dual_vertices`, ordered counterclockwise with respect to `cell_normal`.
    pub cell_polygon_vertices: Vec<u32>,
}

/// Complete output of the planet generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneratedWorld {
    pub seed: u64,
    pub graph: WorldGraph,
    pub tectonics: TectonicsLayer,
    pub elevation: ElevationLayer,
    pub hydrology: HydrologyLayer,
    pub climate: ClimateLayer,
    pub biomes: BiomeLayer,
    pub regions: RegionLayer,
    pub placement: PlacementLayer,
}
```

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
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError>;
}
```

## 3. Mathematical Specification of the Topologies

Every `Tessellation` variant must implement a deterministic constructor that fills `WorldGraph` according to the following mathematical definitions:

| Preset | Cell Count ($N$) | Embedding & Position | Distance $d_{ij}$ and Borders | Latitude $\phi_i \in [-1, 1]$ | Tangent Basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`GoldbergSphere`** | $N = 10 \cdot f^2 + 2$ with $f \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of an icosahedron subdivided at frequency $f$, with optional jitter) | Geodesic arc length $\arccos(\vec{p}_i \cdot \vec{p}_j)$; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | $\vec{e}_{\text{east}} = \text{norm}(\vec{y} \times \vec{n}_i)$, $\vec{e}_{\text{north}} = \vec{n}_i \times \vec{e}_{\text{east}}$ (with a fallback at the poles) |
| **`QuadSphere`** | $N = 6 \cdot s^2$ with $s \ge 1$ the largest such that $N \le \text{max\_cells}$ | Unit sphere $S^2 \subset [-1, 1]^3$ (cube with $s \times s$ cells per face, projected with an equi-angular mapping) | Geodesic arc length $\arccos(\vec{p}_i \cdot \vec{p}_j)$; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`PlanarHex`** | Grid $W \times H \le \text{max\_cells}$ with $W/H \approx \text{aspect\_ratio}$ | Plane $z = 0$, $(x, y) \in [-1, 1]^2$ (offset axial coordinates + optional jitter) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ (or $\Vert p_{i,y}\Vert$ if configured as a hemisphere) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`PlanarSquare`** | Grid $W \times H \le \text{max\_cells}$ with $W/H \approx \text{aspect\_ratio}$ | Plane $z = 0$, $(x, y) \in [-1, 1]^2$ (4-connected) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; perimeter cells with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`TorusHex`** | Periodic hexagonal grid $W \times H \le \text{max\_cells}$ ($W, H$ even) | Parametric coordinates $(u, v) \in [-1, 1]^2$ wrapping on both axes + optional jitter | Euclidean distance on the domain with minimum image ($\Delta u_{\text{wrap}}, \Delta v_{\text{wrap}}$); no borders | $\phi_i = \cos(\pi \cdot v_i)$ (cyclic, continuous, seamless) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`RingHex`** | Hexagonal cylinder $W \times H \le \text{max\_cells}$ with $H/W \approx \text{width\_ratio}$ | Cylinder of radius $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ + optional jitter | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |
| **`VoronoiSphere`** | $N \approx \text{max\_cells}$ points sampled with spherical Blue Noise | Unit sphere $S^2 \subset [-1, 1]^3$ (dual of a spherical Delaunay triangulation with variable valence $k \in [4, 9]$) | Geodesic arc length $\arccos(\vec{p}_i \cdot \vec{p}_j)$; no borders | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Same as `GoldbergSphere` |
| **`VoronoiPlane`** | $N \approx \text{max\_cells}$ points via 2D Poisson Disk in $[-1, 1]^2$ | Plane $z = 0$, $(x, y) \in [-1, 1]^2$ (Voronoi polygons clipped to the rectangle) | Euclidean distance $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; cells clipped on the perimeter with `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiTorus`** | $N \approx \text{max\_cells}$ points via periodic Poisson Disk on $[-1, 1]^2$ | Parametric coordinates $(u, v) \in [-1, 1]^2$ wrapping periodically on both axes | Euclidean distance with minimum image; no borders | $\phi_i = \cos(\pi \cdot v_i)$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiRing`** | $N \approx \text{max\_cells}$ points via Poisson Disk periodic in $\theta$ | Cylinder of radius $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ | Cylindrical distance $(\Delta\theta, \Delta y)$; periodic in $\theta$, `cell_is_boundary = true` at the borders $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |

### 3.1 Voronoi Dual Construction, Jitter and Circumcenters

To support both the `jitter > 0` presets and the `Voronoi*` topologies without distorting the physical computations, Stage 1 must respect these geometric constraints:

1. **Bounded Perturbation (*Jitter*):** In the regular presets with `jitter > 0.0`, the parameter is clamped to $[0.0, 0.45]$. Every initial generator point $\vec{g}_i$ is moved deterministically (with a PRNG derived from `seed` and the index) along the local tangent plane by a random vector of magnitude $\le \text{jitter} \cdot \bar{d}$ (and projected back onto $S^2$ or the cylinder for the sphere and the ring). The upper bound $0.45$ prevents Delaunay triangles from flipping.
2. **Blue Noise Sampling for Free Topologies (`Voronoi*`):** Generating points with pure uniform *white noise* is **forbidden**, because it produces extremely acute triangles (*sliver triangles*) with null or inverted dual sides. The initial points must be generated with **Poisson Disk Sampling** (with minimum radius $r_{\min} \approx 0.75 \sqrt{\frac{A_{\text{tot}}}{N}}$) or with a perturbed Fibonacci lattice on the sphere, followed by at least **2–4 Lloyd relaxation iterations**.
3. **Mandatory Circumcenters (Voronoi Orthogonality):** In tessellations with `jitter > 0` or `Voronoi*`, the vertices of the dual polygons (`dual_vertices`) **must be the circumcenters** (not the barycenters) of the Delaunay triangles (spherical circumcenters $\text{norm}((\vec{p}_b - \vec{p}_a) \times (\vec{p}_c - \vec{p}_a))$ on the sphere). Circumcenters guarantee that the segment joining two adjacent generators is perpendicular to the shared polygon side $l_{ij}$ ($\vec{p}_j - \vec{p}_i \perp \vec{e}_{\text{dual}}$), a condition required for the finite element/volume accuracy of hydrology and climate diffusion.
4. **Triangulation Algorithms per Manifold:**
   * **`VoronoiPlane`:** Direct triangulation in $\mathbb{R}^2$ with the `delaunator` crate and clipping of the Voronoi polygons along the borders of $[-1, 1]^2$.
   * **`VoronoiTorus` / `VoronoiRing`:** Periodic replication of the generator points in a $3 \times 3$ window (for the torus) or $3 \times 1$ along the longitudinal axis (for the ring), triangulation with `delaunator` and extraction of only the triangles/edges incident to the points of the central copy.
   * **`VoronoiSphere`:** Stereographic projection of the points from $S^2 \setminus \{\text{North Pole}\}$ onto $\mathbb{R}^2$, planar triangulation with `delaunator`, inverse projection back onto $S^2$, and closure of the outer convex hull by connecting all the hull vertices to the north pole point.

## 4. Complete Generation Pipeline (8 Stages)

The pipeline reproduces and generalizes the whole modular architecture already outlined in `CivGame` (`config/worldgen/*.yaml`):

### Stage 1: Graph Construction and Spatial Optimization

* **Regular, Jittered and Voronoi Tessellation (`graph/icosphere.rs`, `graph/voronoi.rs`, `graph/poles.rs`):** Construction of the primal and dual mesh according to the chosen `Tessellation` preset, computing areas $A_i$, distances $d_{ij}$ and shared side lengths $l_{ij}$ from the circumcenters.
* **Lloyd Relaxation (`graph/relax.rs`):** $k$ iterations of *Lloyd relaxation* (moving each generator to the weighted centroid of its Voronoi polygon and projecting it back onto the manifold) to even out the areas $A_i$, both around the 12 pentagons of the `GoldbergSphere` and in the free `Voronoi*` meshes.
* **Cache-Friendly Ordering (`graph/ordering.rs`):** Reordering of the `CellId`s along a space-filling curve (e.g. *Morton Z-order* or local BFS) before freezing the `WorldGraph`, so that topologically close cells are contiguous in RAM.

### Stage 2: Plate Tectonics (`tectonics/`)

* **Partitioning (`partition.rs`):** Deterministic selection of $P$ plate seeds and growth with a *multi-source Dijkstra* on `WorldGraph`, perturbing the edge cost $d_{ij}$ with coherent 3D/4D noise (sampled seamlessly on the torus/ring too) to produce natural jagged margins.
* **Kinematics (`mod.rs`):** Assignment to each plate of a crust type (`Continental` vs `Oceanic`) and of a motion:
  * On spherical topologies: Euler axis $\vec{\omega}_p$ and angular velocity; local velocity $\vec{v}_i = \vec{\omega}_p \times \vec{p}_i$.
  * On planar/periodic topologies: 2D velocity vector $\vec{v}_p$ projected onto the tangent basis $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.
* **Margins and Uplift (`boundaries.rs`, `uplift.rs`):** For every boundary edge between different plates, computation of the convergence $c_{ij} = (\vec{v}_i - \vec{v}_j) \cdot \hat{u}_{ij}$ and of the tangential shear. Classification into convergent margins (oceanic-continental subduction, continental-continental orogeny, island arcs), divergent margins (mid-ocean ridges, continental rifts) and transform margins. Propagation of the stress into the plates with an exponential/Gaussian decay as a function of the geodesic distance from the margin.

### Stage 3: Elevation Field and Oceans (`elevation/`)

* **Field Composition (`field.rs`, `ocean.rs`, `detail.rs`):** Combination of the base crustal height, the tectonic uplift and multi-octave fractal noise (fBm / Ridged Multifractal) sampled in the continuous space of the topology.
* **Sea Level and Quantization (`ocean.rs`, `quantize.rs`):** Sea level found as a quantile on the cumulative area $\sum A_i$, to match exactly the `ocean_ratio` parameter configured in `elevation.yaml`. Optional quantization into discrete elevation bands (`quantize.rs`) if the game ruleset requires it.

### Stage 4: Hydrology (`hydrology/`)

* **Resolution of Local Minima (`cycles.rs`):** **Priority-Flood** on the graph using a `BinaryHeap` keyed by `(OrderedFloat(elevation), CellId)` for full determinism. Identification of real endorheic basins (lakes) versus spurious depressions.
* **Drainage and Discharge (`flow.rs`, `chain.rs`):** Computation of the steepest descent direction $(h_i - h_j) / d_{ij}$ for every emerged cell, upstream-to-downstream topological ordering and accumulation of the water discharge weighted by the area $A_i$ and the local precipitation. Extraction of the main river chains (`chain.rs`) with Strahler order.
* **Erosion and Carving (`carve.rs`, `smooth.rs`):** Carving of river valleys proportional to discharge and slope (*stream power law*) and controlled smoothing of the longitudinal profiles.

### Stage 5: Climate and Circulation (`climate/`)

* **Seasonality and Insolation (`season.rs`):** Computation of the mean solar radiation and of the seasonal range as a function of the intrinsic latitude $\phi_i$ and of the configured axial tilt.
* **Winds and Ocean Currents (`wind.rs`, `current.rs`):** Generation of the planetary wind belts (trade winds, westerlies, polar easterlies) along $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$, modulated by the land-sea thermal gradients. Simulation of the surface ocean circulation (`current.rs`) on submerged cells, deflected along the continental margins (warm/cold coastal currents).
* **Temperature and Humidity (`temperature.rs`, `humidity.rs`):** Per-cell temperature (latitude, altitude lapse rate, oceanic moderation and currents). Advection of humidity along the oriented edges weighted by the flux through the shared side $l_{ij}$, evaporation over oceans/lakes and orographic precipitation on the windward slopes.

### Stage 6: Biomes and Geographic Regions (`biome.rs`, `region.rs`)

* **Biome Classification (`biome.rs`):** Deterministic mapping based on temperature, precipitation, altitude, sea salinity/depth and the presence of rivers/lakes, following the rules in `config/worldgen/biomes.yaml`.
* **Region Segmentation (`region.rs`):** Grouping with a graph flood-fill of land masses, oceans, mountain ranges, drainage basins and biome macro-areas, assigning each region a `RegionId`, its total area and topological metadata.

### Stage 7: Placement of Resources, Fauna and Sites (`placement.rs`, `resource.rs`, `site.rs`)

* **Resource and Fauna Distribution (`resource.rs`, `placement.rs`):** Constrained spatial sampling (e.g. *Poisson-disk* on the graph's geodesic distance) to place strategic materials, natural resources and animal species according to the weights and biome/elevation/tectonics prerequisites defined in `config/worldgen/resources/*.yaml`.
* **Ruins and Sites (`site.rs`):** Identification of points of interest (ancient ruins, natural wonders, balanced civilization spawn points) by optimizing utility functions (access to fresh water, biome variety within a radius of $R$ metric units, minimum distance between players).

## 5. Algorithmic Sources and License Constraints

When writing the Rust modules, strictly respect the following legal separation:

* **`Mindwerks/worldengine` (MIT License):** Usable as a direct reference for porting to Rust (keeping the MIT copyright header in the derived files) for:
  * *Priority-Flood* and *flow accumulation* (`hydrology/`).
  * Humidity diffusion and rain shadow model (`climate/humidity.rs`).
  * Biome classification matrices (`biome.rs`).
* **`Mindwerks/plate-tectonics` (LGPL-3.0 License):** **Copying or directly translating the C++ source code is strictly forbidden**, because static linking in Rust would propagate the LGPL-3.0 license to the whole executable. The whole `tectonics/` module must be implemented *clean-room* from the public literature (Jesper Viitanen's thesis, *Plate Tectonics Simulation*), designing the operators directly on `WorldGraph`.
* **Triangulation (`delaunator` - ISC License):** Freely usable to build the `Voronoi*` meshes on the plane, torus, ring and projected sphere.

## 6. Technical Challenges, Invariants and Code Standards

### Critical Problems to Prevent

1. **Topological Singularities and Variable Valence:**
   * The `GoldbergSphere` has 12 pentagons (5 neighbors) next to the hexagons (6 neighbors); the `QuadSphere` has 8 vertices of valence 3; in finite worlds (`Planar*`, `RingHex`, `VoronoiPlane`, `VoronoiRing`) the perimeter nodes miss neighbors; in `Voronoi*` tessellations every cell can have any valence ($k \in [4, 9]$) and areas differ.
   * *Rule:* No algorithm may assume a fixed degree or equal areas. All diffusion, advection and erosion operators must be formulated as Finite Volume balances weighted by $l_{ij} / A_i$.

2. **Degenerate Circumcenters in Perturbed/Voronoi Meshes:**
   * If two Delaunay vertices are nearly collinear, the circumcenter can fall far from the triangle, producing inverted or zero-length dual sides ($l_{ij} \le 0$).
   * *Rule:* Always clamp $\text{jitter} \in [0.0, 0.45]$ on perturbed grids, use only *Poisson Disk Sampling* + Lloyd relaxation on `Voronoi*` topologies, and check in the invariants that every half-edge has `edge_shared_length > 1e-6` and that the dual polygons are strictly convex and free of self-intersections.

3. **Periodic Seams (`TorusHex`, `RingHex`, `VoronoiTorus`, `VoronoiRing`):**
   * Never compute distances or gradients by subtracting `cell_position[j] - cell_position[i]` directly. Always use `edge_distance[e]` and the tangent vectors precomputed while building the graph.
   * For procedural noise on `TorusHex` and `VoronoiTorus`, sample in $\mathbb{R}^4$ with the mapping $(u, v) \mapsto (\cos(\pi u), \sin(\pi u), \cos(\pi v), \sin(\pi v))$ to guarantee seamless $C^\infty$ continuity.

4. **Determinism with Parallelism (`rayon`):**
   * If `rayon` is used to speed up per-cell computations (e.g. noise, temperature, biome lookup), use only `par_iter().enumerate()` writing into preallocated slices or collecting into a `Vec` ordered by `CellId`. `HashMap`/`HashSet` are forbidden (use `BTreeMap`/`BTreeSet` or indexed `Vec`s), and so is mutating an RNG shared between threads (derive a deterministic sub-seed per cell or chunk by hashing the global `seed` and the `CellId`).

5. **Resolution-Independent Calibration (`max_cells`):**
   * All influence radii (width of mountain ranges, coastal moderation radius, minimum distance between sites/resources) must be expressed as fractions of the planetary radius or multiples of the mean cell distance $\bar{d} = \frac{1}{|E|}\sum d_{ij}$, never as a fixed number of BFS steps.

6. **Code Conventions:**
   * Respect the project's `clippy.toml` and `rustfmt.toml` rules.
   * Document all public items (`///` and `//!`).

## 7. Architecture and Integration with `CivGame`

`world-builder` is a standalone library, reusable in other projects; `CivGame` becomes one of its consumers:

1. **No Engine Dependencies in `world-builder`:** The crate depends neither on `godot` nor on `civ_sim` or `civ_net`.
2. **Decoupled Configuration:** The YAML configuration structs (`WorldgenConfig` and its sub-configurations) live in `world-builder`, so that `civ_core` imports the generated world types from `world-builder` and not the other way around.
3. **Binding (`civ_gdext`) and Validation (`civ_headless`) Layers in `CivGame`:**
   * `civ_gdext` exposes `PlanetBuilder` and `WorldGraph` (including the `dual_vertices` / `cell_polygon_vertices` meshes, already ordered counterclockwise) to the Godot nodes (`planet_view.gd`, `cell_info_panel.gd`).
   * `civ_headless` keeps the regression tests (`golden_determinism.rs`, `worldgen_performance.rs`) runnable on all topologies.

## 8. Operational Checklist

### Phase 0: Crate Extraction and Data-Driven Configuration

* [ ] Extract `native/crates/civ_worldgen` from `CivGame` into `world-builder`, removing every coupling with Godot or gameplay logic (add `delaunator` for the Voronoi topologies).
* [ ] Consolidate `WorldgenConfig` and the YAML parsers (`serde` / `serde_yaml`) so that they load all the files in `config/worldgen/` without errors.
* [ ] Add complete doc comments to the public modules and structs.

### Phase 1: Metric Graph (`WorldGraph`) and Topologies (Regular, Jittered, Voronoi)

* [ ] Implement the SoA/CSR structures of `WorldGraph` and the complete `Tessellation` enum.
* [ ] Implement support for the `jitter: f32` parameter (clamped to `[0.0, 0.45]`) and dual extraction through circumcenters.
* [ ] Implement `GoldbergSphere` (icosahedral subdivision + Voronoi dual + counterclockwise ordering of the polygon vertices + polar alignment).
* [ ] Implement `QuadSphere` (equi-angular spherical cube).
* [ ] Implement `PlanarHex`, `PlanarSquare`, `TorusHex` and `RingHex` (with the `cell_is_boundary` flag and periodic wrapping).
* [ ] Implement *Poisson Disk* / *Fibonacci lattice* sampling and the `delaunator` triangulation (with stereographic projection on the sphere and periodic replication on the torus/ring) for `VoronoiSphere`, `VoronoiPlane`, `VoronoiTorus` and `VoronoiRing`.
* [ ] Implement Lloyd relaxation (`graph/relax.rs`) and Z-order spatial ordering (`graph/ordering.rs`).
* [ ] **Topological Invariant Tests:** Check on all 10 `Tessellation` variants (including tests with `jitter = 0.0` and `jitter = 0.4`):
  * Edge symmetry (`edge_twin[edge_twin[e]] == e`).
  * Strict positivity of `cell_area`, `edge_distance`, `edge_shared_length` (no degenerate or self-intersecting polygons).
  * Orthogonality and unit norm of the tangent basis $(\vec{n}_i, \vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.
  * No metric jumps across the periodic seams of `TorusHex`, `RingHex`, `VoronoiTorus` and `VoronoiRing`.
  * Euler characteristic ($\chi = 2$ for spheres, $\chi = 0$ for tori/rings, $\chi = 1$ for planes).

### Phase 2: Tectonics and Elevation

* [ ] Implement `tectonics/partition.rs` (plate growth weighted by continuous noise on the topology).
* [ ] Implement the tangential velocity field per plate (quaternions for spheres, tangent vectors for planes/tori/rings).
* [ ] Implement `tectonics/boundaries.rs` and `tectonics/uplift.rs` (convergence, subduction, rifting, strike-slip and geodesic decay).
* [ ] Implement `elevation/` (`field.rs`, `ocean.rs` with area quantile, `detail.rs` with 4D noise on the torus, `quantize.rs`).

### Phase 3: Hydrology

* [ ] Implement `hydrology/cycles.rs` (deterministic *Priority-Flood* with `CellId` tie-breaker).
* [ ] Implement `hydrology/flow.rs` and `hydrology/chain.rs` (discharge accumulation weighted by $A_i$, extraction of rivers and lakes).
* [ ] Implement `hydrology/carve.rs` and `hydrology/smooth.rs` (fluvial erosion and riverbed carving).

### Phase 4: Climate, Currents and Biomes

* [ ] Implement `climate/season.rs` and `climate/wind.rs` (insolation from $\phi_i$ and wind vectors in the local tangent basis).
* [ ] Implement `climate/current.rs` (surface ocean currents and coastal deflection).
* [ ] Implement `climate/temperature.rs` and `climate/humidity.rs` (advection along the edges weighted by $l_{ij}$ and rain shadow).
* [ ] Implement `biome.rs` and `region.rs` (biome assignment and geographic region segmentation).

### Phase 5: Resources, Fauna, Sites and Validation

* [ ] Implement `placement.rs`, `resource.rs` and `site.rs` (materials, fauna, ruins and balanced spawn points).
* [ ] Implement a standalone debug exporter (e.g. `.glb` / `.obj` with vertex colors to inspect plates, elevation, rivers, winds and biomes on every topology).
* [ ] Add *golden hash* determinism tests and performance benchmarks on all 10 tessellations.
* [ ] Update `civ_gdext` in `CivGame` to select the `Tessellation` and the `jitter` directly from the Godot UI (`generation_controls.gd`).
