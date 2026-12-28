# world-builder

[![crates.io](https://img.shields.io/crates/v/world-builder.svg)](https://crates.io/crates/world-builder)
[![docs.rs](https://docs.rs/world-builder/badge.svg)](https://docs.rs/world-builder)
[![CI](https://github.com/Berack96/world-builder/actions/workflows/pr.yml/badge.svg)](https://github.com/Berack96/world-builder/actions/workflows/pr.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A pure, deterministic Rust library for procedural planet and world generation on regular, jittered, and Voronoi topologies. It runs a single geophysical pipeline over a metric graph built with [`bergraph`](https://crates.io/crates/bergraph), depends on no rendering or game engine, and reads no files.

![Three views of one generated planet, with continents, mountain ranges, lakes and ice caps](https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/hero.png)

*One world from three sides. More in the [gallery](https://github.com/Berack96/world-builder/blob/main/docs/gallery.md).*

## Features

- **Twelve topologies, one pipeline**: spheres (`GoldbergSphere`, `QuadSphere`, `VoronoiSphere`), finite planes (`PlanarHex`, `PlanarSquare`, `VoronoiPlane`), flat maps that wrap east-west (`WrapHex`, `VoronoiWrap`), tori (`TorusHex`, `VoronoiTorus`), and cylindrical rings (`RingHex`, `VoronoiRing`).
- **Custom meshes**: the same pipeline on your own cells, such as a disc, an island or an irregular planet.
- **Bit-for-bit determinism**: identical output across platforms, with or without multithreading (`parallel` feature), using `libm` math, deterministic ordering, and golden-hash CI verification (including WASM).
- **Full geophysical pipeline**: metric graph construction, plate tectonics, elevation and erosion, winds, ocean currents, temperature and precipitation, Priority-Flood hydrology (lakes and rivers), biomes, and geographic region segmentation.
- **Data-oriented & serializable**: Structure-of-Arrays (SoA) layers over a Compressed Sparse Row (CSR) adjacency graph, with full `serde` support for configurations and generated worlds.
- **Placement helpers**: geodesic neighborhood queries, multi-source distances, Poisson-disk sampling, and cell scoring in `world_builder::placement`.

## Installation

Requires Rust 1.85+ (edition 2024).

```bash
cargo add world-builder
```

To disable multithreading (for example on single-threaded WASM targets):

```bash
cargo add world-builder --no-default-features
```

## Quick Start

```rust
use world_builder::{
    DEFAULT_JITTER, PlanetBuilder, Tessellation, WorldPreset, WorldgenConfig,
};

let world = PlanetBuilder::new(
    Tessellation::GoldbergSphere {
        max_cells: 1_000,
        jitter: DEFAULT_JITTER,
    },
    42,
)
.with_config(WorldgenConfig::preset(WorldPreset::Continents))
.build()
.unwrap();

assert!(world.graph.cell_count() > 0);
assert_eq!(world.elevation.cell_elevation().len(), world.graph.cell_count() as usize);
```

To track progress across stages and steps, use `build_with_progress`:

```rust
use world_builder::{PlanetBuilder, Tessellation};

let mut events = 0usize;
let _world = PlanetBuilder::new(
    Tessellation::PlanarHex {
        max_cells: 200,
        aspect_ratio: 1.5,
        jitter: 0.0,
    },
    7,
)
.build_with_progress(|_event| {
    events += 1;
})
.unwrap();

assert!(events > 0);
```

## Topologies

Every built-in topology is selected through `Tessellation`:

| | Topology | Surface | Cells |
| --- | --- | --- | --- |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/goldberg_sphere.svg" width="96" alt="Sphere of hexagons"> | `GoldbergSphere` | Sphere | Hexagons + 12 pentagons, optional jitter |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/quad_sphere.svg" width="96" alt="Sphere of quadrilaterals"> | `QuadSphere` | Sphere | Equi-angular projected spherical cube quads |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/voronoi_sphere.svg" width="96" alt="Sphere of irregular polygons"> | `VoronoiSphere` | Sphere | Blue-noise + Lloyd-relaxed spherical Voronoi |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/planar_hex.svg" width="96" alt="Rectangle of hexagons"> | `PlanarHex` | Finite plane | Open-border hexagonal grid, optional jitter |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/planar_square.svg" width="96" alt="Rectangle of squares"> | `PlanarSquare` | Finite plane | 4-connected open-border square grid |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/voronoi_plane.svg" width="96" alt="Rectangle of irregular polygons"> | `VoronoiPlane` | Finite plane | Stratified planar Voronoi |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/wrap_hex.svg" width="96" alt="Rectangle of hexagons repeated on its sides"> | `WrapHex` | Flat map, wraps east-west | Hexagonal grid periodic on `x`, open at the poles, optional jitter |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/voronoi_wrap.svg" width="96" alt="Rectangle of irregular polygons repeated on its sides"> | `VoronoiWrap` | Flat map, wraps east-west | Stratified Voronoi periodic on `x`, open at the poles |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/torus_hex.svg" width="96" alt="Doughnut of hexagons"> | `TorusHex` | Torus | Bi-periodic hexagonal grid, optional jitter |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/voronoi_torus.svg" width="96" alt="Doughnut of irregular polygons"> | `VoronoiTorus` | Torus | Bi-periodic stratified Voronoi |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/ring_hex.svg" width="96" alt="Ring of hexagons"> | `RingHex` | Cylinder (ringworld) | Longitudinally periodic hexagonal ring, optional jitter |
| <img src="https://raw.githubusercontent.com/Berack96/world-builder/main/docs/images/icons/voronoi_ring.svg" width="96" alt="Ring of irregular polygons"> | `VoronoiRing` | Cylinder (ringworld) | Longitudinally periodic Voronoi ring |

### Custom meshes

`PlanetBuilder::from_mesh` generates a world on your own cells, given as a `CellMesh`: a center and a convex polygon per cell, with the corners shared by index between neighbors. `WorldGraph::from_mesh` builds only the graph. Positions are `glam` 0.34 vectors.

```rust
use glam::Vec3;
use world_builder::{CellMesh, PlanetBuilder, Tessellation};

// A round map of square cells.
let n = 40u32;
let point = |x: f32, y: f32| Vec3::new(x, y, 0.0) * 2.0 / n as f32 - Vec3::new(1.0, 1.0, 0.0);
let id = |x: u32, y: u32| y * (n + 1) + x;
let mut mesh = CellMesh::default();
for y in 0..=n {
    for x in 0..=n {
        mesh.corners.push(point(x as f32, y as f32));
        let center = point(x as f32 + 0.5, y as f32 + 0.5);
        if center.length() < 0.95 {
            mesh.centers.push(center);
            mesh.polygons.push(vec![id(x, y), id(x + 1, y), id(x + 1, y + 1), id(x, y + 1)]);
        }
    }
}

let world = PlanetBuilder::from_mesh(mesh, 42).build().unwrap();
assert_eq!(world.graph.tessellation(), Tessellation::Mesh);
```

- Polygons are counterclockwise seen from above the ground, and north is towards `+Y`.
- Lengths are in planet radii, like every distance in the configuration: a planet has a radius of about 1, a map spans about 2 from south to north.
- On a much smaller map, scale `ClimateConfig::rain_distance` down with it. With the default of 0.3, a map of 10,000 cells spanning 0.2 gets too humid for the default biomes, and the build fails with ``invalid `biomes`: leave a cell without a biome``.
- On a map with relief, up must not be `Y`, as with ground in the XZ plane: east would follow the slope of each cell, and winds and plates with it.
- Between neighbors with normals more than 90° apart, as in a sharp overhang, the edge direction can point away from their side. The mesh is rejected if one center is straight above the other cell's.
- A closed mesh that surrounds the origin is a planet: latitude is the angle seen from the origin, and plates rotate around it. On any other mesh latitude is linear in `y`, as on a flat map.
- The mesh is fully checked, also when a saved graph is loaded: concave cells, inconsistent orientations (so also non-orientable surfaces), disconnected cells and the like return an error.
- The climate is always solved on the mesh itself: `ClimateConfig::solver_cells` has no effect.
- Determinism holds for the same input: the same coordinates, to the last bit, with cells and corners in the same order.

## Latitude

By default a world spans pole to pole, with the poles where the surface has them: `y = ±1` on a sphere, the two `y` borders of a flat map or ring, two opposite rows of a torus. `Latitudes` changes how latitude, and with it the climate, is assigned to the cells:

| Mode | Surfaces | Effect |
| --- | --- | --- |
| `Surface` *(default)* | All | Pole to pole |
| `Range { south, north }` | Planes, flat maps that wrap east-west, rings, custom meshes that are not planets | The borders sit at the two given latitudes, for a regional map |
| `Constant(latitude)` | All | Every cell has the same latitude: no poles and no climate bands |
| `PoleAxis(direction)` | Spheres, custom planets | The north pole is in the given direction; east and north follow it |

Angles are in radians. The pole axis moves the poles over the surface; `ClimateConfig::axial_tilt` is instead the angle of the planet towards its sun, and leaves them in place.

```rust
use world_builder::{Latitudes, PlanetBuilder, Tessellation};

// A temperate region between 20° and 50° north.
let world = PlanetBuilder::new(
    Tessellation::VoronoiPlane {
        max_cells: 1_000,
        aspect_ratio: 1.5,
    },
    42,
)
.with_latitudes(Latitudes::Range {
    south: 20f32.to_radians(),
    north: 50f32.to_radians(),
})
.build()
.unwrap();

// `cell_latitude` goes from -1 (south pole) to 1 (north pole).
assert!(world.graph.cell_latitude().iter().all(|&l| l > 0.2 && l < 0.6));
```

## Pipeline & Placement

`PlanetBuilder` produces a `GeneratedWorld` containing each stage's layer:

1. **`graph` (`WorldGraph`)** — CSR adjacency, edge lengths/shared borders/directions, cell positions, tangent basis, areas, latitudes, and dual polygon vertices.
2. **`tectonics` (`TectonicsLayer`)** — continental/oceanic crust, plates, velocities, and boundary kinds.
3. **`elevation` (`ElevationLayer`)** — tectonic relief, sea level, ocean depth, and stream-power erosion.
4. **`climate` (`ClimateLayer`)** — seasonal insolation, winds, ocean currents, temperature, humidity, precipitation, and evaporation.
5. **`hydrology` (`HydrologyLayer`)** — Priority-Flood depressions, lakes, drainage basins, rivers, and carved outlets.
6. **`biomes` (`BiomeLayer`)** — surface classification and biome assignment (customizable table).
7. **`regions` (`RegionLayer`)** — segmented land masses, oceans, mountain ranges, drainage basins, and biome regions.

`world_builder::placement` exposes `cells_within`, `distance_from`, `poisson_disk`, and `rank_cells` for downstream game/world object placement.

## Feature Flags

- `parallel` *(enabled by default)*: parallelizes per-cell work with `rayon` while preserving bit-for-bit identical output.

## Contributing

See [CONTRIBUTING.md](https://github.com/Berack96/world-builder/blob/main/CONTRIBUTING.md) for the development setup and how to open a pull request.

## License

Licensed under the [MIT License](LICENSE).
