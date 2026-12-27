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

Every topology is selected through `Tessellation`:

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
