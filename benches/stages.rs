//! Per-stage timings of the pipeline on every topology, best of several runs.
//!
//! `cargo bench` runs it at 100k cells with threads; `cargo bench --no-default-features` on one.
//! Environment variables: `WB_CELLS` (cell count, e.g. 1000000), `WB_RUNS` (runs per topology,
//! the fastest is kept), `WB_TOPOLOGIES` (comma-separated names, as the debug exporter's).

use std::time::{Duration, Instant};

use world_builder::{
    BiomeLayer, ClimateLayer, DEFAULT_JITTER, ElevationLayer, HydrologyLayer, RegionLayer,
    TectonicsLayer, Tessellation, WorldGraph, WorldgenConfig,
};

const STAGES: [&str; 8] = [
    "graph",
    "tectonics",
    "elevation",
    "climate",
    "hydrology",
    "update",
    "biomes",
    "regions",
];

fn tessellation(name: &str, max_cells: usize) -> Tessellation {
    let jitter = DEFAULT_JITTER;
    let (aspect_ratio, width_ratio, overshoot) = (2.0, 0.2, 0.1);
    match name {
        "goldberg" => Tessellation::GoldbergSphere { max_cells, jitter },
        "quad" => Tessellation::QuadSphere { max_cells },
        "voronoi-sphere" => Tessellation::VoronoiSphere { max_cells },
        "plane" => Tessellation::PlanarHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        "square" => Tessellation::PlanarSquare {
            max_cells,
            aspect_ratio,
        },
        "torus" => Tessellation::TorusHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        "voronoi-plane" => Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        },
        "voronoi-torus" => Tessellation::VoronoiTorus {
            max_cells,
            aspect_ratio,
        },
        "ring" => Tessellation::RingHex {
            max_cells,
            width_ratio,
            overshoot,
            jitter,
        },
        "voronoi-ring" => Tessellation::VoronoiRing {
            max_cells,
            width_ratio,
            overshoot,
        },
        "wrap" => Tessellation::WrapHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        "voronoi-wrap" => Tessellation::VoronoiWrap {
            max_cells,
            aspect_ratio,
        },
        _ => panic!("unknown topology {name}"),
    }
}

/// Runs `f` and adds its time to `slot`.
fn time<T>(slot: &mut Duration, f: impl FnOnce() -> T) -> T {
    let start = Instant::now();
    let value = f();
    *slot += start.elapsed();
    value
}

/// Times of each stage of one run, the climate update rebuilding its own air transport.
fn run(tessellation: Tessellation, config: &WorldgenConfig) -> [Duration; 8] {
    let seed = 1;
    let mut t = [Duration::ZERO; 8];
    let graph = time(&mut t[0], || WorldGraph::new(tessellation, seed, None)).unwrap();
    let tectonics = time(&mut t[1], || {
        TectonicsLayer::generate(&graph, &config.tectonics, seed)
    })
    .unwrap();
    let elevation = time(&mut t[2], || {
        ElevationLayer::generate(&graph, &tectonics, &config.elevation, seed)
    })
    .unwrap();
    let mut climate = time(&mut t[3], || {
        ClimateLayer::generate(&graph, &elevation, &config.climate, seed)
    })
    .unwrap();
    let hydrology = time(&mut t[4], || {
        HydrologyLayer::generate(&graph, &elevation, &climate, &config.hydrology)
    })
    .unwrap();
    time(&mut t[5], || {
        climate.update(&graph, &elevation, &hydrology, &config.climate)
    })
    .unwrap();
    let biomes = time(&mut t[6], || {
        BiomeLayer::generate(&graph, &elevation, &climate, &hydrology, &config.biomes)
    })
    .unwrap();
    time(&mut t[7], || {
        RegionLayer::generate(&graph, &elevation, &hydrology, &biomes, &config.regions)
    })
    .unwrap();
    t
}

fn main() {
    let var = |name: &str, default: &str| std::env::var(name).unwrap_or_else(|_| default.into());
    let cells: usize = var("WB_CELLS", "100000").parse().expect("WB_CELLS");
    let runs: usize = var("WB_RUNS", "3").parse().expect("WB_RUNS");
    let topologies = var(
        "WB_TOPOLOGIES",
        "goldberg,quad,voronoi-sphere,plane,square,torus,voronoi-plane,voronoi-torus,ring,voronoi-ring,\
         wrap,voronoi-wrap",
    );
    let config = WorldgenConfig::default();
    println!("{cells} cells, best of {runs} runs, seconds");
    println!(
        "{:<14}{} total",
        "",
        STAGES.map(|s| format!("{s:>10}")).join("")
    );
    for name in topologies.split(',') {
        let mut best = [Duration::MAX; 8];
        for _ in 0..runs.max(1) {
            for (b, t) in best.iter_mut().zip(run(tessellation(name, cells), &config)) {
                *b = (*b).min(t);
            }
        }
        let total: Duration = best.iter().sum();
        let row = best.map(|d| format!("{:>10.3}", d.as_secs_f64())).join("");
        println!("{name:<14}{row} {:>5.3}", total.as_secs_f64());
    }
}
