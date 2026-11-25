//! Golden hashes of every layer of the pipeline: the same seed and configuration must give the
//! same bits on every platform, with and without the `parallel` feature.

use serde::Serialize;
use world_builder::{
    BiomeConfig, BiomeLayer, ClimateConfig, ClimateLayer, DEFAULT_JITTER, ElevationConfig,
    ElevationLayer, HydrologyConfig, HydrologyLayer, RegionConfig, RegionLayer, TectonicsConfig,
    TectonicsLayer, Tessellation, WorldGraph,
};

/// FNV-1a of the JSON of `value`: JSON writes each float as its shortest exact decimal.
fn hash(value: &impl Serialize) -> u64 {
    let bytes = serde_json::to_vec(value).unwrap();
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// Hashes of the graph, tectonics, elevation, climate, hydrology, updated climate, biomes and
/// regions.
fn hashes(tessellation: Tessellation) -> [u64; 8] {
    hashes_with(
        tessellation,
        &TectonicsConfig::default(),
        &ClimateConfig::default(),
    )
}

/// [`hashes`] with the given tectonics and climate parameters.
fn hashes_with(
    tessellation: Tessellation,
    tectonics_config: &TectonicsConfig,
    config: &ClimateConfig,
) -> [u64; 8] {
    let seed = 1;
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, tectonics_config, seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let mut climate = ClimateLayer::generate(&graph, &elevation, config, seed).unwrap();
    let first_climate = hash(&climate);
    let hydrology =
        HydrologyLayer::generate(&graph, &elevation, &climate, &HydrologyConfig::default())
            .unwrap();
    climate
        .update(&graph, &elevation, &hydrology, config)
        .unwrap();
    let biomes = BiomeLayer::generate(
        &graph,
        &elevation,
        &climate,
        &hydrology,
        &BiomeConfig::default(),
    )
    .unwrap();
    let regions = RegionLayer::generate(
        &graph,
        &elevation,
        &hydrology,
        &biomes,
        &RegionConfig::default(),
    )
    .unwrap();
    [
        hash(&graph),
        hash(&tectonics),
        hash(&elevation),
        first_climate,
        hash(&hydrology),
        hash(&climate),
        hash(&biomes),
        hash(&regions),
    ]
}

#[test]
fn every_topology_matches_its_golden_hashes() {
    let (max_cells, jitter, aspect_ratio) = (3000, DEFAULT_JITTER, 2.0);
    let (width_ratio, overshoot) = (0.2, 0.1);
    let cases = [
        Tessellation::GoldbergSphere { max_cells, jitter },
        Tessellation::QuadSphere { max_cells },
        Tessellation::VoronoiSphere { max_cells },
        Tessellation::PlanarHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        Tessellation::PlanarSquare {
            max_cells,
            aspect_ratio,
        },
        Tessellation::TorusHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        Tessellation::RingHex {
            max_cells,
            width_ratio,
            overshoot,
            jitter,
        },
        Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        },
        Tessellation::VoronoiTorus {
            max_cells,
            aspect_ratio,
        },
        Tessellation::VoronoiRing {
            max_cells,
            width_ratio,
            overshoot,
        },
    ];
    let golden: [[u64; 8]; 10] = [
        [
            0x6816f627df263201,
            0x403543c8e8db91a7,
            0xf577c7bb80efbc8d,
            0xc9e97ebae64e76d8,
            0x38a7a2c531a11558,
            0xa63338a68a1d98b8,
            0x47c24f282f310bdb,
            0xef1a83faabc43a87,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x6f373b295147e461,
            0x0a50e1e88d9808e2,
            0x8e3af7a1e0740758,
            0x3e1310f9cd9021fb,
            0x6ccd55a1b787bc20,
            0xece927a75c7a31a3,
        ],
        [
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0xb10b0ee992e2b08c,
            0x047a6cca94358748,
            0x7595b55b6f17609b,
            0xe20db1b1168b01da,
            0xbf17428bac172620,
            0x9bdf9d47c2decbe2,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0xffa3b4d9b66a58e0,
            0x088ca0a35001a2d7,
            0x4fb03f586b84eec9,
            0x0edd4a1e8c849a70,
            0xeeeea73dae4d8154,
            0x742da80a67415497,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x1e2e5d660e147fa7,
            0xa1f31f6dde615d4e,
            0x8cee88b4ee7ad372,
            0x309930f567eb2102,
            0x41464a2b706ce0e1,
            0xe4afef86101d5cfc,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x6f1559b4fb42b700,
            0x52472f9c596e34ad,
            0x35b193475bf65ee3,
            0x23fc9944c2165d70,
            0x3e78271940be6b4e,
            0x5a300a8c479d5d4b,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0xe160052771cc1d0c,
            0xf088a6c000f74673,
            0x6d1e0062b9de0843,
            0x92c96c88ede7e690,
            0x13134077f285ece8,
            0xa76e9cf02da369fe,
        ],
        [
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x28b4ba201c2a2d60,
            0x4beecf7ba122df29,
            0xf7ce383a2bc69cac,
            0x1564870ff136374e,
            0x34ec036b90b6c2bb,
            0xbe4b1c9112dc4cac,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0xee3ce4d48ad2d8c0,
            0xa43f761931905905,
            0x506bef1256343856,
            0x20c7ebf0e365ae99,
            0x4d979f50e4628fe3,
            0x96d6bb4a8a05cbf2,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0xd9df65313449621f,
            0x22185f14928f7d76,
            0xf731455081ff2421,
            0x1724224fe99370a9,
            0xcd09008ea3a205ff,
            0xb80d0ae3fed41a75,
        ],
    ];
    for (tessellation, golden) in cases.into_iter().zip(golden) {
        let actual = hashes(tessellation);
        assert_eq!(
            actual.map(|h| format!("{h:#018x}")),
            golden.map(|h| format!("{h:#018x}")),
            "{tessellation:?}: graph, tectonics, elevation, climate, hydrology, updated climate, biomes, regions"
        );
    }
}

/// The coarse climate solver and the noise lattices, which default parameters only reach on
/// larger graphs.
#[test]
fn coarse_solvers_match_their_golden_hashes() {
    let (max_cells, aspect_ratio) = (3000, 2.0);
    let mut tectonics = TectonicsConfig::default();
    tectonics.continent_noise_frequency = 0.05;
    tectonics.boundary_warp_frequency = 0.1;
    let mut climate = ClimateConfig::default();
    climate.solver_cells = 1000;
    let cases = [
        Tessellation::GoldbergSphere {
            max_cells,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        },
        Tessellation::VoronoiTorus {
            max_cells,
            aspect_ratio,
        },
    ];
    let golden: [[u64; 8]; 3] = [
        [
            0x6816f627df263201,
            0x19677214ddf273e8,
            0x6c1c2702f827a7ce,
            0xdffe0cc8b09ab92d,
            0x620a9b46fde4495f,
            0xced086b3a931194e,
            0x95b6d67f9ad2438e,
            0x2db001204bdcaf4f,
        ],
        [
            0xb98d471ca8f5f437,
            0x4a31ef35123c74aa,
            0x9696af7bdef07abe,
            0xdc8ef3fe064418f8,
            0xeb00c782f89dac22,
            0xd5942246e7817f8d,
            0xebc688f58b0d67fc,
            0x921a9eff7bebe4f5,
        ],
        [
            0x2ffeb3918ac753c0,
            0xb266fd336b115c78,
            0x11ab9946274b625e,
            0x06b81fff64c8fbf1,
            0x9bba29e55ced6c82,
            0xdbaf80554aeb2f99,
            0xd8548025de7c5e23,
            0x4c753f255cecc1b3,
        ],
    ];
    for (tessellation, golden) in cases.into_iter().zip(golden) {
        let actual = hashes_with(tessellation, &tectonics, &climate);
        assert_eq!(
            actual.map(|h| format!("{h:#018x}")),
            golden.map(|h| format!("{h:#018x}")),
            "{tessellation:?}: graph, tectonics, elevation, climate, hydrology, updated climate, biomes, regions"
        );
    }
}
