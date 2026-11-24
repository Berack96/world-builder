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
    let seed = 1;
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let config = ClimateConfig::default();
    let mut climate = ClimateLayer::generate(&graph, &elevation, &config, seed).unwrap();
    let first_climate = hash(&climate);
    let hydrology =
        HydrologyLayer::generate(&graph, &elevation, &climate, &HydrologyConfig::default())
            .unwrap();
    climate
        .update(&graph, &elevation, &hydrology, &config)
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
            0x9e911ccd0e9646c7,
            0x2487fb5c60b5f5f7,
            0xccd27ed557b9a110,
            0x789623841046aeea,
            0x915513884b4abcd9,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x6f373b295147e461,
            0x69291c0832e21c18,
            0x5d9a2cd15242ee71,
            0x83066dda93801d31,
            0x7779154986658b5d,
            0x3697a7974ba14ba4,
        ],
        [
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0xb10b0ee992e2b08c,
            0xb6dc3929fe6421f9,
            0x039b57c51bf03498,
            0xd50d4e59144b3b4b,
            0x771d0484badfe19c,
            0x4f7996a19cd081a0,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0xffa3b4d9b66a58e0,
            0x08895f6ea6a8ac99,
            0xae651e078fd303cb,
            0x45461b354e93cc7c,
            0x4939a071617342a6,
            0xc28499e2fc11fa20,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x1e2e5d660e147fa7,
            0x9b7fe4f2dedaa94c,
            0xca4b7f998681cf8f,
            0x7816ca8cc2654cfd,
            0x3fdb45879e691bf2,
            0xf9fa88f7b6f2b6ce,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x6f1559b4fb42b700,
            0x2be8d48058be2274,
            0x59b6b83abc82960f,
            0x13df49b89a53b8a3,
            0xa0b7fa11ec6116ef,
            0x909d3544831fb722,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0xe160052771cc1d0c,
            0x38f7ed61d9d5cc28,
            0x8e7b068e628a1c96,
            0x610b3813009b3ce1,
            0x55b73d9cbb51827e,
            0x297fe9a3175c5bcc,
        ],
        [
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x28b4ba201c2a2d60,
            0x89cfcb6e730abd1a,
            0x4e28916febeaa2f2,
            0x5b1d496e490b7580,
            0x7df3c1e4824ed71b,
            0xe433f37bfdb7f739,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0xee3ce4d48ad2d8c0,
            0x80d860fcda5acbd8,
            0xdfdc4589767f9e72,
            0x81c20945ad8bc614,
            0x41751a1f1198c2d2,
            0x914b8fd738d3e803,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0xd9df65313449621f,
            0xdc04766d8ffc8475,
            0x234024ed7acab6b8,
            0xd00dbfed72b61a70,
            0x35cdbfc404c07b6b,
            0x75338f46b0d223ed,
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
