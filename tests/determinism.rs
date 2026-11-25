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
            0x88e4ecaa0e60670f,
            0x45b5aa82cb05b28f,
            0xeebf2a05bb55ea47,
            0xfc35005864847550,
            0xf3919d0711a82736,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x6f373b295147e461,
            0x3234cf4b8938f902,
            0x3dc16bb84853ff30,
            0xd54caccc560d0116,
            0xf06fc163a7d9a38b,
            0xa580352d09163b9e,
        ],
        [
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0xb10b0ee992e2b08c,
            0x84f7940db27515e2,
            0x992f0b10dd05aace,
            0x7f73628310d943d0,
            0xaae0fbedb3dd627e,
            0xe26e20b21ddaeb32,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0xffa3b4d9b66a58e0,
            0x5829c705ef5a3a20,
            0xcfdf354486df9a0a,
            0x82b56122045df31e,
            0x8dd97adac4c209c7,
            0x26ea6f30c97e2dd2,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x1e2e5d660e147fa7,
            0xf7ef43eb41a79e20,
            0x58a4d643de15667c,
            0xc1924a81bae0d938,
            0xd716241a65315259,
            0x678218f9913494e7,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x6f1559b4fb42b700,
            0x92d153bd8ca26937,
            0x2c6b52320c8b6674,
            0xfe33c185635606cf,
            0x1f5d501e0f8f6f8f,
            0xea167c3cf2c5903c,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0xe160052771cc1d0c,
            0x8f2d19c24c16139b,
            0x1a818dd1ff08d72b,
            0x22e3061d2cc0fc76,
            0xc4665fed6d36ee69,
            0xd4012caf1981104c,
        ],
        [
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x28b4ba201c2a2d60,
            0x19b1325bf101c6f0,
            0xaaa8219c801932de,
            0xcd8a535835d5fa6d,
            0x8eed74c6eab0d659,
            0x59cc5ef79764ba23,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0xee3ce4d48ad2d8c0,
            0xd44a3227920a18f5,
            0xba1a243872832d2a,
            0xc3b2e389806e4244,
            0x360e1f2baee856f7,
            0x7f7b4a9238941ad1,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0xd9df65313449621f,
            0x95f8db416e015a32,
            0xdcd6621fa9090136,
            0x3017c8039d4c7df3,
            0xfa4a267137926c45,
            0xf59bd2d7100c7c5f,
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
