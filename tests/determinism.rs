//! Golden hashes of every layer of the pipeline: the same seed and configuration must give the
//! same bits on every platform, with and without the `parallel` feature.

use serde::Serialize;
use world_builder::{
    BiomeConfig, BiomeLayer, ClimateConfig, ClimateLayer, DEFAULT_JITTER, ElevationConfig,
    ElevationLayer, HydrologyConfig, HydrologyLayer, TectonicsConfig, TectonicsLayer, Tessellation,
    WorldGraph,
};

/// FNV-1a of the JSON of `value`: JSON writes each float as its shortest exact decimal.
fn hash(value: &impl Serialize) -> u64 {
    let bytes = serde_json::to_vec(value).unwrap();
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// Hashes of the graph, tectonics, elevation, climate, hydrology, updated climate and biomes.
fn hashes(tessellation: Tessellation) -> [u64; 7] {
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
    [
        hash(&graph),
        hash(&tectonics),
        hash(&elevation),
        first_climate,
        hash(&hydrology),
        hash(&climate),
        hash(&biomes),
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
    let golden: [[u64; 7]; 10] = [
        [
            0x6816f627df263201,
            0x403543c8e8db91a7,
            0x742e36da98ecf211,
            0x53f6191145170bd9,
            0x236ff2ddb7d79ab8,
            0x44df3f3a8d9aaa37,
            0x58f3e715be271e25,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x7638641c909fff4f,
            0x28b17f751fce0260,
            0x771ac14943646f53,
            0xde7c22b2a54b9496,
            0x1dfa6131dcfcdf85,
        ],
        [
            0x4f4c39c882cb3d94,
            0xb4094d1655a52f0a,
            0xaf78a82004d19d43,
            0x188b448f3040166b,
            0xc4143c7be3a16baa,
            0xed529e144a408f09,
            0xcad1c60f91b5161b,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0xed76dc9b9ec80432,
            0x052f63f882c82f65,
            0x78a2a039cf785091,
            0x14abb68b479ccb72,
            0x1987a23a772a089b,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x092999e3f47c6c20,
            0xcb4caf7727ec5ead,
            0x56d24046babea27e,
            0x1e47da6b6095231b,
            0x961fd6b645de7bf6,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x0e318a2f75280b48,
            0x1f4f9fc03c576131,
            0xb6f9bd44b16005a0,
            0xc747c535b4217247,
            0x25ac99273dd7ccc3,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0x18eedba5e0e6eefe,
            0x1afb5723220f639e,
            0xf7784949aa0c135d,
            0xb041eb6d668035cd,
            0x070c0c443e3a7acc,
        ],
        [
            0x9ff7b5c26525774b,
            0x22d29fd98609447f,
            0xd8757d31eafe35b1,
            0xf1c59fdce098ee4f,
            0x670985e622a596dc,
            0x56c6fb27f9725d3d,
            0x02367e1cb86cbe5b,
        ],
        [
            0xee29b2cc953c063e,
            0x14103f41824fd832,
            0xb743cd8024cf59a7,
            0x5beb29576d81eb24,
            0x65c30f1dc0a7dea3,
            0x607280f6f354cbe9,
            0x0c4c630d2a687ef4,
        ],
        [
            0x20ae8eb528b672f4,
            0x7ec7d971ce18055c,
            0x8ab3e152b4f4400c,
            0x8d9bc119df4158eb,
            0x5cbb1fbe4fc44d10,
            0x82aaf4ec2c79945d,
            0xe9c38005dd04f7de,
        ],
    ];
    for (tessellation, golden) in cases.into_iter().zip(golden) {
        let actual = hashes(tessellation);
        assert_eq!(
            actual.map(|h| format!("{h:#018x}")),
            golden.map(|h| format!("{h:#018x}")),
            "{tessellation:?}: graph, tectonics, elevation, climate, hydrology, updated climate, biomes"
        );
    }
}
