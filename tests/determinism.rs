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
            0x742e36da98ecf211,
            0x1ba1db7163a50a06,
            0xb985eae835914fda,
            0xdc1c605bf063c6b6,
            0x8b500b69d5fe5434,
            0xe816bcdd37bf3841,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x7638641c909fff4f,
            0x722a1c31cfdfa04e,
            0x75b2fcc6995fae93,
            0xcfab05af48884a6d,
            0xd3689d6d87829aee,
            0xaa5e0f421a292268,
        ],
        [
            0x2519ecc4d0ab63aa,
            0x7c8e0cc495f8e1ec,
            0xe0836fa25de0ab6e,
            0x2295c770609e44e1,
            0x98993afc98a523f2,
            0x08fd6daf9a3a5a32,
            0x97daa904e7ed0777,
            0x7ce67ace23cde278,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0xed76dc9b9ec80432,
            0x11ca307d3ea292f8,
            0x8940746da976a31b,
            0xee940f9c91ba9018,
            0x16360f93719f6f90,
            0xb9e8ea1067602dc9,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x092999e3f47c6c20,
            0xacb70c6fca8f5b84,
            0x68c882191469fc94,
            0x580fc64efe9b6520,
            0x961fd6b645de7bf6,
            0x3fea7cc3bb4e4a90,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x0e318a2f75280b48,
            0xaf7f1c05a95475f4,
            0x15d9efee92588be4,
            0xc6e4af9673297f1f,
            0x0f6c431f3d64af5c,
            0xfe60d2cefbb5d2ba,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0x18eedba5e0e6eefe,
            0x80f6943171704f8e,
            0x0cb230a3532c6ec6,
            0xfc290d7f93072d72,
            0x070c0c443e3a7acc,
            0x87f35ce6ebb941bf,
        ],
        [
            0x9ff7b5c26525774b,
            0x22d29fd98609447f,
            0xd8757d31eafe35b1,
            0x7ee758eb819d7007,
            0xf57cb0fef1b3634d,
            0x38dbfd3823a5397b,
            0x4e0ed2bd033b7174,
            0x29272647f2842748,
        ],
        [
            0xee29b2cc953c063e,
            0x14103f41824fd832,
            0xb743cd8024cf59a7,
            0xa18bd71699dc8fc8,
            0x2c4e704957d8a9db,
            0x4fa0524dfc93af08,
            0x659c84fb717543de,
            0xd8626f10a71db7de,
        ],
        [
            0x20ae8eb528b672f4,
            0x7ec7d971ce18055c,
            0x8ab3e152b4f4400c,
            0xe1f691c546035e46,
            0x1d06ba4036c88c1d,
            0xdb28918145654ac2,
            0xf5719e7908e81b14,
            0x40d44e938500462b,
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
