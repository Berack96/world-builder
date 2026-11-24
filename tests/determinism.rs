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
            0xba298b2df856fb1a,
            0xe12fb808fff27bd2,
            0x9f1663ab437aa94e,
            0x023b0f29a11e6519,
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
            0x16a51c754e0e9ee8,
            0x24e82f226a93724b,
            0x4a0b0b8c467fdf36,
            0xefd0a6657f34dd08,
            0x094e78e349c95e08,
            0x78ccd9f9c2bbf6a8,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0xd02642b3797ad6a4,
            0xbb930c55724d9398,
            0x34f4ea097a0c0d59,
            0x0af556bbe79758c6,
            0xd2cf54c9bd15570d,
            0x4380a467bb1fa8e2,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0x18eedba5e0e6eefe,
            0x80f6943171704f8e,
            0x0743ea2e992f5ff7,
            0xdb77468dd654cc7c,
            0x696261a2628ab06a,
            0xbacc9c7cd53e800a,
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
            0x40e374e2699671bd,
            0xe6b74c0183381157,
            0x52b36b3aa44a6f25,
            0x57aaed91f428bc9b,
            0x4e91ccad880a355e,
            0xc8cc79644fca036c,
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
