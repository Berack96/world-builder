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
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0x28816156536d7088,
            0x87f8634a80cf730b,
            0xeef610ada0324a9e,
            0xbb47f65364fafa7a,
            0x4a16af47dd0c16a9,
            0x1d695c36fcbe4215,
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
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x6fdc1f4fdeeb99a8,
            0xfd0ba69741569ee3,
            0x024285ec3d22005e,
            0x88022a162bc34874,
            0x3396095b687e7c28,
            0xec880c075b647a32,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0xdea2cd4c883386d0,
            0x9c9b082fdd575dc3,
            0x1263e83272e2d520,
            0x43640311dffba073,
            0x710b9802de49c69b,
            0xd019b938b151e5c2,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0x9fdbe295fe77dbdc,
            0x19f67c32e2c519c5,
            0x71e3a181d4507911,
            0x6c54dccc3b3c7352,
            0xc177f80ee85cb23a,
            0x9c51b9788326860c,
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
