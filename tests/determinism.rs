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
            0x45bb96f0788c7aa9,
            0xf660aee6c0871c4c,
            0x267da08b65a190e4,
            0x0d03fb636f547aa8,
            0x3d3958c3974aeffb,
            0x3ddd7e01c7237336,
            0xddcdf8600e685079,
            0xf20ee5afd970a5ff,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0x3659a24861605e7c,
            0x037045cf04f153db,
            0x416ff6eb0e2b9892,
            0x99fa5fed7f64091b,
            0x6ccd55a1b787bc20,
            0xece927a75c7a31a3,
        ],
        [
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0xd58a17a4356690cd,
            0x91bb6ae702a9a197,
            0x4a3e942819f14b04,
            0xbb8207cfda37faaf,
            0xbf17428bac172620,
            0x9bdf9d47c2decbe2,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0x41a397f9443a82b7,
            0xb348be296c16180f,
            0x243c652b15feabfe,
            0x7b6baf8b2af0afa6,
            0xeeeea73dae4d8154,
            0x742da80a67415497,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0xaf1a23f9f03ab597,
            0xf5829eea74304f11,
            0x3e494a6cd2bed10a,
            0x4f7e4cc6ea8361ef,
            0x41464a2b706ce0e1,
            0xe4afef86101d5cfc,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0x8ebff2141afff8a7,
            0xeb1e995ba7aee299,
            0xccd139b7d5b55cda,
            0xc167d992d91820a4,
            0x3e78271940be6b4e,
            0x5a300a8c479d5d4b,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0x30eeadabb60571fe,
            0x2ce13241d29eade8,
            0xc78052b531abcdf3,
            0xa3f97bb0641ee984,
            0xbd0a64eb1d933719,
            0xd28741caed01f22c,
        ],
        [
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x7d90a9db1814d729,
            0x1df83f0e12f90679,
            0xc05ea1c670989c36,
            0x64cc426c240a02c5,
            0x34ec036b90b6c2bb,
            0xbe4b1c9112dc4cac,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0xec967c29e5c49d64,
            0x03e07624648833cf,
            0xa2a2ba09d90c1fd3,
            0x037959aae8d7a546,
            0x4d979f50e4628fe3,
            0x96d6bb4a8a05cbf2,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0x6ea7b232414a7f3d,
            0x35bd6c6d8e59cb9f,
            0x7732d8846e3ea57b,
            0xd32f7cd4923f4de5,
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
            0x45bb96f0788c7aa9,
            0x71d7af3a0eabc6a9,
            0xd837eef91fc96c3a,
            0x5f5b344c77cb09f1,
            0x4830f3c7bcccee17,
            0x1e4abad4afa3b8a4,
            0x121ca15c6e7e36f3,
            0x1c2e63a8833ac797,
        ],
        [
            0xb98d471ca8f5f437,
            0x4a31ef35123c74aa,
            0x815f3c66211bf1dd,
            0xb1102e1ed0f7eced,
            0xe8f2fc525e2242b2,
            0x0214c7dfdfc96e23,
            0xebc688f58b0d67fc,
            0x921a9eff7bebe4f5,
        ],
        [
            0x2ffeb3918ac753c0,
            0xb266fd336b115c78,
            0x718e2f6a65c61600,
            0xd329fa414d1f13c3,
            0x22914edc7e3089c0,
            0x60106e30a5b84d02,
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
