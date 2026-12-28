//! Golden hashes of every layer of the pipeline: the same seed and configuration must give the
//! same bits on every platform, with and without the `parallel` feature.

use serde::Serialize;
use world_builder::{
    BiomeConfig, BiomeLayer, CellId, CellMesh, ClimateConfig, ClimateLayer, DEFAULT_JITTER,
    ElevationConfig, ElevationLayer, HydrologyConfig, HydrologyLayer, Latitudes, RegionConfig,
    RegionLayer, TectonicsConfig, TectonicsLayer, Tessellation, WorldGraph,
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
    let graph = WorldGraph::new(tessellation, 1, None).unwrap();
    layer_hashes(&graph, tectonics_config, config)
}

/// Hashes of `graph` and of every layer generated on it.
fn layer_hashes(
    graph: &WorldGraph,
    tectonics_config: &TectonicsConfig,
    config: &ClimateConfig,
) -> [u64; 8] {
    let seed = 1;
    let tectonics = TectonicsLayer::generate(graph, tectonics_config, seed).unwrap();
    let elevation =
        ElevationLayer::generate(graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let mut climate = ClimateLayer::generate(graph, &elevation, config, seed).unwrap();
    let first_climate = hash(&climate);
    let hydrology =
        HydrologyLayer::generate(graph, &elevation, &climate, &HydrologyConfig::default()).unwrap();
    climate
        .update(graph, &elevation, &hydrology, config)
        .unwrap();
    let biomes = BiomeLayer::generate(
        graph,
        &elevation,
        &climate,
        &hydrology,
        &BiomeConfig::default(),
    )
    .unwrap();
    let regions = RegionLayer::generate(
        graph,
        &elevation,
        &hydrology,
        &biomes,
        &RegionConfig::default(),
    )
    .unwrap();
    [
        hash(graph),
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
        Tessellation::WrapHex {
            max_cells,
            aspect_ratio,
            jitter,
        },
        Tessellation::VoronoiWrap {
            max_cells,
            aspect_ratio,
        },
    ];
    let golden: [[u64; 8]; 12] = [
        [
            0x45bb96f0788c7aa9,
            0xf660aee6c0871c4c,
            0x3c4b3bc948790293,
            0x044848eefb997c3d,
            0xaafd5381c34ef051,
            0xb33b64e5550d7138,
            0x52a91a7c57891d8d,
            0x8266a0c3a0f6c645,
        ],
        [
            0x14bc21af75011adf,
            0x80a8d23d7509fa54,
            0xd35a47fb146f0a62,
            0xf114aa2fb2bbda61,
            0x99315b5316d5de69,
            0x262dc1f6a3dbb485,
            0x097a753e19abf2b8,
            0x91eab9e347177fbc,
        ],
        [
            0x133ef75ea7f1a1c0,
            0x77f4989ae33f8965,
            0xfba63d63f73b0963,
            0xe96e7d0548a2da48,
            0x8ae284732d4ce4f6,
            0x384d2d6fd2c80164,
            0x58a8ff25023c3ca4,
            0x797a242226e8f321,
        ],
        [
            0x41953086963e1e29,
            0x2a2c786f6968cfa3,
            0x65d7198f086ee5db,
            0x6fac8f5fa95db03f,
            0x2033c71f0b2bfe34,
            0x6521fb2e57aab947,
            0xe2cfee1c641082ed,
            0xcd0e88ea7db3f798,
        ],
        [
            0x7732a91cdcb142f3,
            0x20a032e5a2dbb138,
            0x018c4811cd4a987e,
            0x93bc624e835b46bc,
            0x02d2d575c95d565e,
            0xac9d0c61b511a2fe,
            0x1e427aefb9187bfa,
            0xffe536dcb91f2382,
        ],
        [
            0x7f83cb259441d620,
            0xae7f198a192a2c52,
            0xe193e7c0e06d788f,
            0x5f8006e94d9e70f4,
            0x6954cc9b93eb3666,
            0x24c8c3652993559c,
            0x6bbe77f0dfd0e9f5,
            0x789a8200136b9b9d,
        ],
        [
            0x4a16bd95fa247dc9,
            0x04bc3ace4ec07ca3,
            0x508cc282b94fa44c,
            0xe900e3bc2466c455,
            0xfa18a62a8701ecae,
            0x012d37f2eb0c296d,
            0x045243d1dd3d6ad3,
            0xd115204a08c2bd02,
        ],
        [
            0xb98d471ca8f5f437,
            0x0a4c160515943bdf,
            0x753d3a4e8c046600,
            0xec9156aba71e1617,
            0x11bdac6458a86e1c,
            0xab68813e52174dd0,
            0xf8f5ee5588e02e3d,
            0xb57ca97aada1f194,
        ],
        [
            0x2ffeb3918ac753c0,
            0x3e606bf6dc981fd7,
            0x36e637ebc8ea0954,
            0x5c7b93aae07c7584,
            0x099be282fbf83bbf,
            0x78a8367e2ce649f7,
            0xa817e5e95604a08f,
            0x64afe5566d1f4046,
        ],
        [
            0x18033f32c0d47e19,
            0x0f0d6aac3bb53f4b,
            0xfea30cce80db0b86,
            0xc3ef50066b591680,
            0x9bc71652cecdfaf8,
            0x84a1f6d030f5a8d7,
            0xc3683be47fea6677,
            0x7ffaae99474374de,
        ],
        [
            0x33bffba6cd8e095e,
            0xda2d9f636f97515e,
            0x47d18a29ebdcc933,
            0x241f865b481c86ad,
            0x6d1930d9dab2e15d,
            0x670954ee20cc1136,
            0xcaafc5234efb9493,
            0x42ed8687464d6ec0,
        ],
        [
            0x1876c40cd4261479,
            0xc8e815c12f16826e,
            0xb6a81910298acd15,
            0x06fdc33fd1403923,
            0x43d7fc40416767ab,
            0xa71ac34cfd6f56de,
            0xe1ff9db2397a11be,
            0x6d7a48896d4cd3b4,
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
        Tessellation::VoronoiWrap {
            max_cells,
            aspect_ratio,
        },
    ];
    let golden: [[u64; 8]; 4] = [
        [
            0x45bb96f0788c7aa9,
            0x71d7af3a0eabc6a9,
            0xd65e1b62f3f9a0ee,
            0x083ed560b0546cae,
            0x3c49a96a0110f77f,
            0xce30ffe1b7ddb03d,
            0x0866552e8e7361c8,
            0x90cd4b5dc2a19b50,
        ],
        [
            0xb98d471ca8f5f437,
            0x4a31ef35123c74aa,
            0x218b21367b816f0b,
            0x40eedffe6d0e171e,
            0x463a0c99b0312e20,
            0x79fadc006f0ba517,
            0x9fc8d857fe1f6402,
            0x0bfb1a17012d2196,
        ],
        [
            0x2ffeb3918ac753c0,
            0xb266fd336b115c78,
            0x52d6512bd0d2eaed,
            0x9af866004959dec7,
            0x0f5c2a1cfb42287a,
            0x347588bd4d0a5791,
            0xd60c4cc52dfb0dd9,
            0xd20ae15e72c90c13,
        ],
        [
            0x1876c40cd4261479,
            0xedc8817704fc51de,
            0xa6bef04ef4fbc494,
            0x1dd06cd32ddb1477,
            0xa31bfb1203a3205a,
            0xcd0c2f5f6c24a4dc,
            0xfb529f78878fe017,
            0xee925c6a3dd88d20,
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

/// An irregular planet and a round map, from the cells of built-in graphs.
#[test]
fn custom_meshes_match_their_golden_hashes() {
    let max_cells = 3000;
    let planet = Tessellation::GoldbergSphere {
        max_cells,
        jitter: DEFAULT_JITTER,
    };
    let map = Tessellation::VoronoiPlane {
        max_cells,
        aspect_ratio: 1.0,
    };
    let golden: [[u64; 8]; 2] = [
        [
            0xba5534c76b1b9705,
            0x6459313ebbfd550a,
            0xb014bf39be686146,
            0xec2fbc34c516dc61,
            0xa84434c499cd33e2,
            0x50f619c6cd1515b1,
            0x8536ad52fd21adc7,
            0x92315a9f02e56c18,
        ],
        [
            0xb8afb8e4eb805b62,
            0x164b15dded8beb28,
            0x1ca2f52d50f09ee7,
            0xad0c91fdca0fc176,
            0x3b7db18f1c17a744,
            0x915bf395b542ecd8,
            0x97fc12a75d2ecb89,
            0xacd00d9b8080170a,
        ],
    ];
    for (tessellation, golden) in [planet, map].into_iter().zip(golden) {
        let source = WorldGraph::new(tessellation, 1, None).unwrap();
        let mut mesh = CellMesh {
            corners: source.dual_vertices().to_vec(),
            ..CellMesh::default()
        };
        for (i, &p) in source.cell_position().iter().enumerate() {
            if tessellation == planet || p.length() < 0.9 {
                mesh.centers.push(p);
                mesh.polygons
                    .push(source.cell_polygon(CellId(i as u32)).to_vec());
            }
        }
        if tessellation == planet {
            for p in mesh.centers.iter_mut().chain(&mut mesh.corners) {
                *p *= 1.0 + 0.1 * libm::sinf(3.0 * p.x);
            }
        }
        let graph = WorldGraph::from_mesh(mesh, Latitudes::Surface).unwrap();
        let actual = layer_hashes(
            &graph,
            &TectonicsConfig::default(),
            &ClimateConfig::default(),
        );
        assert_eq!(
            actual.map(|h| format!("{h:#018x}")),
            golden.map(|h| format!("{h:#018x}")),
            "mesh of {tessellation:?}: graph, tectonics, elevation, climate, hydrology, updated climate, biomes, regions"
        );
    }
}
