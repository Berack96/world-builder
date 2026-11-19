//! Writes a GoldbergSphere colored by elevation to a Wavefront OBJ with vertex colors, to
//! inspect a field on the mesh in any 3D viewer (e.g. Blender, MeshLab).
//!
//! `cargo run --example export_obj -- [output.obj] [seed] [max_cells]`

use std::fs::File;
use std::io::{BufWriter, Write};

use world_builder::{
    CellId, DEFAULT_JITTER, ElevationConfig, ElevationLayer, TectonicsConfig, TectonicsLayer,
    Tessellation, WorldGraph,
};

/// Color of a value in [-1, 1]: deep to shallow blue under 0, green to brown to white above.
fn ramp(value: f32) -> [f32; 3] {
    const STOPS: [(f32, [f32; 3]); 5] = [
        (-1.0, [0.02, 0.05, 0.3]),
        (0.0, [0.3, 0.6, 0.9]),
        (0.001, [0.2, 0.55, 0.2]),
        (0.5, [0.5, 0.35, 0.2]),
        (1.0, [1.0, 1.0, 1.0]),
    ];
    let v = value.clamp(-1.0, 1.0);
    let i = STOPS.iter().rposition(|s| s.0 <= v).unwrap_or(0).min(3);
    let ((a, ca), (b, cb)) = (STOPS[i], STOPS[i + 1]);
    let t = ((v - a) / (b - a)).clamp(0.0, 1.0);
    std::array::from_fn(|k| ca[k] + (cb[k] - ca[k]) * t)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args.next().unwrap_or_else(|| "world.obj".into());
    let seed: u64 = args.next().map_or(Ok(1), |s| s.parse())?;
    let max_cells: usize = args.next().map_or(Ok(10_000), |s| s.parse())?;

    let tessellation = Tessellation::GoldbergSphere {
        max_cells,
        jitter: DEFAULT_JITTER,
    };
    let graph = WorldGraph::new(tessellation, seed, None)?;
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed)?;
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed)?;
    let field = elevation.cell_elevation();

    // Each cell gets its own vertices so its color stays flat: center plus polygon corners.
    let mut out = BufWriter::new(File::create(&path)?);
    let mut next = 1;
    for i in 0..graph.cell_count() {
        let [r, g, b] = ramp(field[i as usize]);
        let polygon = graph.cell_polygon(CellId(i));
        let center = graph.cell_position()[i as usize];
        let corners = polygon.iter().map(|&v| graph.dual_vertices()[v as usize]);
        for p in std::iter::once(center).chain(corners) {
            writeln!(out, "v {} {} {} {r} {g} {b}", p.x, p.y, p.z)?;
        }
        let n = polygon.len();
        for k in 0..n {
            let (a, c) = (next + 1 + k, next + 1 + (k + 1) % n);
            writeln!(out, "f {next} {a} {c}")?;
        }
        next += n + 1;
    }
    out.flush()?;
    println!("wrote {path}: {} cells", graph.cell_count());
    Ok(())
}
