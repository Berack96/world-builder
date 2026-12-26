//! Debug exporter: runs the whole pipeline and writes one PNG map per layer (elevation, plates,
//! crust, temperature, precipitation, humidity, wind, hydrology, biomes, regions of each kind)
//! and, on request, an OBJ mesh with one layer as vertex colors, to inspect any topology in an
//! image viewer or in a 3D viewer (e.g. Blender, MeshLab).
//!
//! ```text
//! cargo run --release --example debug_export -- [--topology NAME] [--cells N] [--seed S]
//!     [--out DIR] [--width PIXELS] [--layers a,b,...] [--obj LAYER]
//! ```
//!
//! Topologies: `goldberg` (default), `quad`, `voronoi-sphere`, `plane`, `square`, `torus`,
//! `ring`, `voronoi-plane`, `voronoi-torus`, `voronoi-ring`, `wrap`, `voronoi-wrap`. Spheres are
//! drawn equirectangular, flat maps and tori in their `(u, v)` domain, rings unrolled around
//! their axis.

use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use glam::Vec3;
use world_builder::{
    BiomeConfig, BuildEvent, CellId, Crust, DEFAULT_JITTER, GeneratedWorld, PlanetBuilder,
    Tessellation, WorldGraph,
};

const LAYERS: [&str; 14] = [
    "elevation",
    "plates",
    "crust",
    "temperature",
    "precipitation",
    "humidity",
    "wind",
    "hydrology",
    "biomes",
    "landmasses",
    "oceans",
    "ranges",
    "basins",
    "biome-areas",
];

/// How the surface is unrolled onto the image.
#[derive(Clone, Copy)]
enum Projection {
    /// Longitude, growing eastwards, and latitude.
    Sphere,
    /// `(x, y)` of the plane `z = 0`.
    Plane,
    /// Angle around the `y` axis and height along it.
    Ring,
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut topology = "goldberg".to_string();
    let (mut cells, mut seed, mut width) = (20_000usize, 1u64, 2048usize);
    let mut out = PathBuf::from("debug");
    let mut layers: Vec<String> = LAYERS.iter().map(|s| s.to_string()).collect();
    let mut obj = None;
    let mut args = std::env::args().skip(1);
    while let Some(flag) = args.next() {
        let mut value = || args.next().ok_or(format!("{flag} needs a value"));
        match flag.as_str() {
            "--topology" => topology = value()?,
            "--cells" => cells = value()?.parse()?,
            "--seed" => seed = value()?.parse()?,
            "--width" => width = value()?.parse()?,
            "--out" => out = value()?.into(),
            "--layers" => layers = value()?.split(',').map(str::to_string).collect(),
            "--obj" => obj = Some(value()?),
            _ => return Err(format!("unknown argument {flag}").into()),
        }
    }
    for layer in layers.iter().chain(&obj) {
        if !LAYERS.contains(&layer.as_str()) {
            return Err(format!("unknown layer {layer}, expected one of {LAYERS:?}").into());
        }
    }
    let (tessellation, projection) = tessellation(&topology, cells)?;
    // Each step's time, printed when the next one starts.
    let mut last: Option<(BuildEvent, Instant)> = None;
    let mut report = |next: Option<BuildEvent>| {
        if let Some((event, start)) = last.take() {
            let (stage, step) = (event.stage_index, event.step_index);
            let (stages, steps) = (event.stage_count, event.step_count);
            eprintln!(
                "stage {stage}/{stages} step {step}/{steps} {:?}: {:.3} s",
                event.step,
                start.elapsed().as_secs_f64()
            );
        }
        last = next.map(|event| (event, Instant::now()));
    };
    let world =
        PlanetBuilder::new(tessellation, seed).build_with_progress(|event| report(Some(event)))?;
    report(None);
    std::fs::create_dir_all(&out)?;
    for layer in &layers {
        let colors = colors(&world, layer);
        let path = out.join(format!("{topology}_s{seed}_{layer}.png"));
        write_png(&path, &world.graph, projection, &colors, width)?;
        println!("wrote {}", path.display());
    }
    if let Some(layer) = obj {
        let path = out.join(format!("{topology}_s{seed}_{layer}.obj"));
        write_obj(&path, &world.graph, &colors(&world, &layer))?;
        println!("wrote {}", path.display());
    }
    Ok(())
}

fn tessellation(name: &str, max_cells: usize) -> Result<(Tessellation, Projection), String> {
    let jitter = DEFAULT_JITTER;
    let (aspect_ratio, width_ratio, overshoot) = (2.0, 0.2, 0.1);
    Ok(match name {
        "goldberg" => (
            Tessellation::GoldbergSphere { max_cells, jitter },
            Projection::Sphere,
        ),
        "quad" => (Tessellation::QuadSphere { max_cells }, Projection::Sphere),
        "voronoi-sphere" => (
            Tessellation::VoronoiSphere { max_cells },
            Projection::Sphere,
        ),
        "plane" => (
            Tessellation::PlanarHex {
                max_cells,
                aspect_ratio,
                jitter,
            },
            Projection::Plane,
        ),
        "square" => (
            Tessellation::PlanarSquare {
                max_cells,
                aspect_ratio,
            },
            Projection::Plane,
        ),
        "torus" => (
            Tessellation::TorusHex {
                max_cells,
                aspect_ratio,
                jitter,
            },
            Projection::Plane,
        ),
        "voronoi-plane" => (
            Tessellation::VoronoiPlane {
                max_cells,
                aspect_ratio,
            },
            Projection::Plane,
        ),
        "voronoi-torus" => (
            Tessellation::VoronoiTorus {
                max_cells,
                aspect_ratio,
            },
            Projection::Plane,
        ),
        "ring" => (
            Tessellation::RingHex {
                max_cells,
                width_ratio,
                overshoot,
                jitter,
            },
            Projection::Ring,
        ),
        "voronoi-ring" => (
            Tessellation::VoronoiRing {
                max_cells,
                width_ratio,
                overshoot,
            },
            Projection::Ring,
        ),
        "wrap" => (
            Tessellation::WrapHex {
                max_cells,
                aspect_ratio,
                jitter,
            },
            Projection::Plane,
        ),
        "voronoi-wrap" => (
            Tessellation::VoronoiWrap {
                max_cells,
                aspect_ratio,
            },
            Projection::Plane,
        ),
        _ => return Err(format!("unknown topology {name}")),
    })
}

/// Color of `value` along a piecewise linear ramp of `(value, rgb)` stops.
fn ramp(stops: &[(f32, [f32; 3])], value: f32) -> [u8; 3] {
    let v = value.clamp(stops[0].0, stops[stops.len() - 1].0);
    let i = stops
        .windows(2)
        .position(|w| v <= w[1].0)
        .unwrap_or(stops.len() - 2);
    let ((a, ca), (b, cb)) = (stops[i], stops[i + 1]);
    let t = if b > a { (v - a) / (b - a) } else { 0.0 };
    std::array::from_fn(|k| ((ca[k] + (cb[k] - ca[k]) * t) * 255.0) as u8)
}

/// Fully saturated color at `hue` in turns.
fn hue(hue: f32) -> [u8; 3] {
    let h = hue.rem_euclid(1.0) * 6.0;
    let x = 1.0 - ((h % 2.0) - 1.0).abs();
    let (r, g, b) = match h as u32 {
        0 => (1.0, x, 0.0),
        1 => (x, 1.0, 0.0),
        2 => (0.0, 1.0, x),
        3 => (0.0, x, 1.0),
        4 => (x, 0.0, 1.0),
        _ => (1.0, 0.0, x),
    };
    [(r * 255.0) as u8, (g * 255.0) as u8, (b * 255.0) as u8]
}

const OCEAN: [u8; 3] = [40, 80, 150];
const LAKE: [u8; 3] = [50, 100, 220];
const RIVER: [u8; 3] = [30, 180, 255];

/// Per-cell color of `layer`.
pub fn colors(world: &GeneratedWorld, layer: &str) -> Vec<[u8; 3]> {
    let graph = &world.graph;
    let ocean = world.elevation.cell_is_ocean();
    let n = graph.cell_count() as usize;
    let per_cell = |f: &dyn Fn(usize) -> [u8; 3]| (0..n).map(f).collect();
    match layer {
        "elevation" => {
            let stops = [
                (-1.0, [0.02, 0.05, 0.3]),
                (0.0, [0.3, 0.6, 0.9]),
                (0.001, [0.2, 0.55, 0.2]),
                (0.5, [0.5, 0.35, 0.2]),
                (1.0, [1.0, 1.0, 1.0]),
            ];
            per_cell(&|i| ramp(&stops, world.elevation.cell_elevation()[i]))
        }
        "plates" => {
            per_cell(&|i| {
                // Golden-ratio hues keep consecutive plate ids apart; oceans a little darker.
                let c = hue(f32::from(world.tectonics.cell_plate()[i]) * 0.618_034);
                let k = if ocean[i] { 0.7 } else { 1.0 };
                c.map(|x| (x as f32 * k) as u8)
            })
        }
        "crust" => per_cell(&|i| match world.tectonics.crust(CellId(i as u32)) {
            Crust::Continental => [170, 140, 90],
            Crust::Oceanic => [40, 70, 130],
        }),
        "temperature" => {
            let stops = [
                (-30.0, [0.3, 0.0, 0.5]),
                (-10.0, [0.2, 0.3, 1.0]),
                (0.0, [0.9, 0.95, 1.0]),
                (15.0, [1.0, 0.85, 0.3]),
                (30.0, [0.8, 0.1, 0.1]),
            ];
            per_cell(&|i| ramp(&stops, world.climate.cell_temperature()[i]))
        }
        "precipitation" | "humidity" => {
            let field = if layer == "humidity" {
                world.climate.cell_humidity()
            } else {
                world.climate.cell_precipitation()
            };
            // Scaled to the mean over land, so the same colors compare worlds.
            let land: Vec<usize> = (0..n).filter(|&i| !ocean[i]).collect();
            let mean = land.iter().map(|&i| field[i]).sum::<f32>() / land.len().max(1) as f32;
            let stops = [
                (0.0, [0.75, 0.6, 0.35]),
                (0.5, [0.95, 0.9, 0.5]),
                (1.0, [0.4, 0.75, 0.3]),
                (2.0, [0.1, 0.45, 0.2]),
                (4.0, [0.1, 0.3, 0.7]),
            ];
            per_cell(&|i| {
                let c = ramp(&stops, field[i] / mean.max(f32::MIN_POSITIVE));
                if ocean[i] { c.map(|x| x / 2) } else { c }
            })
        }
        "wind" => per_cell(&|i| {
            let w = world.climate.cell_wind()[i];
            let (east, north) = (
                w.dot(graph.cell_tangent_east()[i]),
                w.dot(graph.cell_tangent_north()[i]),
            );
            let c = hue(libm::atan2f(north, east) / std::f32::consts::TAU);
            if ocean[i] { c.map(|x| x / 2) } else { c }
        }),
        "hydrology" => {
            let height = world.hydrology.cell_elevation();
            per_cell(&|i| {
                if ocean[i] {
                    OCEAN
                } else if world.hydrology.cell_lake()[i].is_some() {
                    LAKE
                } else if world.hydrology.cell_is_river()[i] {
                    RIVER
                } else {
                    let s = libm::powf(height[i].clamp(0.0, 1.0), 0.6);
                    [90.0 + 150.0 * s, 150.0 + 40.0 * s, 80.0 + 140.0 * s].map(|c| c as u8)
                }
            })
        }
        "biomes" => {
            let table = BiomeConfig::default().biomes;
            per_cell(&|i| {
                let id = world.biomes.cell_biome()[i] as usize;
                match table[id].name.as_str() {
                    "sea ice" => [225, 235, 245],
                    "deep ocean" => OCEAN,
                    "shallow sea" => [70, 120, 190],
                    "lake" => LAKE,
                    "mountain" => [130, 115, 105],
                    "ice" => [245, 248, 252],
                    "tundra" => [165, 175, 160],
                    "cold steppe" => [185, 180, 140],
                    "taiga" => [60, 105, 85],
                    "temperate desert" => [215, 200, 150],
                    "grassland" => [150, 190, 95],
                    "temperate forest" => [70, 140, 60],
                    "temperate rainforest" => [40, 115, 70],
                    "hot desert" => [235, 210, 140],
                    "savanna" => [190, 185, 90],
                    "tropical forest" => [55, 150, 45],
                    "tropical rainforest" => [20, 110, 35],
                    _ => hue(id as f32 * 0.618_034),
                }
            })
        }
        "landmasses" | "oceans" | "ranges" | "basins" | "biome-areas" => {
            let regions = &world.regions;
            let kind = match layer {
                "landmasses" => regions.landmasses(),
                "oceans" => regions.oceans(),
                "ranges" => regions.mountain_ranges(),
                "basins" => regions.drainage_basins(),
                _ => regions.biome_areas(),
            };
            per_cell(&|i| match kind.cell_region()[i] {
                Some(r) => hue(r.0 as f32 * 0.618_034),
                None if ocean[i] => OCEAN,
                None => [120, 120, 120],
            })
        }
        _ => unreachable!("layers are checked in main"),
    }
}

/// Point of the image plane `(x, y)` on the surface, the inverse of [`unroll`].
fn surface(projection: Projection, x: f32, y: f32) -> Vec3 {
    match projection {
        Projection::Sphere => {
            let (lon, lat) = (x, y);
            Vec3::new(lat.cos() * lon.cos(), lat.sin(), -lat.cos() * lon.sin())
        }
        Projection::Plane => Vec3::new(x, y, 0.0),
        Projection::Ring => Vec3::new(x.cos(), y, x.sin()),
    }
}

/// Image plane coordinates of a point of the surface.
fn unroll(projection: Projection, p: Vec3) -> (f32, f32) {
    match projection {
        Projection::Sphere => ((-p.z).atan2(p.x), p.y.clamp(-1.0, 1.0).asin()),
        Projection::Plane => (p.x, p.y),
        Projection::Ring => (p.z.atan2(p.x), p.y),
    }
}

/// Squared distance of `cell` from `target`, across the periodic sides of a flat map.
pub fn distance_squared(graph: &WorldGraph, cell: u32, target: Vec3) -> f32 {
    let mut offset = graph.cell_position()[cell as usize] - target;
    let period = match graph.tessellation() {
        Tessellation::TorusHex { aspect_ratio, .. }
        | Tessellation::VoronoiTorus { aspect_ratio, .. } => {
            Vec3::new(2.0 * aspect_ratio, 2.0, 1.0)
        }
        // A period this long never wraps.
        Tessellation::WrapHex { aspect_ratio, .. }
        | Tessellation::VoronoiWrap { aspect_ratio, .. } => {
            Vec3::new(2.0 * aspect_ratio, f32::MAX, 1.0)
        }
        _ => return offset.length_squared(),
    };
    offset -= period * (offset / period).round();
    offset.length_squared()
}

/// Draws each pixel with the color of the cell nearest to its point of the surface, found by
/// walking the graph from the previous pixel's cell towards it.
fn write_png(
    path: &Path,
    graph: &WorldGraph,
    projection: Projection,
    colors: &[[u8; 3]],
    width: usize,
) -> Result<(), Box<dyn Error>> {
    let positions = graph.cell_position();
    let (mut x0, mut y0, mut x1, mut y1) = (f32::MAX, f32::MAX, f32::MIN, f32::MIN);
    for &p in positions {
        let (x, y) = unroll(projection, p);
        (x0, y0, x1, y1) = (x0.min(x), y0.min(y), x1.max(x), y1.max(y));
    }
    if let Projection::Sphere | Projection::Ring = projection {
        (x0, x1) = (-std::f32::consts::PI, std::f32::consts::PI);
    }
    if let Projection::Sphere = projection {
        (y0, y1) = (-std::f32::consts::FRAC_PI_2, std::f32::consts::FRAC_PI_2);
    }
    if let Tessellation::WrapHex { aspect_ratio, .. }
    | Tessellation::VoronoiWrap { aspect_ratio, .. } = graph.tessellation()
    {
        (x0, x1) = (-aspect_ratio, aspect_ratio);
    }
    let height = ((width as f32 * (y1 - y0) / (x1 - x0)).round() as usize).max(1);
    let mut image = vec![0u8; width * height * 3];
    let mut cell = 0u32;
    for row in 0..height {
        for col in 0..width {
            let x = x0 + (col as f32 + 0.5) / width as f32 * (x1 - x0);
            let y = y1 - (row as f32 + 0.5) / height as f32 * (y1 - y0);
            let target = surface(projection, x, y);
            loop {
                let best = graph
                    .neighbors(CellId(cell))
                    .map(|(_, j)| j.0)
                    .min_by(|&a, &b| {
                        let da = distance_squared(graph, a, target);
                        da.total_cmp(&distance_squared(graph, b, target))
                    })
                    .expect("cells have neighbors");
                let here = distance_squared(graph, cell, target);
                if distance_squared(graph, best, target) < here {
                    cell = best;
                } else {
                    break;
                }
            }
            image[(row * width + col) * 3..][..3].copy_from_slice(&colors[cell as usize]);
        }
    }
    let mut encoder = png::Encoder::new(
        BufWriter::new(File::create(path)?),
        width as u32,
        height as u32,
    );
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.write_header()?.write_image_data(&image)?;
    Ok(())
}

/// Writes every cell as a fan of triangles around its center, with its own vertices so its
/// color stays flat. Polygons across a seam are unwrapped around their cell.
fn write_obj(path: &Path, graph: &WorldGraph, colors: &[[u8; 3]]) -> Result<(), Box<dyn Error>> {
    let periodic = matches!(
        graph.tessellation(),
        Tessellation::TorusHex { .. }
            | Tessellation::VoronoiTorus { .. }
            | Tessellation::WrapHex { .. }
            | Tessellation::VoronoiWrap { .. }
    );
    let span = graph
        .cell_position()
        .iter()
        .fold(Vec3::ZERO, |m, p| m.max(p.abs()));
    let mut out = BufWriter::new(File::create(path)?);
    let mut next = 1;
    for i in 0..graph.cell_count() {
        let rgb = colors[i as usize].map(|c| f32::from(c) / 255.0);
        let center = graph.cell_position()[i as usize];
        let polygon = graph.cell_polygon(CellId(i));
        let corners = polygon.iter().map(|&v| {
            let mut p = graph.dual_vertices()[v as usize];
            if periodic {
                for axis in 0..2 {
                    let d = p[axis] - center[axis];
                    if d.abs() > span[axis] {
                        p[axis] -= 2.0 * span[axis] * d.signum();
                    }
                }
            }
            p
        });
        for p in std::iter::once(center).chain(corners) {
            writeln!(
                out,
                "v {} {} {} {} {} {}",
                p.x, p.y, p.z, rgb[0], rgb[1], rgb[2]
            )?;
        }
        let n = polygon.len();
        for k in 0..n {
            let (a, c) = (next + 1 + k, next + 1 + (k + 1) % n);
            writeln!(out, "f {next} {a} {c}")?;
        }
        next += n + 1;
    }
    out.flush()?;
    Ok(())
}
