//! Gallery renderer: draws the images of the README and of the gallery page.
//!
//! ```text
//! cargo run --release --example gallery -- [DIR]
//! ```
//!
//! `DIR` defaults to `docs/images`.

use std::error::Error;
use std::f32::consts::{PI, TAU};
use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};

use glam::Vec3;
use world_builder::{
    CellId, DEFAULT_JITTER, GeneratedWorld, PlanetBuilder, Tessellation, WorldGraph, WorldPreset,
    WorldgenConfig, WorldgenError,
};

#[allow(dead_code)]
#[path = "debug_export.rs"]
mod debug_export;

const SEED: u64 = 42;
/// Samples per pixel along each axis.
const SAMPLES: usize = 2;

fn main() -> Result<(), Box<dyn Error>> {
    let out: PathBuf = std::env::args()
        .nth(1)
        .unwrap_or("docs/images".into())
        .into();
    std::fs::create_dir_all(&out)?;

    let planet = build(goldberg(400_000), WorldPreset::Continents)?;
    let colors = relief(&planet);
    let hero = [5.0, 2.0, 1.0].map(|k| globe(&planet.graph, &colors, 420, k * TAU / 6.0, false));
    grid(&hero, 3, 20).save(&out.join("hero.png"))?;
    let layers = [
        "plates",
        "elevation",
        "temperature",
        "precipitation",
        "hydrology",
        "biomes",
    ]
    .map(|layer| map(&planet.graph, &debug_export::colors(&planet, layer), 520));
    grid(&layers, 3, 10).save(&out.join("layers.png"))?;

    let mut presets = Vec::new();
    for preset in [
        WorldPreset::Continents,
        WorldPreset::Supercontinent,
        WorldPreset::IslandContinent,
        WorldPreset::Archipelago,
        WorldPreset::MostlyLand,
    ] {
        let world = build(goldberg(150_000), preset)?;
        let longitude = most_land(&world, |a| direction(a, 0.25));
        presets.push(globe(&world.graph, &relief(&world), 380, longitude, false));
    }
    grid(&presets, 5, 16).save(&out.join("presets.png"))?;

    let mut spheres = Vec::new();
    for tessellation in [
        goldberg(2_500),
        Tessellation::QuadSphere { max_cells: 2_500 },
        Tessellation::VoronoiSphere { max_cells: 2_500 },
    ] {
        let world = build(tessellation, WorldPreset::Continents)?;
        spheres.push(globe(&world.graph, &relief(&world), 500, 5.7, true));
    }
    grid(&spheres, 3, 20).save(&out.join("spheres.png"))?;

    let world = build(
        Tessellation::RingHex {
            max_cells: 200_000,
            width_ratio: 0.1,
            overshoot: 0.1,
            jitter: DEFAULT_JITTER,
        },
        WorldPreset::Continents,
    )?;
    let turn = most_land(&world, |a| Vec3::new(libm::sinf(a), 0.0, -libm::cosf(a)));
    ring(&world.graph, &relief(&world), 1200, 840, turn).save(&out.join("ring.png"))?;
    topologies(&out.join("topologies"))?;
    icons(&out.join("icons"))
}

/// Every tessellation, with the name of its images.
fn tessellations(max_cells: usize, jitter: f32) -> [(&'static str, Tessellation); 12] {
    let (width_ratio, overshoot) = (0.1, 0.1);
    [
        (
            "goldberg_sphere",
            Tessellation::GoldbergSphere { max_cells, jitter },
        ),
        ("quad_sphere", Tessellation::QuadSphere { max_cells }),
        ("voronoi_sphere", Tessellation::VoronoiSphere { max_cells }),
        (
            "planar_hex",
            Tessellation::PlanarHex {
                max_cells,
                aspect_ratio: 1.5,
                jitter,
            },
        ),
        (
            "planar_square",
            Tessellation::PlanarSquare {
                max_cells,
                aspect_ratio: 1.5,
            },
        ),
        (
            "voronoi_plane",
            Tessellation::VoronoiPlane {
                max_cells,
                aspect_ratio: 1.5,
            },
        ),
        (
            "torus_hex",
            Tessellation::TorusHex {
                max_cells,
                aspect_ratio: 2.5,
                jitter,
            },
        ),
        (
            "voronoi_torus",
            Tessellation::VoronoiTorus {
                max_cells,
                aspect_ratio: 2.5,
            },
        ),
        (
            "ring_hex",
            Tessellation::RingHex {
                max_cells,
                width_ratio,
                overshoot,
                jitter,
            },
        ),
        (
            "voronoi_ring",
            Tessellation::VoronoiRing {
                max_cells,
                width_ratio,
                overshoot,
            },
        ),
        (
            "wrap_hex",
            Tessellation::WrapHex {
                max_cells,
                aspect_ratio: 1.5,
                jitter,
            },
        ),
        (
            "voronoi_wrap",
            Tessellation::VoronoiWrap {
                max_cells,
                aspect_ratio: 1.5,
            },
        ),
    ]
}

/// Draws one world for each tessellation.
fn topologies(out: &Path) -> Result<(), Box<dyn Error>> {
    std::fs::create_dir_all(out)?;
    for (name, tessellation) in tessellations(150_000, DEFAULT_JITTER) {
        let world = build(tessellation, WorldPreset::Continents)?;
        let (graph, colors) = (&world.graph, relief(&world));
        let image = match tessellation {
            Tessellation::GoldbergSphere { .. }
            | Tessellation::QuadSphere { .. }
            | Tessellation::VoronoiSphere { .. } => {
                let longitude = most_land(&world, |a| direction(a, 0.25));
                globe(graph, &colors, 480, longitude, false)
            }
            Tessellation::PlanarHex { aspect_ratio, .. }
            | Tessellation::PlanarSquare { aspect_ratio, .. }
            | Tessellation::VoronoiPlane { aspect_ratio, .. }
            | Tessellation::WrapHex { aspect_ratio, .. }
            | Tessellation::VoronoiWrap { aspect_ratio, .. } => {
                plane(graph, &colors, 480, aspect_ratio)
            }
            Tessellation::TorusHex { aspect_ratio, .. }
            | Tessellation::VoronoiTorus { aspect_ratio, .. } => {
                torus(graph, &colors, 480, 344, aspect_ratio)
            }
            Tessellation::RingHex { .. } | Tessellation::VoronoiRing { .. } => {
                let turn = most_land(&world, |a| Vec3::new(libm::sinf(a), 0.0, -libm::cosf(a)));
                ring(graph, &colors, 480, 336, turn)
            }
            _ => unreachable!("the gallery has no other tessellation"),
        };
        image.save(&out.join(name).with_extension("png"))?;
    }
    Ok(())
}

fn goldberg(max_cells: usize) -> Tessellation {
    Tessellation::GoldbergSphere {
        max_cells,
        jitter: DEFAULT_JITTER,
    }
}

fn build(tessellation: Tessellation, preset: WorldPreset) -> Result<GeneratedWorld, WorldgenError> {
    PlanetBuilder::new(tessellation, SEED)
        .with_config(WorldgenConfig::preset(preset))
        .build()
}

/// Draws the bare cells of a tiny graph of each tessellation as an SVG icon.
fn icons(out: &Path) -> Result<(), Box<dyn Error>> {
    std::fs::create_dir_all(out)?;
    for (name, tessellation) in tessellations(170, 0.0) {
        let path = out.join(name).with_extension("svg");
        std::fs::write(&path, icon(&WorldGraph::new(tessellation, SEED, None)?))?;
        println!("wrote {}", path.display());
    }
    Ok(())
}

/// Orthographic view of the cells of `graph` from above, or face on for a plane, with the outer
/// face of a ring in grey and a map that wraps repeated paler on its sides.
fn icon(graph: &WorldGraph) -> String {
    const WIDTH: f32 = 120.0;
    const HEIGHT: f32 = 90.0;
    let view = Vec3::new(0.0, 0.6, 0.8);
    let up = view.cross(Vec3::X);
    let sun = (view * 0.8 - Vec3::X * 0.45 + up * 0.45).normalize();
    let tessellation = graph.tessellation();
    let place = |p: Vec3| match tessellation {
        Tessellation::TorusHex { aspect_ratio, .. }
        | Tessellation::VoronoiTorus { aspect_ratio, .. } => {
            let (sin, cos) = libm::sincosf(PI * (p.y + 0.5));
            let around = direction(PI * p.x / aspect_ratio, 0.0);
            around * (aspect_ratio + cos) + Vec3::Y * sin
        }
        Tessellation::PlanarHex { .. }
        | Tessellation::PlanarSquare { .. }
        | Tessellation::VoronoiPlane { .. }
        | Tessellation::WrapHex { .. }
        | Tessellation::VoronoiWrap { .. } => Vec3::X * p.x + up * p.y,
        _ => p,
    };
    let is_ring = matches!(
        tessellation,
        Tessellation::RingHex { .. } | Tessellation::VoronoiRing { .. }
    );
    let period = match tessellation {
        Tessellation::WrapHex { aspect_ratio, .. }
        | Tessellation::VoronoiWrap { aspect_ratio, .. } => 2.0 * aspect_ratio,
        _ => 0.0,
    };
    let corners: Vec<Vec3> = graph.dual_vertices().iter().map(|&p| place(p)).collect();
    let (min, max) = corners
        .iter()
        .fold((Vec3::MAX, Vec3::MIN), |(min, max), &p| {
            let p = Vec3::new(p.dot(Vec3::X), -p.dot(up), 0.0);
            (min.min(p), max.max(p))
        });
    // Leaves an eighth of the map on each side for its repetitions.
    let scale =
        ((WIDTH - 2.0) / (max.x - min.x + period / 4.0)).min((HEIGHT - 2.0) / (max.y - min.y));
    let middle = (min + max) / 2.0;

    let mut cells = Vec::new();
    let copies: &[f32] = if period > 0.0 {
        &[0.0, -1.0, 1.0]
    } else {
        &[0.0]
    };
    for (i, &copy) in (0..graph.cell_count()).flat_map(|i| copies.iter().map(move |c| (i, c))) {
        let x = graph.cell_position()[i as usize].x;
        let polygon: Vec<Vec3> = graph
            .cell_polygon(CellId(i))
            .iter()
            .map(|&k| {
                let mut p = corners[k as usize];
                if period > 0.0 {
                    p.x += period * (copy - ((p.x - x) / period).round());
                }
                p
            })
            .collect();
        let center = polygon.iter().sum::<Vec3>() / polygon.len() as f32;
        if copy != 0.0 && center.x.abs() > 0.7 * period {
            continue;
        }
        let normal: Vec3 = (0..polygon.len())
            .map(|k| (polygon[k] - center).cross(polygon[(k + 1) % polygon.len()] - center))
            .sum();
        let front = normal.dot(view) > 0.0;
        let color = if front || !is_ring {
            lit(
                [84, 160, 214],
                0.55 + 0.5 * normal.normalize().dot(sun).max(0.0),
            )
        } else {
            [110.0, 118.0, 132.0]
        };
        let pale = if copy == 0.0 { 0.0 } else { 0.6 };
        let [r, g, b] = color.map(|c| (c + (255.0 - c) * pale) as u8);
        let points: Vec<String> = polygon
            .iter()
            .map(|p| {
                let x = (p.dot(Vec3::X) - middle.x) * scale + WIDTH / 2.0;
                let y = (-p.dot(up) - middle.y) * scale + HEIGHT / 2.0;
                format!("{x:.1},{y:.1}")
            })
            .collect();
        let path = format!(
            "<path fill=\"#{r:02x}{g:02x}{b:02x}\" d=\"M{}z\"/>\n",
            points.join(" ")
        );
        cells.push((center.dot(view), path));
    }
    // The farthest first, so that the nearest cover them.
    cells.sort_by(|a, b| a.0.total_cmp(&b.0));
    let cells: String = cells.into_iter().map(|(_, path)| path).collect();
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {WIDTH} {HEIGHT}\" \
         stroke=\"#17344f\" stroke-linejoin=\"round\">\n{cells}</svg>\n"
    )
}

/// Point of the unit sphere, with longitude growing eastwards.
fn direction(longitude: f32, latitude: f32) -> Vec3 {
    let (sin, cos) = libm::sincosf(longitude);
    let (height, radius) = libm::sincosf(latitude);
    Vec3::new(radius * cos, height, -radius * sin)
}

/// Angle whose `view` direction faces the most land cells.
fn most_land(world: &GeneratedWorld, view: impl Fn(f32) -> Vec3) -> f32 {
    let cells = world.graph.cell_position().iter();
    let land: Vec<Vec3> = cells
        .zip(world.elevation.cell_is_ocean())
        .filter(|&(_, &ocean)| !ocean)
        .map(|(&p, _)| p)
        .collect();
    let in_view = |k: &i32| {
        let v = view(*k as f32 * 0.1);
        land.iter().filter(|p| p.dot(v) > 0.5).count()
    };
    (0..63).max_by_key(in_view).unwrap_or(0) as f32 * 0.1
}

/// Biome colors with the ocean by depth, the main rivers and relief lit from the north-west.
fn relief(world: &GeneratedWorld) -> Vec<[u8; 3]> {
    let graph = &world.graph;
    let height = world.hydrology.cell_elevation();
    let biomes = &WorldgenConfig::default().biomes.biomes;
    let spacing = (graph.cell_area().iter().sum::<f32>() / graph.cell_count() as f32).sqrt();
    let mut colors = debug_export::colors(world, "biomes");
    for (i, color) in colors.iter_mut().enumerate() {
        if world.elevation.cell_is_ocean()[i] {
            if biomes[usize::from(world.biomes.cell_biome()[i])].name != "sea ice" {
                let t = (-height[i]).clamp(0.0, 1.0).sqrt();
                *color = [80.0 - 62.0 * t, 145.0 - 95.0 * t, 200.0 - 95.0 * t].map(|c| c as u8);
            }
            continue;
        }
        if world.hydrology.cell_is_river()[i] && world.hydrology.cell_strahler()[i] >= 3 {
            *color = [60, 130, 210];
        }
        let (mut gradient, mut degree) = (Vec3::ZERO, 0.0);
        for (edge, j) in graph.neighbors(CellId(i as u32)) {
            let edge = edge.id();
            let rise = height[j.0 as usize].max(0.0) - height[i].max(0.0);
            gradient += graph.edge_direction()[edge] * (rise / graph.edge_distance()[edge]);
            degree += 1.0;
        }
        let (east, north) = (graph.cell_tangent_east()[i], graph.cell_tangent_north()[i]);
        let slope = gradient.dot(east - north) * 2.0 / degree;
        let light = 1.0 + (slope * spacing * 5.0).clamp(-0.45, 0.35);
        *color = color.map(|c| (f32::from(c) * light) as u8);
    }
    colors
}

/// RGBA image, with the color premultiplied by the alpha in [0, 1].
struct Image {
    width: usize,
    height: usize,
    pixels: Vec<[f32; 4]>,
}

impl Image {
    /// Averages `color(x, y)` over the samples of each pixel; `None` is transparent.
    fn render(
        width: usize,
        height: usize,
        mut color: impl FnMut(f32, f32) -> Option<[f32; 3]>,
    ) -> Self {
        let mut pixels = vec![[0.0; 4]; width * height];
        let weight = 1.0 / (SAMPLES * SAMPLES) as f32;
        for row in 0..height * SAMPLES {
            for col in 0..width * SAMPLES {
                let [x, y] = [col, row].map(|k| (k as f32 + 0.5) / SAMPLES as f32);
                if let Some([r, g, b]) = color(x, y) {
                    let pixel = &mut pixels[row / SAMPLES * width + col / SAMPLES];
                    for (sum, c) in pixel.iter_mut().zip([r, g, b, 1.0]) {
                        *sum += c * weight;
                    }
                }
            }
        }
        Self {
            width,
            height,
            pixels,
        }
    }

    fn save(&self, path: &Path) -> Result<(), Box<dyn Error>> {
        let bytes: Vec<u8> = self
            .pixels
            .iter()
            .flat_map(|&[r, g, b, a]| {
                let [r, g, b] = [r, g, b].map(|c| (c / a.max(f32::MIN_POSITIVE)) as u8);
                [r, g, b, (a * 255.0) as u8]
            })
            .collect();
        let file = BufWriter::new(File::create(path)?);
        let mut encoder = png::Encoder::new(file, self.width as u32, self.height as u32);
        encoder.set_color(png::ColorType::Rgba);
        encoder.set_depth(png::BitDepth::Eight);
        encoder.set_compression(png::Compression::Best);
        encoder.set_adaptive_filter(png::AdaptiveFilterType::Adaptive);
        let mut writer = encoder.write_header()?;
        writer.write_image_data(&bytes)?;
        writer.finish()?;
        println!("wrote {}", path.display());
        Ok(())
    }
}

/// Lays out images of the same size in rows of `cols`, `gap` transparent pixels apart.
fn grid(images: &[Image], cols: usize, gap: usize) -> Image {
    let (w, h) = (images[0].width, images[0].height);
    let rows = images.len().div_ceil(cols);
    let (width, height) = (cols * (w + gap) - gap, rows * (h + gap) - gap);
    let mut pixels = vec![[0.0; 4]; width * height];
    for (i, image) in images.iter().enumerate() {
        let start = i / cols * (h + gap) * width + i % cols * (w + gap);
        for (row, line) in image.pixels.chunks(w).enumerate() {
            pixels[start + row * width..][..w].copy_from_slice(line);
        }
    }
    Image {
        width,
        height,
        pixels,
    }
}

/// Moves `cell` to the cell nearest to `target`, walking the graph.
fn walk(graph: &WorldGraph, cell: &mut u32, target: Vec3) {
    let distance = |i: u32| debug_export::distance_squared(graph, i, target);
    loop {
        let next = graph
            .neighbors(CellId(*cell))
            .map(|(_, j)| j.0)
            .min_by(|&a, &b| distance(a).total_cmp(&distance(b)))
            .expect("cells have neighbors");
        if distance(next) >= distance(*cell) {
            return;
        }
        *cell = next;
    }
}

/// Distance of `point` from the closest side of the polygon of `cell` on a sphere, negative
/// outside of it.
fn border_distance(graph: &WorldGraph, cell: u32, point: Vec3) -> f32 {
    let polygon = graph.cell_polygon(CellId(cell));
    let corner = |k: usize| graph.dual_vertices()[polygon[k % polygon.len()] as usize];
    (0..polygon.len())
        .map(|k| {
            let side = corner(k).cross(corner(k + 1)).normalize();
            point.dot(side)
        })
        .fold(f32::MAX, f32::min)
}

fn lit(color: [u8; 3], light: f32) -> [f32; 3] {
    color.map(|c| (f32::from(c) * light).min(255.0))
}

/// Orthographic view of a sphere from above `longitude`, with the cell outlines on request.
fn globe(
    graph: &WorldGraph,
    colors: &[[u8; 3]],
    size: usize,
    longitude: f32,
    outlines: bool,
) -> Image {
    let view = direction(longitude, 0.3);
    let right = Vec3::Y.cross(view).normalize();
    let up = view.cross(right);
    let sun = (view * 0.8 - right * 0.45 + up * 0.45).normalize();
    let radius = size as f32 / 2.0;
    let mut cell = 0;
    Image::render(size, size, |x, y| {
        let (x, y) = ((x - radius) / (radius - 1.0), (radius - y) / (radius - 1.0));
        let depth = 1.0 - x * x - y * y;
        if depth < 0.0 {
            return None;
        }
        let point = right * x + up * y + view * depth.sqrt();
        walk(graph, &mut cell, point);
        let mut outline = false;
        if outlines {
            // The polygon holding the point is not always the one of the nearest center.
            let (border, holder) = graph
                .neighbors(CellId(cell))
                .map(|(_, j)| j.0)
                .chain([cell])
                .map(|i| (border_distance(graph, i, point), i))
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .expect("the cell itself is a candidate");
            cell = holder;
            outline = border < 0.045 * graph.cell_area()[cell as usize].sqrt();
        }
        let light = 0.45 + 0.65 * point.dot(sun).max(0.0);
        Some(lit(
            colors[cell as usize],
            if outline { 0.6 * light } else { light },
        ))
    })
}

/// Equirectangular map of a sphere.
fn map(graph: &WorldGraph, colors: &[[u8; 3]], width: usize) -> Image {
    let scale = TAU / width as f32;
    let mut cell = 0;
    Image::render(width, width / 2, |x, y| {
        walk(
            graph,
            &mut cell,
            direction(x * scale - PI, PI / 2.0 - y * scale),
        );
        Some(lit(colors[cell as usize], 1.0))
    })
}

/// Plane seen from above.
fn plane(graph: &WorldGraph, colors: &[[u8; 3]], width: usize, aspect_ratio: f32) -> Image {
    let scale = 2.0 * aspect_ratio / width as f32;
    let mut cell = 0;
    Image::render(width, (width as f32 / aspect_ratio) as usize, |x, y| {
        let point = Vec3::new(x * scale - aspect_ratio, 1.0 - y * scale, 0.0);
        walk(graph, &mut cell, point);
        Some(lit(colors[cell as usize], 1.0))
    })
}

/// Orthographic view of a torus rolled up into a doughnut with a tube of radius 1, its north pole
/// row on top.
fn torus(
    graph: &WorldGraph,
    colors: &[[u8; 3]],
    width: usize,
    height: usize,
    aspect_ratio: f32,
) -> Image {
    let reach = aspect_ratio + 1.0;
    let view = Vec3::new(0.0, 0.6, 0.8);
    let up = view.cross(Vec3::X);
    let sun = (view * 0.8 - Vec3::X * 0.45 + up * 0.45).normalize();
    let scale = 2.0 * reach / (width - 2) as f32;
    let mut cell = 0;
    Image::render(width, height, |x, y| {
        let (x, y) = (x - width as f32 / 2.0, height as f32 / 2.0 - y);
        let mut point = (Vec3::X * x + up * y) * scale + view * reach;
        // Steps along the ray by the distance from the surface, until it is reached or passed.
        let normal = loop {
            let axis = Vec3::new(point.x, 0.0, point.z).normalize_or_zero() * aspect_ratio;
            let distance = point.distance(axis) - 1.0;
            if distance < 1e-3 {
                break point - axis;
            }
            point -= view * distance;
            if point.dot(view) < -reach {
                return None;
            }
        };
        let around = libm::atan2f(-point.z, point.x);
        let outwards = libm::hypotf(point.x, point.z) - aspect_ratio;
        let tube = libm::atan2f(point.y, outwards);
        let flat = Vec3::new(aspect_ratio * around / PI, tube / PI - 0.5, 0.0);
        let light = 0.45 + 0.65 * normal.dot(sun).max(0.0);
        walk(graph, &mut cell, flat);
        Some(lit(colors[cell as usize], light))
    })
}

/// Perspective view of a ring turned by `turn`: the world on the inner face, a bare hull on the
/// outer one.
fn ring(graph: &WorldGraph, colors: &[[u8; 3]], width: usize, height: usize, turn: f32) -> Image {
    let half = graph
        .cell_position()
        .iter()
        .fold(0.0, |m: f32, p| m.max(p.y.abs()));
    let view = Vec3::new(0.0, 0.55, 1.0).normalize();
    let eye = view * 5.2;
    let up = view.cross(Vec3::X);
    let sun = Vec3::new(-0.5, 0.3, 0.8).normalize();
    let scale = 0.45 / width as f32;
    let (sin, cos) = libm::sincosf(turn);
    let mut cell = 0;
    Image::render(width, height, |x, y| {
        let (x, y) = (x - width as f32 / 2.0, height as f32 * 0.46 - y);
        let ray = (Vec3::X * x + up * y) * scale - view;
        // Intersections of the ray with the cylinder of radius 1, the outer face first.
        let a = ray.x * ray.x + ray.z * ray.z;
        let b = eye.x * ray.x + eye.z * ray.z;
        let c = eye.x * eye.x + eye.z * eye.z - 1.0;
        let root = b * b - a * c;
        if root < 0.0 {
            return None;
        }
        let hull = eye + ray * ((-b - root.sqrt()) / a);
        if hull.y.abs() <= half {
            let light = Vec3::new(hull.x, 0.0, hull.z).dot(sun).max(0.0);
            return Some(lit([70, 76, 88], 0.35 + 0.75 * light));
        }
        let inner = eye + ray * ((-b + root.sqrt()) / a);
        if inner.y.abs() > half {
            return None;
        }
        let turned = Vec3::new(
            inner.x * cos - inner.z * sin,
            inner.y,
            inner.x * sin + inner.z * cos,
        );
        walk(graph, &mut cell, turned);
        let light = -Vec3::new(inner.x, 0.0, inner.z).dot(sun);
        Some(lit(colors[cell as usize], 0.7 + 0.35 * light.max(0.0)))
    })
}
