//! Surface ocean currents: the wind turned by the Ekman angle, then steered along the coasts.

use std::f32::consts::FRAC_PI_4;

use glam::Vec3;

use super::wind::hemisphere;
use crate::{CellId, WorldGraph};

/// Angle between the wind and the surface current it drives, to the right in the northern
/// hemisphere and to the left in the southern one.
const EKMAN_ANGLE: f32 = FRAC_PI_4;

/// Surface current of each ocean cell (zero elsewhere), at most unit length: the component
/// flowing into each land neighbor is removed in turn, so currents run along the coasts (a
/// later removal can leave a small part flowing into an earlier land neighbor).
pub(super) fn currents(
    graph: &WorldGraph,
    latitude: &[f32],
    wind: &[Vec3],
    is_ocean: &[bool],
) -> Vec<Vec3> {
    let (sin, cos) = (libm::sinf(EKMAN_ANGLE), libm::cosf(EKMAN_ANGLE));
    (0..graph.cell_count() as usize)
        .map(|i| {
            if !is_ocean[i] {
                return Vec3::ZERO;
            }
            let right = wind[i].cross(graph.cell_normal()[i]);
            let mut current = cos * wind[i] + sin * hemisphere(latitude[i]) * right;
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let direction = graph.edge_direction()[edge.id()];
                let into_land = current.dot(direction);
                if !is_ocean[j.0 as usize] && into_land > 0.0 {
                    current -= into_land * direction;
                }
            }
            current
        })
        .collect()
}
