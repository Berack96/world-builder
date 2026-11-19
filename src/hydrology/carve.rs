//! Outlets carved through the spurious depressions (priority-flood by carving, Barnes et al.
//! 2014): a channel descending from the spill point until the terrain falls below the floor of
//! the depression.

use super::NONE;
use super::flood::Drainage;

/// Lowers the cells downstream of each spurious depression's spill point to just below its
/// floor, each step lower than the previous one, by at most `max_drop` per cell and never
/// below sea level.
pub(super) fn carve(elevation: &mut [f32], drainage: &Drainage, is_ocean: &[bool], max_drop: f32) {
    let mut lowered = vec![f32::INFINITY; elevation.len()];
    for &(spill, floor) in &drainage.spurious {
        let mut cursor = spill as usize;
        let mut target = floor.next_down();
        while target >= 0.0 {
            let height = elevation[cursor];
            if height <= target {
                break;
            }
            lowered[cursor] = lowered[cursor].min(target.max(height - max_drop));
            target = target.next_down();
            let next = drainage.down[cursor];
            if next == NONE || is_ocean[next as usize] {
                break;
            }
            cursor = next as usize;
        }
    }
    for (height, low) in elevation.iter_mut().zip(lowered) {
        *height = height.min(low);
    }
}
