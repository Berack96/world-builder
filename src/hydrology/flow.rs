//! Discharge, river visibility and Strahler order on the drainage forest.

use super::NONE;

/// Cells ordered so that each comes before the cell it drains to (Kahn's algorithm on the
/// drainage forest, sources taken by ascending id).
pub(super) fn upstream_order(down: &[u32]) -> Vec<u32> {
    let mut pending = vec![0u32; down.len()];
    for &t in down {
        if t != NONE {
            pending[t as usize] += 1;
        }
    }
    let mut order: Vec<u32> = (0..down.len() as u32)
        .filter(|&i| pending[i as usize] == 0)
        .collect();
    let mut next = 0;
    while let Some(&c) = order.get(next) {
        next += 1;
        let t = down[c as usize];
        if t != NONE {
            pending[t as usize] -= 1;
            if pending[t as usize] == 0 {
                order.push(t);
            }
        }
    }
    debug_assert_eq!(order.len(), down.len(), "the drainage has a cycle");
    order
}

/// Water reaching each cell: its own `water` plus what drains into it, in `order`. Lake cells
/// carry their net water (rain minus evaporation) and only what is left leaves the lake.
pub(super) fn accumulate(order: &[u32], down: &[u32], lake: &[u32], water: &[f32]) -> Vec<f32> {
    let mut discharge = water.to_vec();
    for &c in order {
        let (c, t) = (c as usize, down[c as usize]);
        if t == NONE {
            continue;
        }
        let out = if lake[c] != NONE && lake[t as usize] != lake[c] {
            discharge[c].max(0.0)
        } else {
            discharge[c]
        };
        discharge[t as usize] += out;
    }
    discharge
}

/// Cells from the first one whose discharge reaches `threshold` at an elevation of at least
/// `min_source`, down to the mouth, and up from there along the largest tributary off the lakes
/// while its discharge reaches `head`.
pub(super) fn visible(
    order: &[u32],
    down: &[u32],
    discharge: &[f32],
    elevation: &[f32],
    lake: &[u32],
    is_ocean: &[bool],
    (threshold, min_source, head): (f32, f32, f32),
) -> Vec<bool> {
    let mut visible = vec![false; down.len()];
    let mut largest = vec![NONE; down.len()];
    for &c in order {
        let c = c as usize;
        if is_ocean[c] {
            continue;
        }
        visible[c] |= discharge[c] >= threshold && elevation[c] >= min_source;
        let t = down[c];
        if t == NONE || is_ocean[t as usize] {
            continue;
        }
        let t = t as usize;
        // A lake's outflow is a river, however much of its inflow the lake evaporates.
        visible[t] |= visible[c] || (lake[c] != NONE && lake[t] != lake[c]);
        let l = largest[t];
        if lake[c] == NONE && (l == NONE || discharge[c].total_cmp(&discharge[l as usize]).is_gt())
        {
            largest[t] = c as u32;
        }
    }
    // Downstream first, so each head keeps climbing.
    for &c in order.iter().rev() {
        let l = largest[c as usize];
        if visible[c as usize] && l != NONE && discharge[l as usize] >= head {
            visible[l as usize] = true;
        }
    }
    visible
}

/// Strahler order of each river cell (0 elsewhere): 1 at the sources, the highest order
/// flowing in, plus one where two rivers of that order meet.
pub(super) fn strahler(order: &[u32], down: &[u32], is_river: &[bool]) -> Vec<u8> {
    let mut strahler = vec![0u8; down.len()];
    let mut highest = vec![0u8; down.len()];
    let mut meet = vec![false; down.len()];
    for &c in order {
        let c = c as usize;
        if !is_river[c] {
            continue;
        }
        strahler[c] = match (highest[c], meet[c]) {
            (0, _) => 1,
            (h, true) => h.saturating_add(1),
            (h, false) => h,
        };
        let t = down[c];
        if t != NONE && is_river[t as usize] {
            let t = t as usize;
            if strahler[c] > highest[t] {
                highest[t] = strahler[c];
                meet[t] = false;
            } else if strahler[c] == highest[t] {
                meet[t] = true;
            }
        }
    }
    strahler
}
