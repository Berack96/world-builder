//! Area-weighted quantiles of per-cell fields.

/// Value below which lies `fraction` of the total area: cells sorted by value (ties by index)
/// and areas accumulated in that order.
pub(crate) fn area_quantile(values: &[f32], areas: &[f32], fraction: f32) -> f32 {
    let mut order: Vec<u32> = (0..values.len() as u32).collect();
    order.sort_by(|&a, &b| {
        values[a as usize]
            .total_cmp(&values[b as usize])
            .then(a.cmp(&b))
    });
    let total: f64 = areas.iter().map(|&a| f64::from(a)).sum();
    let target = total * f64::from(fraction.clamp(0.0, 1.0));
    let mut accumulated = 0.0;
    for &i in &order {
        accumulated += f64::from(areas[i as usize]);
        if accumulated >= target {
            return values[i as usize];
        }
    }
    order.last().map_or(0.0, |&i| values[i as usize])
}
