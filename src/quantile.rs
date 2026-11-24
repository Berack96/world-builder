//! Area-weighted quantiles of per-cell fields.

/// Value below which lies `fraction` of the total area: cells sorted by value (ties by index)
/// and areas accumulated in that order.
pub(crate) fn area_quantile(values: &[f32], areas: &[f32], fraction: f32) -> f32 {
    area_quantiles(values, areas, [fraction])[0]
}

/// [`area_quantile`] of each fraction, sorting the cells once.
pub(crate) fn area_quantiles<const N: usize>(
    values: &[f32],
    areas: &[f32],
    fractions: [f32; N],
) -> [f32; N] {
    // Value bits flipped so that integers compare like `total_cmp`, then the index: unique
    // keys, so an unstable sort gives the same order.
    let mut keys: Vec<u64> = values
        .iter()
        .enumerate()
        .map(|(i, &v)| {
            let bits = v.to_bits();
            let ordered = if bits >> 31 == 1 {
                !bits
            } else {
                bits | 1 << 31
            };
            u64::from(ordered) << 32 | i as u64
        })
        .collect();
    keys.sort_unstable();
    let order: Vec<u32> = keys.into_iter().map(|key| key as u32).collect();
    let total: f64 = areas.iter().map(|&a| f64::from(a)).sum();
    fractions.map(|fraction| {
        let target = total * f64::from(fraction.clamp(0.0, 1.0));
        let mut accumulated = 0.0;
        for &i in &order {
            accumulated += f64::from(areas[i as usize]);
            if accumulated >= target {
                return values[i as usize];
            }
        }
        order.last().map_or(0.0, |&i| values[i as usize])
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantiles_follow_total_cmp_and_index() {
        let values = [
            1.5,
            -0.0,
            f32::NAN,
            0.0,
            -2.0,
            f32::NEG_INFINITY,
            1.5,
            f32::INFINITY,
            -f32::NAN,
            f32::MIN_POSITIVE,
        ];
        let mut expected: Vec<usize> = (0..values.len()).collect();
        expected.sort_by(|&a, &b| values[a].total_cmp(&values[b]).then(a.cmp(&b)));
        let areas = [1.0; 10];
        for (k, &i) in expected.iter().enumerate() {
            let quantile = area_quantile(&values, &areas, (k as f32 + 0.5) / 10.0);
            assert_eq!(quantile.to_bits(), values[i].to_bits());
        }
    }
}
