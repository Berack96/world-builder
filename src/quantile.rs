//! Area-weighted quantiles of per-cell fields.

use crate::par;

/// Value bits flipped so that unsigned integers compare like `f32::total_cmp`.
#[inline]
fn ordered_bits(v: f32) -> u32 {
    let bits = v.to_bits();
    if bits >> 31 == 1 {
        !bits
    } else {
        bits | (1 << 31)
    }
}

/// Value below which lies `fraction` of the total area: cells sorted by value (ties by index)
/// and areas accumulated in that order.
pub(crate) fn area_quantile(values: &[f32], areas: &[f32], fraction: f32) -> f32 {
    area_quantiles(values, areas, [fraction])[0]
}

/// [`area_quantile`] of each fraction, using a top-11-bit histogram so only the bucket(s)
/// containing a requested quantile are sorted.
pub(crate) fn area_quantiles<const N: usize>(
    values: &[f32],
    areas: &[f32],
    fractions: [f32; N],
) -> [f32; N] {
    if values.is_empty() {
        return [0.0; N];
    }
    if values.len() <= 2048 {
        let mut keys: Vec<u64> = values
            .iter()
            .enumerate()
            .map(|(i, &v)| u64::from(ordered_bits(v)) << 32 | i as u64)
            .collect();
        keys.sort_unstable();
        let total: f64 = areas.iter().map(|&a| f64::from(a)).sum();
        return fractions.map(|fraction| {
            let target = total * f64::from(fraction.clamp(0.0, 1.0));
            let mut accumulated = 0.0;
            for &key in &keys {
                let i = key as u32 as usize;
                accumulated += f64::from(areas[i]);
                if accumulated >= target {
                    return values[i];
                }
            }
            values[*keys.last().expect("values is non-empty") as u32 as usize]
        });
    }

    const BITS: u32 = 11;
    const BUCKETS: usize = 1 << BITS;
    const SHIFT: u32 = 32 - BITS;
    let mut bucket_area = [0.0f64; BUCKETS];
    let mut bucket_count = [0u32; BUCKETS];
    let mut total = 0.0f64;
    for (&v, &a) in values.iter().zip(areas) {
        let b = (ordered_bits(v) >> SHIFT) as usize;
        let a = f64::from(a);
        bucket_area[b] += a;
        bucket_count[b] += 1;
        total += a;
    }

    // Locate the bucket and prefix area for each requested fraction.
    let mut targets = [(0usize, 0.0f64, 0.0f64); N];
    let mut wanted = [false; BUCKETS];
    for (k, &fraction) in fractions.iter().enumerate() {
        let target = total * f64::from(fraction.clamp(0.0, 1.0));
        let mut prefix = 0.0;
        let mut chosen = BUCKETS - 1;
        let mut last_non_empty = 0;
        for b in 0..BUCKETS {
            if bucket_count[b] == 0 {
                continue;
            }
            last_non_empty = b;
            if prefix + bucket_area[b] >= target {
                chosen = b;
                break;
            }
            prefix += bucket_area[b];
        }
        if bucket_count[chosen] == 0 {
            chosen = last_non_empty;
        }
        targets[k] = (chosen, prefix, target);
        wanted[chosen] = true;
    }

    // Collect and sort only the cells falling in a needed bucket (at most N buckets).
    let mut unique_buckets: [usize; N] = [usize::MAX; N];
    let mut unique_len = 0;
    for &(b, _, _) in &targets {
        if !unique_buckets[..unique_len].contains(&b) {
            unique_buckets[unique_len] = b;
            unique_len += 1;
        }
    }
    let mut lists: [Vec<u64>; N] = std::array::from_fn(|idx| {
        if idx < unique_len {
            Vec::with_capacity(bucket_count[unique_buckets[idx]] as usize)
        } else {
            Vec::new()
        }
    });
    for (i, &v) in values.iter().enumerate() {
        let bits = ordered_bits(v);
        let b = (bits >> SHIFT) as usize;
        if wanted[b] {
            let slot = unique_buckets[..unique_len]
                .iter()
                .position(|&u| u == b)
                .expect("bucket is marked wanted");
            lists[slot].push(u64::from(bits) << 32 | i as u64);
        }
    }
    for list in &mut lists[..unique_len] {
        par::sort_unstable(list);
    }

    std::array::from_fn(|k| {
        let (b, mut accumulated, target) = targets[k];
        let slot = unique_buckets[..unique_len]
            .iter()
            .position(|&u| u == b)
            .expect("bucket is present");
        let list = &lists[slot];
        for &key in list {
            let i = key as u32 as usize;
            accumulated += f64::from(areas[i]);
            if accumulated >= target {
                return values[i];
            }
        }
        values[*list.last().expect("chosen bucket is non-empty") as u32 as usize]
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
