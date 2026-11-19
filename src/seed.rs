//! Deterministic sub-seeds and random draws shared by the generation stages.

use glam::{DVec2, DVec3};
use rand_core::Rng;
use rand_pcg::Pcg64;

/// Stage ids for [`sub_seed`].
pub(crate) const TECTONICS: u64 = 1;
pub(crate) const ELEVATION: u64 = 2;
pub(crate) const PLACEMENT: u64 = 3;
pub(crate) const CLIMATE: u64 = 4;

/// Independent seed for one generation stage (SplitMix64 of the world seed and the stage).
pub(crate) fn sub_seed(seed: u64, stage: u64) -> u64 {
    let mut z = seed ^ stage.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Uniform `f64` in `[0, 1)`.
pub(crate) fn unit(rng: &mut Pcg64) -> f64 {
    (rng.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
}

/// Uniform direction on the unit sphere, by rejection in the cube (no trigonometry).
pub(crate) fn unit_vector(rng: &mut Pcg64) -> DVec3 {
    loop {
        let v = DVec3::new(unit(rng), unit(rng), unit(rng)) * 2.0 - 1.0;
        let length_squared = v.length_squared();
        if length_squared > 1e-6 && length_squared <= 1.0 {
            return v / libm::sqrt(length_squared);
        }
    }
}

/// Uniform direction in the plane, by rejection in the square (no trigonometry).
pub(crate) fn unit_vector_2d(rng: &mut Pcg64) -> DVec2 {
    loop {
        let v = DVec2::new(unit(rng), unit(rng)) * 2.0 - 1.0;
        let length_squared = v.length_squared();
        if length_squared > 1e-6 && length_squared <= 1.0 {
            return v / libm::sqrt(length_squared);
        }
    }
}
