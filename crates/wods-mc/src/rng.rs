use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};

/// Identifies a family of RNG streams; one stream per `sample_index`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct StreamKey {
    pub run_seed: u64,
    pub tile_id: u64,
    pub query_id: u64,
}

#[inline]
fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Independent, reproducible stream for one walk.
#[inline]
pub fn walk_rng(key: StreamKey, sample_index: u64) -> Xoshiro256PlusPlus {
    let mut h = splitmix64(key.run_seed);
    h = splitmix64(h ^ key.tile_id);
    h = splitmix64(h ^ key.query_id);
    h = splitmix64(h ^ sample_index);
    Xoshiro256PlusPlus::seed_from_u64(h)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::RngCore;

    #[test]
    fn streams_are_reproducible_and_distinct() {
        let k = StreamKey { run_seed: 7, tile_id: 1, query_id: 2 };
        assert_eq!(walk_rng(k, 5).next_u64(), walk_rng(k, 5).next_u64());
        assert_ne!(walk_rng(k, 5).next_u64(), walk_rng(k, 6).next_u64());
        let k2 = StreamKey { tile_id: 2, query_id: 1, ..k };
        assert_ne!(walk_rng(k, 5).next_u64(), walk_rng(k2, 5).next_u64());
    }
}
