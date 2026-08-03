//! Counter-based deterministic randomness.
//!
//! There is no RNG *state* anywhere in the universe. Randomness is a pure
//! function of where and when you ask for it, which is what makes lazy
//! generation possible: star 4921 of galaxy 17 can be computed without ever
//! having touched stars 0..4920.
//!
//! All arithmetic is integer and wrapping, so this is bit-identical on every
//! target by construction.

const GOLDEN: u64 = 0x9e37_79b9_7f4a_7c15;
const MUL1: u64 = 0xbf58_476d_1ce4_e5b9;
const MUL2: u64 = 0x94d0_49bb_1331_11eb;

/// SplitMix64 finalizer (Steele, Lea & Flood, 2014).
///
/// A strong 64-bit avalanche: one input bit flipped changes each output bit
/// with probability ~0.5. That property is what lets us fold universe
/// coordinates together without them interfering.
#[inline]
pub const fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_add(GOLDEN);
    z = (z ^ (z >> 30)).wrapping_mul(MUL1);
    z = (z ^ (z >> 27)).wrapping_mul(MUL2);
    z ^ (z >> 31)
}

/// Derive a random 64-bit value from a point in universe-space.
///
/// `purpose` separates independent draws at the same point: asking for a
/// star's mass and its orbital phase at the same tick must not correlate.
#[inline]
pub const fn stream(seed: u64, entity: u64, tick: u64, purpose: u64) -> u64 {
    let mut h = mix(seed);
    h = mix(h ^ entity);
    h = mix(h ^ tick);
    mix(h ^ purpose)
}

/// Map raw bits to a float in `[0, 1)`.
///
/// Takes the top 53 bits (the f64 significand width) and divides by 2^53.
/// Both the conversion and the division are exact in IEEE 754, so this adds
/// no platform-dependent rounding.
#[inline]
pub fn unit(bits: u64) -> f64 {
    (bits >> 11) as f64 / (1u64 << 53) as f64
}
