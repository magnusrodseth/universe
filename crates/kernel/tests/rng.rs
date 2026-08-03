//! Seam: `rng::{mix, stream, unit}`.
//!
//! Expected values come from `scripts/oracle_rng.mjs`, an independent
//! JS/BigInt implementation written from the published SplitMix64 definition.
//! `mix(0) == 0xe220a8397b1dcdaf` is the canonical published test vector for
//! SplitMix64 seeded with 0, which anchors the oracle to the real algorithm
//! rather than to our own code.

use universe_kernel::rng;

#[test]
fn mix_matches_published_splitmix64_vectors() {
    assert_eq!(rng::mix(0x0), 0xe220a8397b1dcdaf);
    assert_eq!(rng::mix(0x1), 0x910a2dec89025cc1);
    assert_eq!(rng::mix(0x2), 0x975835de1c9756ce);
    assert_eq!(rng::mix(u64::MAX), 0xe4d971771b652c20);
}

#[test]
fn stream_matches_oracle_vectors() {
    assert_eq!(rng::stream(0, 0, 0, 0), 0x2130748aaac80268);
    assert_eq!(rng::stream(1, 0, 0, 0), 0xe28195ddd9ee4956);
    assert_eq!(rng::stream(0, 1, 0, 0), 0xd1c0270687984b37);
    assert_eq!(rng::stream(0, 0, 1, 0), 0xd9eef7f073d37c42);
    assert_eq!(rng::stream(0, 0, 0, 1), 0x2a4f111b3be57715);
    assert_eq!(rng::stream(42, 7, 1000, 3), 0x2ca05e1690acd361);
    assert_eq!(
        rng::stream(0xdead_beef_cafe_babe, 999, 123_456_789, 17),
        0x2cbe2d47a793035b
    );
}

/// Each coordinate must actually reach the output. A `stream` that silently
/// dropped, say, `purpose` would still look random; this is what catches it.
#[test]
fn every_coordinate_changes_the_output() {
    let base = rng::stream(5, 5, 5, 5);
    assert_ne!(base, rng::stream(6, 5, 5, 5), "seed ignored");
    assert_ne!(base, rng::stream(5, 6, 5, 5), "entity ignored");
    assert_ne!(base, rng::stream(5, 5, 6, 5), "tick ignored");
    assert_ne!(base, rng::stream(5, 5, 5, 6), "purpose ignored");
}

/// The whole architecture rests on this: randomness is addressable, so any
/// point in the universe can be computed without simulating its neighbours.
#[test]
fn stream_is_addressable_not_sequential() {
    let direct = rng::stream(99, 12345, 6_000_000, 2);
    let after_unrelated_draws: Vec<u64> = (0..1000).map(|i| rng::stream(99, i, 17, 0)).collect();
    assert_eq!(after_unrelated_draws.len(), 1000);
    assert_eq!(
        direct,
        rng::stream(99, 12345, 6_000_000, 2),
        "drawing elsewhere in the universe must not perturb this point"
    );
}

#[test]
fn unit_lands_in_half_open_zero_one() {
    assert_eq!(rng::unit(0), 0.0);
    assert!(rng::unit(u64::MAX) < 1.0);
    for i in 0..10_000u64 {
        let u = rng::unit(rng::stream(7, i, 0, 0));
        assert!((0.0..1.0).contains(&u), "unit out of range: {u}");
    }
}

#[test]
fn unit_matches_oracle_vectors() {
    assert_eq!(rng::unit(rng::stream(0, 0, 0, 0)), 0.1296456182997474);
    assert_eq!(rng::unit(rng::stream(42, 7, 1000, 3)), 0.17432201434046424);
}
