//! Seam: `space::{Vec3, Pos}`.
//!
//! The point of `Pos` is that it holds a universe-sized coordinate space
//! while keeping sub-millimetre precision locally. The tests here are written
//! to fail loudly if someone "simplifies" it back to three f64s.

use universe_kernel::space::{Pos, SECTOR_SIZE_M, Vec3};

#[test]
fn vec3_norm_is_euclidean() {
    // 3-4-5 triangle: an independent fact, not a restatement of the code.
    assert_eq!(Vec3::new(3.0, 4.0, 0.0).norm(), 5.0);
    // 1-2-2 -> 3
    assert_eq!(Vec3::new(1.0, 2.0, 2.0).norm(), 3.0);
    assert_eq!(Vec3::ZERO.norm(), 0.0);
}

#[test]
fn sector_size_is_a_power_of_two() {
    // Exactness of sector<->local conversion depends on this.
    assert_eq!(SECTOR_SIZE_M, 2f64.powi(40));
    assert_eq!(SECTOR_SIZE_M.to_bits().trailing_zeros(), 52);
}

#[test]
fn local_coordinates_are_normalised_into_range() {
    let p = Pos::new([0, 0, 0], Vec3::new(SECTOR_SIZE_M * 2.5, -1.0, 0.0));
    assert_eq!(p.sector(), [2, -1, 0]);
    assert_eq!(p.local().x, SECTOR_SIZE_M * 0.5);
    assert_eq!(p.local().y, SECTOR_SIZE_M - 1.0);
    for axis in [p.local().x, p.local().y, p.local().z] {
        assert!((0.0..SECTOR_SIZE_M).contains(&axis));
    }
}

#[test]
fn displacement_is_exact_across_a_sector_boundary() {
    // Two points 2 m apart, straddling a boundary.
    let a = Pos::new([0, 0, 0], Vec3::new(SECTOR_SIZE_M - 1.0, 0.0, 0.0));
    let b = Pos::new([1, 0, 0], Vec3::new(1.0, 0.0, 0.0));
    assert_eq!(b.displacement_from(a), Vec3::new(2.0, 0.0, 0.0));
    assert_eq!(a.displacement_from(b), Vec3::new(-2.0, 0.0, 0.0));
}

#[test]
fn offset_round_trips_through_a_boundary() {
    let start = Pos::new([5, 0, 0], Vec3::new(10.0, 0.0, 0.0));
    let moved = start.offset(Vec3::new(-20.0, 0.0, 0.0));
    assert_eq!(moved.sector(), [4, 0, 0]);
    assert_eq!(moved.displacement_from(start), Vec3::new(-20.0, 0.0, 0.0));
    assert_eq!(moved.offset(Vec3::new(20.0, 0.0, 0.0)), start);
}

/// This is the test that justifies the whole type existing.
///
/// At ~1.1e26 m from the origin (roughly observable-universe scale), two
/// points one metre apart must still be one metre apart. Naive absolute f64
/// coordinates collapse them to the same point.
#[test]
fn metre_scale_precision_survives_at_universe_scale() {
    let far = 100_000_000_000_000i64; // 1e14 sectors ~ 1.1e26 m
    let a = Pos::new([far, 0, 0], Vec3::new(0.0, 0.0, 0.0));
    let b = Pos::new([far, 0, 0], Vec3::new(1.0, 0.0, 0.0));

    assert_eq!(b.displacement_from(a), Vec3::new(1.0, 0.0, 0.0));

    // Contrast: the naive representation this type exists to avoid.
    let absolute = far as f64 * SECTOR_SIZE_M;
    assert!(absolute > 1e26, "test should be at universe scale");
    assert_eq!(
        (absolute + 1.0) - absolute,
        0.0,
        "if this ever fails, f64 got wider and Pos may be unnecessary"
    );
}

#[test]
fn displacement_is_antisymmetric_and_zero_on_self() {
    let a = Pos::new([3, -7, 11], Vec3::new(123.5, 9.25, 1e9));
    let b = Pos::new([-2, 4, 11], Vec3::new(7.0, 1e6, 0.5));
    let d = b.displacement_from(a);
    let r = a.displacement_from(b);
    assert_eq!(d.x, -r.x);
    assert_eq!(d.y, -r.y);
    assert_eq!(d.z, -r.z);
    assert_eq!(a.displacement_from(a), Vec3::ZERO);
}
