//! Universe-scale coordinates.
//!
//! A universe is ~8.8e26 m across and we want metre-scale detail inside it.
//! f64 carries ~15-16 significant digits, so a single absolute coordinate
//! system silently loses metres at galactic radius: `1e26 + 1.0 == 1e26`.
//!
//! So position is split: an exact `i64` sector index plus an `f64` offset
//! within that sector. Physics only ever runs on near-neighbours inside a
//! chunk, where the f64 part carries full sub-millimetre precision.

use std::ops::{Add, Mul, Sub};

/// Metres per sector edge: 2^40 m, about 7.3 AU.
///
/// A power of two so sector<->local conversions are exact rather than
/// rounded. Worst-case precision inside a sector is 2^40 * 2^-52 ~ 0.24 mm.
pub const SECTOR_SIZE_M: f64 = 1_099_511_627_776.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Vec3 = Vec3 { x: 0.0, y: 0.0, z: 0.0 };

    pub const fn new(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    pub fn cross(self, o: Vec3) -> Vec3 {
        Vec3::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    pub fn norm_squared(self) -> f64 {
        self.dot(self)
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// `sqrt` is correctly rounded under IEEE 754 clause 5, so it is
    /// identical on every target. That clause also covers `floor`, `ceil`,
    /// `trunc`, `round`, `abs`, `copysign`, `min` and `max`, plus
    /// `mul_add` under clause 5.1. The transcendentals are what the kernel
    /// bans, and `tests/no_transcendentals.rs` enforces it.
    pub fn norm(self) -> f64 {
        self.norm_squared().sqrt()
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}

impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, k: f64) -> Vec3 {
        Vec3::new(self.x * k, self.y * k, self.z * k)
    }
}

/// An absolute position in the universe.
///
/// `local` is always normalised into `[0, SECTOR_SIZE_M)` on every axis, so
/// two `Pos` values denoting the same point are always bitwise equal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pos {
    sector: [i64; 3],
    local: Vec3,
}

/// Carry any whole sectors out of `local` and into `sector`.
///
/// `floor` and the multiply/subtract are all exact here because
/// `SECTOR_SIZE_M` is a power of two.
fn normalise_axis(sector: i64, local: f64) -> (i64, f64) {
    let carry = (local / SECTOR_SIZE_M).floor();
    // `wrapping_add` for the same reason as `displacement_from`: plain `+`
    // panics in debug and wraps in release at the edge of the address
    // space. `carry as i64` saturates rather than wrapping, which Rust
    // defines, so the float-to-int step is already safe.
    (sector.wrapping_add(carry as i64), local - carry * SECTOR_SIZE_M)
}

impl Pos {
    pub const ORIGIN: Pos = Pos { sector: [0; 3], local: Vec3::ZERO };

    pub fn new(sector: [i64; 3], local: Vec3) -> Pos {
        let (sx, lx) = normalise_axis(sector[0], local.x);
        let (sy, ly) = normalise_axis(sector[1], local.y);
        let (sz, lz) = normalise_axis(sector[2], local.z);
        Pos { sector: [sx, sy, sz], local: Vec3::new(lx, ly, lz) }
    }

    pub fn sector(self) -> [i64; 3] {
        self.sector
    }

    pub fn local(self) -> Vec3 {
        self.local
    }

    /// Displacement `self - other`, in metres.
    ///
    /// Exact for near-neighbours, which is all physics ever asks for. For
    /// points genuinely 1e26 m apart the result loses absolute precision,
    /// because that quantity does not fit in an f64 at all.
    pub fn displacement_from(self, other: Pos) -> Vec3 {
        // `wrapping_sub`, not `-`. Plain subtraction panics on overflow in
        // debug and wraps in release, which is a debug/release behavioural
        // divergence inside the kernel. The wasm build is always optimised,
        // so that would surface as a determinism failure rather than as a
        // crash. Sectors this far apart give a meaningless answer either
        // way (see A5); meaningless and identical everywhere is acceptable,
        // meaningless and profile-dependent is not.
        Vec3::new(
            self.sector[0].wrapping_sub(other.sector[0]) as f64 * SECTOR_SIZE_M
                + (self.local.x - other.local.x),
            self.sector[1].wrapping_sub(other.sector[1]) as f64 * SECTOR_SIZE_M
                + (self.local.y - other.local.y),
            self.sector[2].wrapping_sub(other.sector[2]) as f64 * SECTOR_SIZE_M
                + (self.local.z - other.local.z),
        )
    }

    pub fn offset(self, d: Vec3) -> Pos {
        Pos::new(self.sector, self.local + d)
    }
}
