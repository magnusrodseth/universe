//! Named, seed-reproducible starting universes.
//!
//! A scenario is a pure function of its seed. Nothing here reads the clock,
//! allocates an RNG, or depends on iteration order, so `disc(42, ...)` is the
//! same universe on every machine and in every process.

use std::f64::consts::TAU;

use crate::consts::G;
use crate::rng::{stream, unit};
use crate::space::{Pos, Vec3};
use crate::world::{Body, World};

// Distinct `purpose` values keep independent draws at the same body from
// correlating. The rejection sampler owns everything from 1000 up.
const PURPOSE_HEIGHT: u64 = 1;
const PURPOSE_MASS: u64 = 2;
const PURPOSE_ECC: u64 = 3;
const PURPOSE_DISC: u64 = 1000;

/// Spread in orbital speed about the circular value, which turns circles into
/// ellipses of varying eccentricity. A real disc is not a set of perfect
/// circles, and the differential precession is what gives it visible
/// structure. Kept well below the escape ratio sqrt(2) - 1 ~ 0.414 so every
/// orbit stays bound.
const ECCENTRICITY_SPREAD: f64 = 0.16;

/// Uniform sample from the unit disc by rejection.
///
/// Deliberately not `r*cos(theta), r*sin(theta)`: `sin`/`cos` route through
/// the platform libm, which is not correctly rounded and differs between
/// macOS, glibc and wasm. Rejection sampling reaches the same distribution
/// using only multiply, add and compare, all of which are exact in IEEE 754.
///
/// Each attempt costs 1 - pi/4 ~ 21% rejection, so the loop bound is never
/// approached in practice; the fallback exists only to keep the function
/// total, and is deterministic if it ever fires.
fn sample_unit_disc(seed: u64, entity: u64) -> (f64, f64) {
    for attempt in 0..64u64 {
        let x = unit(stream(seed, entity, 0, PURPOSE_DISC + 2 * attempt)) * 2.0 - 1.0;
        let y = unit(stream(seed, entity, 0, PURPOSE_DISC + 2 * attempt + 1)) * 2.0 - 1.0;
        let d2 = x * x + y * y;
        if d2 <= 1.0 && d2 > 1e-12 {
            return (x, y);
        }
    }
    (1.0, 0.0)
}

/// A central star with `n` test bodies on near-circular orbits in a thin disc.
///
/// Every body's distance from the star lands in `[r_min, r_max]` exactly:
/// the vertical scatter is applied by tilting the direction vector rather
/// than by adding a z offset, so it cannot push a body out of the annulus.
pub fn disc(seed: u64, n: usize, central_mass: f64, r_min: f64, r_max: f64) -> World {
    // Resolve the innermost (fastest) orbit with 512 steps, which puts the
    // leapfrog phase error far below the energy tolerances we assert.
    let inner_period = TAU * (r_min * r_min * r_min / (G * central_mass)).sqrt();
    let dt = inner_period / 512.0;

    // Softening well below the smallest orbital radius: enough to survive a
    // close encounter, small enough that Kepler still holds to ~1e-6.
    let softening = 0.002 * r_min;

    let mut w = World::new(dt, softening);
    w.spawn(Body { pos: Pos::ORIGIN, vel: Vec3::ZERO, mass: central_mass });

    for i in 0..n {
        let entity = i as u64 + 1;

        let (ux, uy) = sample_unit_disc(seed, entity);
        let u_r = (ux * ux + uy * uy).sqrt();
        let (dx, dy) = (ux / u_r, uy / u_r);
        let r = r_min + (r_max - r_min) * u_r;

        // Tilt out of the plane by h = z/r, then renormalise so |pos| == r.
        let h = (unit(stream(seed, entity, 0, PURPOSE_HEIGHT)) - 0.5) * 0.02;
        let inv = 1.0 / (1.0 + h * h).sqrt();
        let pos = Pos::ORIGIN.offset(Vec3::new(r * dx * inv, r * dy * inv, r * h * inv));

        // Circular speed about the star; the disc's own mass is ~1e-6 of it
        // and is left as a perturbation rather than folded into the setup.
        // Perturbing the speed (not the radius) keeps every body inside the
        // requested annulus at t=0 while making its orbit elliptical.
        let v = (G * central_mass / r).sqrt();
        let spread = (unit(stream(seed, entity, 0, PURPOSE_ECC)) - 0.5) * 2.0 * ECCENTRICITY_SPREAD;
        let vel = Vec3::new(-dy * v, dx * v, 0.0) * (1.0 + spread);

        let mass = central_mass * 1e-8 * (0.1 + unit(stream(seed, entity, 0, PURPOSE_MASS)));
        w.spawn(Body { pos, vel, mass });
    }

    w
}
