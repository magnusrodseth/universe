//! Seam: `World::{spawn, step, total_energy, total_momentum}`.
//!
//! Expected values come from physics, not from our integrator:
//!
//! - Kepler's third law, `T = 2*pi*sqrt(a^3 / (G*(M+m)))`, fixes the orbital
//!   period independently of how we integrate.
//! - Leapfrog is symplectic, so its energy error must *oscillate within a
//!   bound* rather than accumulate. RK4 would pass a loose "energy is roughly
//!   conserved" test and fail this one, which is the whole point.

use universe_kernel::consts::{AU, EARTH_MASS, G, SOLAR_MASS};
use universe_kernel::space::{Pos, Vec3};
use universe_kernel::world::{Body, World};

/// Circular orbit speed for a two-body system at separation `r`.
fn circular_speed(total_mass: f64, r: f64) -> f64 {
    (G * total_mass / r).sqrt()
}

/// Sun and one planet on a circular orbit of separation `r`, set up in the
/// centre-of-mass frame so total momentum is zero.
///
/// The *relative* velocity is what Kepler constrains, so it is split between
/// the two bodies in inverse proportion to their masses. Giving the planet
/// the full `v_rel` and the sun `-v_rel*m/(M+m)` would leave a net momentum
/// of `m^2*v/(M+m)`, and the centre of mass would drift ~19 m over the test.
fn two_body(dt: f64, r: f64, planet_mass: f64) -> World {
    let mut w = World::new(dt, 1.0e7);
    let total = SOLAR_MASS + planet_mass;
    let v_rel = circular_speed(total, r);
    w.spawn(Body {
        pos: Pos::ORIGIN,
        vel: Vec3::new(0.0, -v_rel * planet_mass / total, 0.0),
        mass: SOLAR_MASS,
    });
    w.spawn(Body {
        pos: Pos::ORIGIN.offset(Vec3::new(r, 0.0, 0.0)),
        vel: Vec3::new(0.0, v_rel * SOLAR_MASS / total, 0.0),
        mass: planet_mass,
    });
    w
}

#[test]
fn circular_orbit_period_matches_keplers_third_law() {
    let dt = 3600.0; // one hour
    let r = AU;
    let mut w = two_body(dt, r, EARTH_MASS);

    let kepler_period =
        std::f64::consts::TAU * (r * r * r / (G * (SOLAR_MASS + EARTH_MASS))).sqrt();

    // Start at y = 0 moving +y. A full orbit ends at the next crossing of
    // y = 0 from below. Interpolate linearly across the straddling step.
    let rel_y = |w: &World| w.body(1).pos.displacement_from(w.body(0).pos).y;

    let mut prev = rel_y(&w);
    let mut measured = None;
    let mut crossings = 0;
    for step in 1..100_000u64 {
        w.step();
        let y = rel_y(&w);
        if prev < 0.0 && y >= 0.0 {
            crossings += 1;
            if crossings == 1 {
                let frac = -prev / (y - prev);
                measured = Some((step as f64 - 1.0 + frac) * dt);
                break;
            }
        }
        prev = y;
    }

    let measured = measured.expect("no full orbit completed in 100k steps");
    let err = (measured - kepler_period).abs() / kepler_period;
    assert!(
        err < 1e-3,
        "period {measured:.6e} s vs Kepler {kepler_period:.6e} s, rel err {err:.3e}"
    );
}

#[test]
fn orbit_radius_stays_constant_on_a_circular_orbit() {
    let mut w = two_body(3600.0, AU, EARTH_MASS);
    let radius = |w: &World| w.body(1).pos.displacement_from(w.body(0).pos).norm();
    let r0 = radius(&w);

    for _ in 0..20_000 {
        w.step();
        let r = radius(&w);
        let drift = (r - r0).abs() / r0;
        assert!(drift < 1e-4, "orbit decayed or grew: rel drift {drift:.3e}");
    }
}

/// The symplectic property. Energy error must oscillate within a bound, not
/// accumulate. A non-symplectic integrator (RK4, forward Euler) fails here
/// even though it may look accurate over a short run.
#[test]
fn energy_error_is_bounded_not_growing() {
    let mut w = two_body(3600.0, AU, EARTH_MASS);
    let e0 = w.total_energy();
    assert!(e0 < 0.0, "a bound orbit must have negative total energy");

    let rel_err = |w: &World| ((w.total_energy() - e0) / e0).abs();

    // First stretch: 50k steps (~5.7 years).
    let mut early_max: f64 = 0.0;
    for _ in 0..50_000 {
        w.step();
        early_max = early_max.max(rel_err(&w));
    }

    // Second stretch: another 50k steps.
    let mut late_max: f64 = 0.0;
    for _ in 0..50_000 {
        w.step();
        late_max = late_max.max(rel_err(&w));
    }

    assert!(
        early_max < 1e-6,
        "energy error too large even early: {early_max:.3e}"
    );
    assert!(
        late_max < early_max * 2.0,
        "energy error is growing, integrator is not symplectic: \
         early {early_max:.3e} -> late {late_max:.3e}"
    );
}

/// Newton's third law, observed at the seam: pairwise forces cancel, so the
/// total momentum of a closed system cannot change.
#[test]
fn total_momentum_is_conserved() {
    let mut w = World::new(3600.0, 1.0e7);
    // Three bodies, deliberately asymmetric and with net momentum.
    w.spawn(Body {
        pos: Pos::ORIGIN,
        vel: Vec3::new(100.0, 0.0, 0.0),
        mass: SOLAR_MASS,
    });
    w.spawn(Body {
        pos: Pos::ORIGIN.offset(Vec3::new(AU, 0.0, 0.0)),
        vel: Vec3::new(0.0, 29_780.0, 0.0),
        mass: EARTH_MASS,
    });
    w.spawn(Body {
        pos: Pos::ORIGIN.offset(Vec3::new(0.0, 1.5 * AU, 0.0)),
        vel: Vec3::new(-24_000.0, 0.0, 500.0),
        mass: EARTH_MASS * 0.107,
    });

    let p0 = w.total_momentum();
    for _ in 0..20_000 {
        w.step();
    }
    let p1 = w.total_momentum();

    let scale = p0.norm();
    let drift = (p1 - p0).norm() / scale;
    assert!(drift < 1e-12, "momentum drifted by {drift:.3e} relative");
}

#[test]
fn centre_of_mass_of_an_isolated_pair_stays_put() {
    let mut w = two_body(3600.0, AU, EARTH_MASS);
    let com = |w: &World| {
        let total: f64 = (0..w.len()).map(|i| w.body(i).mass).sum();
        let mut acc = Vec3::ZERO;
        for i in 0..w.len() {
            let b = w.body(i);
            acc = acc + b.pos.displacement_from(Pos::ORIGIN) * (b.mass / total);
        }
        acc
    };
    let c0 = com(&w);
    for _ in 0..20_000 {
        w.step();
    }
    // Constructed with zero net momentum, so the COM must not wander.
    let drift = (com(&w) - c0).norm();
    assert!(drift < 1.0, "centre of mass wandered {drift:.3e} m");
}
