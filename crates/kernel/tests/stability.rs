//! Seam: `World::leapfrog_stability_ratio` and behaviour during a close
//! encounter.
//!
//! Softening and timestep are not independent knobs. Inside the softened
//! core a Plummer potential is a harmonic oscillator of angular frequency
//! `sqrt(G*M/eps^3)`, and leapfrog is only linearly stable on a harmonic
//! oscillator while `dt*omega < 2`. Picking `eps` and `dt` separately, as
//! this project originally did, leaves the softening unable to do the one
//! job it exists for.
//!
//! Reference: Dehnen & Read (2011), "N-body simulations of gravitational
//! dynamics", EPJ Plus 126:55. See docs/RESEARCH.md §3.4.

use universe_kernel::consts::{AU, G, SOLAR_MASS};
use universe_kernel::space::{Pos, Vec3};
use universe_kernel::world::{Body, Solver, World};

/// `dt * sqrt(G*M_max/eps^3)`. Must stay below 2 for linear stability;
/// below 0.1 leaves a comfortable margin.
fn ratio(dt: f64, softening: f64, m: f64) -> f64 {
    dt * (G * m / (softening * softening * softening)).sqrt()
}

#[test]
fn stability_ratio_matches_the_closed_form() {
    let mut w = World::new(3600.0, 1.0e7);
    w.spawn(Body { pos: Pos::ORIGIN, vel: Vec3::ZERO, mass: SOLAR_MASS });
    let expected = ratio(3600.0, 1.0e7, SOLAR_MASS);
    assert!((w.leapfrog_stability_ratio() - expected).abs() / expected < 1e-12);
}

/// The original parameters, kept as a regression witness. If someone
/// "restores" eps = 1e7 m at dt = 3600 s, this documents what it costs.
#[test]
fn the_original_parameters_were_unstable() {
    assert!(
        ratio(3600.0, 1.0e7, SOLAR_MASS) > 2.0,
        "eps=1e7 m at dt=3600 s should violate the stability limit"
    );
    // The limit implies a maximum timestep of only a few seconds.
    let dt_max = 2.0 * (1.0e7f64.powi(3) / (G * SOLAR_MASS)).sqrt();
    assert!(dt_max < 10.0, "dt_max was {dt_max:.2} s");
}

/// Softening derived from the timestep, as the literature prescribes:
/// `eps >= (G*M*(dt/eta)^2)^(1/3)`.
fn softening_for(dt: f64, eta: f64) -> f64 {
    (G * SOLAR_MASS * (dt / eta).powi(2)).cbrt()
}

/// A head-on plunge into a solar mass from 1 AU with zero angular momentum,
/// run long enough to fall in, pass through the core, and climb back out.
///
/// This is the case the circular-orbit tests structurally cannot see: they
/// sit at 1 AU where the softening never matters.
fn plunge(dt: f64, softening: f64, steps: usize) -> (f64, f64) {
    let mut w = World::new(dt, softening);
    w.spawn(Body { pos: Pos::ORIGIN, vel: Vec3::ZERO, mass: SOLAR_MASS });
    w.spawn(Body {
        pos: Pos::ORIGIN.offset(Vec3::new(AU, 0.0, 0.0)),
        vel: Vec3::ZERO,
        mass: SOLAR_MASS * 1e-9,
    });

    let e0 = w.total_energy();
    let (mut early, mut late) = (0.0f64, 0.0f64);
    for step in 0..steps {
        w.step();
        assert!(w.all_finite(), "plunge produced a non-finite value");
        let err = ((w.total_energy() - e0) / e0).abs();
        if step < steps / 2 { early = early.max(err) } else { late = late.max(err) }
    }
    (early, late)
}

/// With the timestep and softening consistent, the encounter is integrated
/// accurately and the error stays put rather than accumulating.
#[test]
fn a_well_resolved_plunge_conserves_energy() {
    let dt: f64 = 600.0;
    let softening = softening_for(dt, 0.01);
    assert!(ratio(dt, softening, SOLAR_MASS) < 0.011);

    let (early, late) = plunge(dt, softening, 80_000);
    assert!(early < 1e-3, "energy error through the core: {early:.3e}");
    assert!(
        late < early * 1.5,
        "error grew across passages ({early:.3e} -> {late:.3e}); leapfrog \
         should stay bounded"
    );
}

/// The stability ratio is the knob that actually controls encounter
/// accuracy. Tightening it must monotonically reduce the error, which is
/// what makes it worth asserting on rather than picking eps by feel.
#[test]
fn energy_error_falls_as_the_stability_ratio_tightens() {
    let dt: f64 = 600.0;
    let mut previous = f64::INFINITY;
    for eta in [0.1f64, 0.03, 0.01] {
        let (err, _) = plunge(dt, softening_for(dt, eta), 40_000);
        assert!(
            err < previous,
            "eta={eta} gave {err:.3e}, no better than the looser {previous:.3e}"
        );
        previous = err;
    }
}

/// The original parameters, kept as an executable record of the bug.
///
/// eps = 1e7 m at dt = 600 s puts the stability ratio at ~219 against a
/// limit of 2. The energy error through the encounter is ~7e4 relative:
/// the interaction is not approximated, it is destroyed.
///
/// Note that the error is still *bounded* rather than growing. Leapfrog
/// stays symplectic here; it is simply symplectic about a modified
/// Hamiltonian bearing no useful resemblance to gravity.
#[test]
fn undersized_softening_destroys_the_encounter() {
    let (early, late) = plunge(600.0, 1.0e7, 80_000);
    assert!(early > 1e3, "expected a catastrophic error, got {early:.3e}");
    assert!(late < early * 1.5, "still bounded, just uselessly large");
}

/// The shipped disc is safe, but not because the stability relation holds:
/// it does not. It is safe because no body ever reaches the softened core.
/// This test pins that reasoning down so it cannot rot silently.
#[test]
fn disc_bodies_stay_far_outside_the_softened_core() {
    let mut w = universe_kernel::scenario::disc(42, 400, SOLAR_MASS, 0.4 * AU, 5.0 * AU);
    w.set_solver(Solver::BarnesHut { theta: 0.5 });
    let softening = w.softening();

    let star = 0;
    let mut closest = f64::INFINITY;
    for _ in 0..4_000 {
        w.step();
        for i in 1..w.len() {
            let r = w.body(i).pos.displacement_from(w.body(star).pos).norm();
            closest = closest.min(r);
        }
    }

    assert!(
        closest > 100.0 * softening,
        "a body came within {closest:.3e} m of the star, only {:.1}x the \
         softening length {softening:.3e} m. The stability relation does not \
         hold for this scenario, so nothing protects that encounter.",
        closest / softening
    );
}
