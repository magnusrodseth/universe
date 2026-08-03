//! Seam: `World::set_solver` + the accelerations it produces.
//!
//! The oracle is the naive O(n^2) solver, which is exact by construction.
//! Barnes-Hut is an approximation, so the contract is stated as a bound
//! against that exact answer rather than as equality.

use universe_kernel::consts::{AU, SOLAR_MASS};
use universe_kernel::scenario;
use universe_kernel::world::{Solver, World};

const N: usize = 400;

fn world(solver: Solver) -> World {
    let mut w = scenario::disc(7, N, SOLAR_MASS, 0.4 * AU, 5.0 * AU);
    w.set_solver(solver);
    w
}

/// Force error against the exact answer, normalised by the system's RMS
/// acceleration.
///
/// Deliberately *not* normalised per body. The central star sits near the
/// disc's centre of mass, so the pull on it very nearly cancels: its true
/// acceleration is ~4e-11 m/s^2 against ~5e-4 for every orbiting body.
/// Dividing its absolute error by its own near-zero magnitude reports a 15%
/// "error" that is an artefact of the denominator, not of the tree. A single
/// system-wide scale is the standard metric for exactly this reason.
fn errors_vs_naive(theta: f64) -> Vec<f64> {
    let mut exact = world(Solver::Naive);
    let mut tree = world(Solver::BarnesHut { theta });
    let a = exact.accelerations().to_vec();
    let b = tree.accelerations().to_vec();

    let rms = (a.iter().map(|v| v.norm_squared()).sum::<f64>() / a.len() as f64).sqrt();
    assert!(rms > 0.0, "degenerate system");

    (0..a.len()).map(|i| (b[i] - a[i]).norm() / rms).collect()
}

/// With theta = 0 no cell is ever approximated, so the tree visits exactly
/// the same pairs as the naive solver. Only the summation *order* differs,
/// so the two must agree to floating-point round-off.
#[test]
fn theta_zero_reproduces_the_exact_forces() {
    let worst = errors_vs_naive(0.0).into_iter().fold(0.0, f64::max);
    assert!(
        worst < 1e-12,
        "theta=0 should be exact up to summation order, worst rel err {worst:.3e}"
    );
}

/// The accepted working value. Barnes-Hut's error grows with theta; 0.5 is
/// the long-standing default because it keeps force errors well under 1%.
#[test]
fn theta_one_half_stays_within_one_percent() {
    let errs = errors_vs_naive(0.5);
    let worst = errs.iter().copied().fold(0.0, f64::max);
    let mean = errs.iter().sum::<f64>() / errs.len() as f64;
    assert!(worst < 1e-2, "worst-case force error {worst:.3e} exceeds 1%");
    assert!(mean < 1e-3, "mean force error {mean:.3e} exceeds 0.1%");
}

#[test]
fn larger_theta_is_less_accurate() {
    let mean = |t: f64| {
        let e = errors_vs_naive(t);
        e.iter().sum::<f64>() / e.len() as f64
    };
    let (loose, tight) = (mean(0.8), mean(0.2));
    assert!(
        loose > tight,
        "opening angle should trade accuracy for speed: theta=0.8 gave \
         {loose:.3e}, theta=0.2 gave {tight:.3e}"
    );
}

/// Approximation is fine. Nondeterminism is not. The tree must be built and
/// walked in a fixed order so the same universe always yields the same bits.
#[test]
fn barnes_hut_is_bitwise_reproducible() {
    let run = || {
        let mut w = world(Solver::BarnesHut { theta: 0.5 });
        let mut hashes = vec![w.state_hash()];
        for _ in 0..300 {
            w.step();
            hashes.push(w.state_hash());
        }
        hashes
    };
    assert_eq!(run(), run());
}

/// A cell that contains the body being accelerated must always be opened,
/// otherwise the body attracts itself. For theta < 2/sqrt(3) ~ 1.155 the
/// geometry guarantees this, which is why the opening angle is clamped.
#[test]
fn a_body_does_not_attract_itself() {
    let mut w = World::new(3600.0, 1.0e7);
    w.set_solver(Solver::BarnesHut { theta: 0.9 });
    w.spawn(universe_kernel::world::Body {
        pos: universe_kernel::space::Pos::ORIGIN,
        vel: universe_kernel::space::Vec3::ZERO,
        mass: SOLAR_MASS,
    });
    assert_eq!(
        w.accelerations()[0],
        universe_kernel::space::Vec3::ZERO,
        "a lone body must feel no force"
    );
}

#[test]
fn barnes_hut_still_conserves_energy() {
    let mut w = world(Solver::BarnesHut { theta: 0.5 });
    let e0 = w.total_energy();
    let mut worst: f64 = 0.0;
    for _ in 0..1_000 {
        w.step();
        worst = worst.max(((w.total_energy() - e0) / e0).abs());
    }
    // Looser than the naive bound: the force error itself perturbs energy.
    assert!(worst < 1e-4, "energy drift {worst:.3e} under Barnes-Hut");
}
