//! Seam: `scenario::disc`, `World::{state_hash, all_finite, total_angular_momentum}`.
//!
//! This is the slice the whole architecture rests on. If the golden
//! trajectory here ever diverges between native and wasm, lazy generation,
//! save files and replay are all unsound.

use std::path::PathBuf;

use universe_kernel::consts::{AU, SOLAR_MASS};
use universe_kernel::space::Vec3;
use universe_kernel::{golden, scenario};

const SEED: u64 = golden::SEED;
const N: usize = golden::N;
const STEPS: usize = golden::STEPS;

/// Delegates to `golden::world` so this test and the wasm build are provably
/// exercising the same simulation, not two copies of the same numbers.
fn disc() -> universe_kernel::world::World {
    golden::world()
}

fn trajectory() -> Vec<(usize, u64)> {
    golden::trajectory()
}

fn golden_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden/disc_seed42.txt")
}

#[test]
fn disc_bodies_lie_within_the_annulus() {
    let w = disc();
    assert_eq!(w.len(), N + 1, "n bodies plus the central star");
    let star = w.body(0);
    assert_eq!(star.mass, SOLAR_MASS);
    for i in 1..w.len() {
        let r = w.body(i).pos.displacement_from(star.pos).norm();
        assert!(
            r >= 0.4 * AU && r <= 5.0 * AU,
            "body {i} at {r:.3e} m is outside the annulus"
        );
        assert!(w.body(i).mass > 0.0, "body {i} has non-positive mass");
    }
}

#[test]
fn disc_is_reproducible_from_seed() {
    assert_eq!(disc().state_hash(), disc().state_hash());
    let other = scenario::disc(SEED + 1, N, SOLAR_MASS, 0.4 * AU, 5.0 * AU);
    assert_ne!(disc().state_hash(), other.state_hash(), "seed is ignored");
}

/// Gravity is a central force, so total angular momentum about the centre of
/// mass is exactly conserved. This is a fact about the physics, independent
/// of how we integrate, and it is a much sharper probe of a broken force
/// calculation than energy is.
#[test]
fn angular_momentum_is_conserved() {
    let mut w = disc();
    let l0 = w.total_angular_momentum();
    assert!(l0.norm() > 0.0, "a rotating disc must have angular momentum");

    for _ in 0..STEPS {
        w.step();
    }

    let drift = (w.total_angular_momentum() - l0).norm() / l0.norm();
    assert!(drift < 1e-10, "angular momentum drifted {drift:.3e} relative");
}

#[test]
fn identical_setups_produce_identical_hashes() {
    assert_eq!(trajectory(), trajectory());
}

/// A hash that ignored most of the state would still pass the test above.
/// This one fails unless every body's every field reaches the digest.
#[test]
fn hash_is_sensitive_to_a_single_ulp() {
    let baseline = disc().state_hash();
    for i in 0..N + 1 {
        let mut w = disc();
        // `next_up` is a true 1-ULP step. Adding a tiny absolute constant
        // would not be: 29780.0 + 5e-324 == 29780.0.
        let v = w.body(i).vel;
        w.set_velocity(i, Vec3::new(v.x.next_up(), v.y, v.z));
        assert_ne!(
            w.state_hash(),
            baseline,
            "hash ignores body {i}: a 1-ULP velocity change was invisible"
        );
    }
}

#[test]
fn hash_advances_as_the_world_evolves() {
    let t = trajectory();
    let mut seen: Vec<u64> = t.iter().map(|(_, h)| *h).collect();
    let before = seen.len();
    seen.sort_unstable();
    seen.dedup();
    assert_eq!(seen.len(), before, "state hash repeated; is the world frozen?");
}

/// NaN is a determinism hazard, not just a numerical one: the WebAssembly
/// spec permits nondeterministic NaN payloads, so a single NaN reaching the
/// hash can make native and wasm disagree on bits that are "equal" as floats.
#[test]
fn no_non_finite_values_in_a_long_run() {
    let mut w = disc();
    for step in 0..STEPS {
        w.step();
        assert!(w.all_finite(), "non-finite value appeared at step {step}");
    }
}

/// The artefact that native and wasm must both reproduce.
///
/// Regenerate deliberately with `UPDATE_GOLDEN=1 cargo test`. A diff here
/// means physics changed; that is either a bug or a decision to re-baseline.
#[test]
fn golden_trajectory_is_stable() {
    let actual = golden::trajectory_text();
    let path = golden_path();
    if std::env::var("UPDATE_GOLDEN").is_ok() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, &actual).unwrap();
        return;
    }

    let expected = std::fs::read_to_string(&path).unwrap_or_else(|e| {
        panic!("missing golden file {}: {e}. Run UPDATE_GOLDEN=1 cargo test", path.display())
    });
    assert_eq!(actual, expected, "trajectory diverged from the golden file");
}
