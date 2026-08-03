//! The canonical reference universe.
//!
//! Defined here rather than in the test so that the native test, the headless
//! runner and the wasm build all execute *the same code*, not three copies of
//! the same constants. A cross-platform determinism check is only worth
//! anything if both sides are provably running the same simulation.

use crate::consts::{AU, SOLAR_MASS};
use crate::scenario;
use crate::world::{Solver, World};

pub const SEED: u64 = 42;
pub const N: usize = 64;
pub const STEPS: usize = 2_000;
pub const CHECKPOINT: usize = 200;

/// Both solvers are pinned in the reference. The interactive viewer runs
/// Barnes-Hut for speed, so proving only the naive path would leave the code
/// people actually watch unverified.
pub const SOLVERS: [(&str, Solver); 2] = [
    ("naive", Solver::Naive),
    ("bh0.50", Solver::BarnesHut { theta: 0.5 }),
];

pub fn world() -> World {
    scenario::disc(SEED, N, SOLAR_MASS, 0.4 * AU, 5.0 * AU)
}

pub fn world_with(solver: Solver) -> World {
    let mut w = world();
    w.set_solver(solver);
    w
}

/// State hash at tick 0 and every `CHECKPOINT` ticks thereafter.
pub fn trajectory_for(solver: Solver) -> Vec<(usize, u64)> {
    let mut w = world_with(solver);
    let mut out = vec![(0, w.state_hash())];
    for step in 1..=STEPS {
        w.step();
        if step % CHECKPOINT == 0 {
            out.push((step, w.state_hash()));
        }
    }
    out
}

pub fn trajectory() -> Vec<(usize, u64)> {
    trajectory_for(Solver::Naive)
}

/// The exact bytes committed as the golden file: one `solver tick hash` row
/// per checkpoint, both solvers.
pub fn trajectory_text() -> String {
    let mut out = String::new();
    for (label, solver) in SOLVERS {
        for (step, hash) in trajectory_for(solver) {
            out.push_str(&format!("{label} {step} {hash:016x}\n"));
        }
    }
    out
}
