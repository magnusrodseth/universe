//! The tickable world.
//!
//! Storage is struct-of-arrays: the integrator sweeps one field at a time,
//! and it keeps the door open for SIMD later without reshaping anything.

use crate::consts::G;
use crate::space::{Pos, Vec3};
use crate::tree::Octree;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Body {
    pub pos: Pos,
    pub vel: Vec3,
    pub mass: f64,
}

/// How the force sum is evaluated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Solver {
    /// Exact pairwise summation, O(n^2). The reference implementation: every
    /// pair is applied equal-and-opposite, so momentum is conserved to
    /// floating-point precision. Correct but quadratic.
    Naive,
    /// Barnes-Hut octree, O(n log n). Distant groups collapse to their centre
    /// of mass. Each body's force is evaluated independently, so Newton's
    /// third law no longer holds exactly and momentum drifts at the level of
    /// the force error. That trade is why `Naive` remains the oracle.
    BarnesHut { theta: f64 },
}

pub struct World {
    pos: Vec<Pos>,
    vel: Vec<Vec3>,
    acc: Vec<Vec3>,
    mass: Vec<f64>,
    tick: u64,
    dt: f64,
    softening_sq: f64,
    acc_dirty: bool,
    solver: Solver,
    tree: Octree,
    /// Scratch: positions relative to body 0, rebuilt each step. Kept as a
    /// field so stepping does not allocate.
    rel: Vec<Vec3>,
}

impl World {
    /// `softening_m` removes the singularity when two bodies pass arbitrarily
    /// close: without it, a near-miss produces a near-infinite impulse and
    /// launches both bodies out of the simulation.
    pub fn new(dt_seconds: f64, softening_m: f64) -> World {
        World {
            pos: Vec::new(),
            vel: Vec::new(),
            acc: Vec::new(),
            mass: Vec::new(),
            tick: 0,
            dt: dt_seconds,
            softening_sq: softening_m * softening_m,
            acc_dirty: true,
            solver: Solver::Naive,
            tree: Octree::new(),
            rel: Vec::new(),
        }
    }

    pub fn spawn(&mut self, body: Body) -> usize {
        self.pos.push(body.pos);
        self.vel.push(body.vel);
        self.acc.push(Vec3::ZERO);
        self.mass.push(body.mass);
        self.acc_dirty = true;
        self.pos.len() - 1
    }

    pub fn len(&self) -> usize {
        self.pos.len()
    }

    pub fn is_empty(&self) -> bool {
        self.pos.is_empty()
    }

    pub fn tick(&self) -> u64 {
        self.tick
    }

    /// Seconds of physical time per tick. Fixed for the life of the world:
    /// an adaptive timestep would destroy the symplectic property.
    pub fn dt(&self) -> f64 {
        self.dt
    }

    pub fn body(&self, i: usize) -> Body {
        Body { pos: self.pos[i], vel: self.vel[i], mass: self.mass[i] }
    }

    /// One kick-drift-kick leapfrog step.
    ///
    /// Leapfrog, not RK4. RK4 is more accurate per step and wrong for this:
    /// it is not symplectic, so orbits spiral over long runs. Leapfrog's
    /// energy error oscillates within a bound forever, which is the property
    /// a universe that runs for 10^12 ticks actually needs.
    ///
    /// Position and velocity are synchronised at step boundaries, so energy
    /// and momentum are meaningful whenever an observer looks.
    pub fn step(&mut self) {
        if self.acc_dirty {
            self.compute_accelerations();
            self.acc_dirty = false;
        }

        let half = self.dt * 0.5;
        for i in 0..self.len() {
            self.vel[i] = self.vel[i] + self.acc[i] * half;
            self.pos[i] = self.pos[i].offset(self.vel[i] * self.dt);
        }

        self.compute_accelerations();

        for i in 0..self.len() {
            self.vel[i] = self.vel[i] + self.acc[i] * half;
        }

        self.tick += 1;
    }

    /// Naive O(n^2) pairwise gravity.
    ///
    /// Each pair is visited once and the force applied equal-and-opposite, so
    /// Newton's third law holds structurally rather than by accident. That is
    /// what keeps total momentum conserved to floating-point precision.
    fn compute_accelerations(&mut self) {
        match self.solver {
            Solver::Naive => self.compute_naive(),
            Solver::BarnesHut { theta } => self.compute_barnes_hut(theta),
        }
    }

    /// Barnes-Hut: build the tree once, then query it once per body.
    fn compute_barnes_hut(&mut self, theta: f64) {
        let n = self.len();
        let origin = if n == 0 { return } else { self.pos[0] };

        self.rel.clear();
        for i in 0..n {
            self.rel.push(self.pos[i].displacement_from(origin));
        }

        let mut tree = std::mem::take(&mut self.tree);
        tree.rebuild(&self.rel, &self.mass);
        let theta_sq = theta * theta;
        for i in 0..n {
            self.acc[i] = tree.acceleration(i, &self.rel, &self.mass, theta_sq, self.softening_sq);
        }
        self.tree = tree;
    }

    fn compute_naive(&mut self) {
        for a in self.acc.iter_mut() {
            *a = Vec3::ZERO;
        }
        let n = self.len();
        for i in 0..n {
            for j in (i + 1)..n {
                let d = self.pos[j].displacement_from(self.pos[i]);
                let r2 = d.norm_squared() + self.softening_sq;
                let inv_r = 1.0 / r2.sqrt();
                let inv_r3 = inv_r * inv_r * inv_r;
                let f = d * (G * inv_r3);
                self.acc[i] = self.acc[i] + f * self.mass[j];
                self.acc[j] = self.acc[j] - f * self.mass[i];
            }
        }
    }

    /// Kinetic plus gravitational potential energy, in joules.
    ///
    /// The potential uses the *same* softening as the force law. Pairing a
    /// softened force with an unsoftened potential would show a spurious
    /// energy drift that is an artefact of the measurement, not the physics.
    pub fn total_energy(&self) -> f64 {
        let mut kinetic = 0.0;
        for i in 0..self.len() {
            kinetic += 0.5 * self.mass[i] * self.vel[i].norm_squared();
        }
        let mut potential = 0.0;
        for i in 0..self.len() {
            for j in (i + 1)..self.len() {
                let d = self.pos[j].displacement_from(self.pos[i]);
                let r = (d.norm_squared() + self.softening_sq).sqrt();
                potential -= G * self.mass[i] * self.mass[j] / r;
            }
        }
        kinetic + potential
    }

    pub fn total_momentum(&self) -> Vec3 {
        let mut p = Vec3::ZERO;
        for i in 0..self.len() {
            p = p + self.vel[i] * self.mass[i];
        }
        p
    }
}

/// Fold one f64 into a running digest.
///
/// Two canonicalisations, both load-bearing for cross-platform agreement:
///
/// - **NaN.** The WebAssembly Core Specification leaves NaN payload bits
///   nondeterministic, so two NaNs that are equal as values can carry
///   different bits on wasm than on native. All NaNs collapse to one pattern.
/// - **Signed zero.** `-0.0 == 0.0` is true but their bit patterns differ,
///   and which one you land on depends on rounding history. Collapse to `+0`.
fn fold(h: u64, x: f64) -> u64 {
    let bits = if x.is_nan() {
        0x7ff8_0000_0000_0000
    } else if x == 0.0 {
        0
    } else {
        x.to_bits()
    };
    crate::rng::mix(h ^ bits)
}

impl World {
    /// `theta` is clamped to `[0, 1]`. Above ~1.155 a cell can contain the
    /// body it is accelerating and still pass the opening test, which would
    /// let a body attract itself; 1.0 keeps a safety margin.
    pub fn set_solver(&mut self, s: Solver) {
        self.solver = match s {
            Solver::BarnesHut { theta } => Solver::BarnesHut { theta: theta.clamp(0.0, 1.0) },
            other => other,
        };
        self.acc_dirty = true;
    }

    pub fn solver(&self) -> Solver {
        self.solver
    }

    /// Plummer softening length, in metres.
    pub fn softening(&self) -> f64 {
        self.softening_sq.sqrt()
    }

    /// `dt * sqrt(G*M_max/eps^3)`, the leapfrog stability parameter for the
    /// softened core.
    ///
    /// Inside the softening radius a Plummer potential is a harmonic
    /// oscillator of angular frequency `sqrt(G*M/eps^3)`, and leapfrog is
    /// linearly stable on a harmonic oscillator only while `dt*omega < 2`.
    /// Above that, a body passing through the core is integrated unstably
    /// and can be flung out with energy it never had.
    ///
    /// So `dt` and `eps` are not independent knobs. To pick `eps` from a
    /// chosen `dt`, use `eps >= (G*M_max*(dt/eta)^2)^(1/3)` with `eta ~ 0.1`.
    ///
    /// A ratio above 2 is not automatically fatal: it only bites if
    /// something actually reaches the core. The disc scenario runs above 2
    /// and stays safe because its bodies never come near the star, which is
    /// a property of the scenario rather than of the integrator. See
    /// `tests/stability.rs`.
    pub fn leapfrog_stability_ratio(&self) -> f64 {
        let m_max = self.mass.iter().copied().fold(0.0, f64::max);
        if m_max <= 0.0 || self.softening_sq <= 0.0 {
            return 0.0;
        }
        let eps = self.softening();
        self.dt * (G * m_max / (eps * eps * eps)).sqrt()
    }

    /// Current accelerations, recomputed if the world has changed since the
    /// last evaluation.
    pub fn accelerations(&mut self) -> &[Vec3] {
        if self.acc_dirty {
            self.compute_accelerations();
            self.acc_dirty = false;
        }
        &self.acc
    }

    pub fn set_velocity(&mut self, i: usize, v: Vec3) {
        self.vel[i] = v;
        self.acc_dirty = true;
    }

    /// Total angular momentum about the (fixed) universe origin.
    ///
    /// Conserved exactly for any system of central forces, whatever the net
    /// momentum, because each pair contributes `(r_i - r_j) x F_ij = 0`.
    pub fn total_angular_momentum(&self) -> Vec3 {
        let mut l = Vec3::ZERO;
        for i in 0..self.len() {
            let r = self.pos[i].displacement_from(Pos::ORIGIN);
            l = l + r.cross(self.vel[i]) * self.mass[i];
        }
        l
    }

    pub fn all_finite(&self) -> bool {
        (0..self.len()).all(|i| {
            self.pos[i].local().is_finite() && self.vel[i].is_finite() && self.mass[i].is_finite()
        })
    }

    /// A 64-bit digest of the entire observable state.
    ///
    /// This is the artefact that proves native and wasm agree. It must cover
    /// every field that physics reads, or a divergence could hide in the gap.
    pub fn state_hash(&self) -> u64 {
        let mut h = crate::rng::mix(self.tick);
        h = crate::rng::mix(h ^ self.len() as u64);
        for i in 0..self.len() {
            let s = self.pos[i].sector();
            h = crate::rng::mix(h ^ s[0] as u64);
            h = crate::rng::mix(h ^ s[1] as u64);
            h = crate::rng::mix(h ^ s[2] as u64);
            let l = self.pos[i].local();
            h = fold(h, l.x);
            h = fold(h, l.y);
            h = fold(h, l.z);
            h = fold(h, self.vel[i].x);
            h = fold(h, self.vel[i].y);
            h = fold(h, self.vel[i].z);
            h = fold(h, self.mass[i]);
        }
        h
    }
}
