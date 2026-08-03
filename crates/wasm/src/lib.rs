//! Thin wasm-bindgen bridge. No physics lives here.
//!
//! Everything below either forwards to `universe-kernel` or converts units
//! for rendering. If a calculation ever creeps into this file, the browser
//! and the native runner stop being the same simulation.

use universe_kernel::consts::{AU, SOLAR_MASS};
use universe_kernel::golden;
use universe_kernel::scenario;
use universe_kernel::world::{Solver, World};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub struct Sim {
    world: World,
    /// Render staging buffer, filled in place each frame. JS reads it as a
    /// `Float32Array` view directly over wasm memory, so a frame costs no
    /// allocation and no copy across the boundary.
    render: Vec<f32>,
}

#[wasm_bindgen]
impl Sim {
    /// `theta` selects the solver: 0 means exact O(n^2) pairwise, anything
    /// above 0 uses Barnes-Hut with that opening angle.
    #[wasm_bindgen(constructor)]
    pub fn new(seed: u32, n: usize, r_min_au: f64, r_max_au: f64, theta: f64) -> Sim {
        let mut world = scenario::disc(seed as u64, n, SOLAR_MASS, r_min_au * AU, r_max_au * AU);
        world.set_solver(if theta <= 0.0 {
            Solver::Naive
        } else {
            Solver::BarnesHut { theta }
        });
        let render = vec![0.0; world.len() * 3];
        Sim { world, render }
    }

    pub fn step(&mut self, count: usize) {
        for _ in 0..count {
            self.world.step();
        }
    }

    pub fn len(&self) -> usize {
        self.world.len()
    }

    pub fn is_empty(&self) -> bool {
        self.world.is_empty()
    }

    /// `f64` because tick counts pass 2^32 quickly; exact up to 2^53.
    pub fn tick(&self) -> f64 {
        self.world.tick() as f64
    }

    pub fn dt_seconds(&self) -> f64 {
        self.world.dt()
    }

    pub fn solver_label(&self) -> String {
        match self.world.solver() {
            Solver::Naive => "naive O(n²)".into(),
            Solver::BarnesHut { theta } => format!("barnes-hut θ={theta:.2}"),
        }
    }

    /// Hex rather than BigInt: it compares directly against the golden file
    /// and prints without ceremony.
    pub fn state_hash(&self) -> String {
        format!("{:016x}", self.world.state_hash())
    }

    /// O(n²) in the number of bodies. The caller is expected to throttle it;
    /// calling this every frame costs as much as the physics does.
    pub fn total_energy(&self) -> f64 {
        self.world.total_energy()
    }

    /// Refill the render buffer with positions in AU relative to the central
    /// body. Call once per frame, then read through `positions_ptr`.
    pub fn refresh(&mut self) {
        let origin = self.world.body(0).pos;
        for i in 0..self.world.len() {
            let d = self.world.body(i).pos.displacement_from(origin);
            self.render[i * 3] = (d.x / AU) as f32;
            self.render[i * 3 + 1] = (d.y / AU) as f32;
            self.render[i * 3 + 2] = (d.z / AU) as f32;
        }
    }

    pub fn positions_ptr(&self) -> *const f32 {
        self.render.as_ptr()
    }

    pub fn positions_len(&self) -> usize {
        self.render.len()
    }

    /// Masses relative to the central body, for point sizing. Read once.
    pub fn mass_fractions(&self) -> Vec<f32> {
        let m0 = self.world.body(0).mass;
        (0..self.world.len())
            .map(|i| (self.world.body(i).mass / m0) as f32)
            .collect()
    }
}

/// Run the canonical reference universe in the browser and return the same
/// text the native build writes to the golden file.
///
/// This is the whole cross-platform determinism claim, executable. If the
/// string differs from `crates/kernel/tests/golden/disc_seed42.txt`, then
/// native and wasm are not running the same universe.
#[wasm_bindgen]
pub fn golden_trajectory() -> String {
    golden::trajectory_text()
}

#[wasm_bindgen]
pub fn golden_steps() -> usize {
    golden::STEPS
}

#[wasm_bindgen]
pub fn golden_bodies() -> usize {
    golden::N + 1
}
