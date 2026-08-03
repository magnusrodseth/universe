//! Barnes-Hut octree.
//!
//! Groups distant bodies into their combined centre of mass, turning the
//! O(n^2) force sum into O(n log n). The approximation is controlled by the
//! opening angle `theta`: a cell of width `s` seen from distance `d` is
//! collapsed to a single point when `s/d < theta`.
//!
//! Determinism notes, which constrain the implementation more than speed does:
//!
//! - Bodies are inserted in index order, so the tree shape is a pure function
//!   of the positions.
//! - Children are always visited in the same fixed order, so each body's
//!   force sum accumulates in the same order every run. Float addition is not
//!   associative, so a different visit order would give different bits.
//! - Nothing here allocates per body or iterates a hash map.

use crate::consts::G;
use crate::space::Vec3;

const EMPTY: u32 = u32::MAX;

/// Depth cap for coincident bodies. Beyond this, bodies that keep landing in
/// the same octant are chained into one leaf instead of subdividing forever.
const MAX_DEPTH: u32 = 26;

struct Node {
    center: Vec3,
    half: f64,
    /// Centre of mass of everything below this node.
    com: Vec3,
    mass: f64,
    child: [u32; 8],
    /// Head of this leaf's body chain, or `EMPTY` for internal/empty nodes.
    body: u32,
}

impl Node {
    fn new(center: Vec3, half: f64) -> Node {
        Node { center, half, com: Vec3::ZERO, mass: 0.0, child: [EMPTY; 8], body: EMPTY }
    }

    fn is_internal(&self) -> bool {
        self.child.iter().any(|&c| c != EMPTY)
    }
}

#[derive(Default)]
pub struct Octree {
    nodes: Vec<Node>,
    /// Chain link per body, parallel to the position array.
    next_body: Vec<u32>,
    stack: Vec<u32>,
}

impl Octree {
    pub fn new() -> Octree {
        Octree::default()
    }

    /// Rebuild from scratch. Buffers are reused, so steady-state stepping
    /// does not allocate.
    pub fn rebuild(&mut self, rel: &[Vec3], mass: &[f64]) {
        self.nodes.clear();
        self.next_body.clear();
        self.next_body.resize(rel.len(), EMPTY);

        if rel.is_empty() {
            return;
        }

        // Cube that encloses every body, grown slightly so that a body
        // exactly on the boundary still lands inside.
        let (mut lo, mut hi) = (rel[0], rel[0]);
        for p in rel.iter().skip(1) {
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let center = (lo + hi) * 0.5;
        let extent = (hi.x - lo.x).max(hi.y - lo.y).max(hi.z - lo.z);
        let half = if extent > 0.0 { extent * 0.5 * 1.0001 } else { 1.0 };

        self.nodes.push(Node::new(center, half));
        for b in 0..rel.len() {
            self.insert(b as u32, rel);
        }
        self.accumulate(0, rel, mass);
    }

    fn octant(&self, n: usize, p: Vec3) -> usize {
        let c = self.nodes[n].center;
        (p.x >= c.x) as usize | ((p.y >= c.y) as usize) << 1 | ((p.z >= c.z) as usize) << 2
    }

    fn spawn_child(&mut self, n: usize, oct: usize) -> usize {
        let half = self.nodes[n].half * 0.5;
        let c = self.nodes[n].center;
        let center = Vec3::new(
            if oct & 1 != 0 { c.x + half } else { c.x - half },
            if oct & 2 != 0 { c.y + half } else { c.y - half },
            if oct & 4 != 0 { c.z + half } else { c.z - half },
        );
        self.nodes.push(Node::new(center, half));
        let idx = self.nodes.len() - 1;
        self.nodes[n].child[oct] = idx as u32;
        idx
    }

    fn insert(&mut self, b: u32, rel: &[Vec3]) {
        let p = rel[b as usize];
        let mut n = 0usize;
        let mut depth = 0u32;

        loop {
            if self.nodes[n].is_internal() {
                let oct = self.octant(n, p);
                if self.nodes[n].child[oct] == EMPTY {
                    let c = self.spawn_child(n, oct);
                    self.nodes[c].body = b;
                    return;
                }
                n = self.nodes[n].child[oct] as usize;
                depth += 1;
                continue;
            }

            // Empty leaf: take it.
            if self.nodes[n].body == EMPTY {
                self.nodes[n].body = b;
                return;
            }

            // Coincident (or near-coincident) bodies: stop subdividing and
            // chain them, so the tree cannot grow without bound.
            if depth >= MAX_DEPTH {
                self.next_body[b as usize] = self.nodes[n].body;
                self.nodes[n].body = b;
                return;
            }

            // Occupied leaf: push the sitting body down one level, which
            // makes this node internal, then loop to place `b`.
            let sitting = self.nodes[n].body;
            self.nodes[n].body = EMPTY;
            let oct = self.octant(n, rel[sitting as usize]);
            let c = self.spawn_child(n, oct);
            self.nodes[c].body = sitting;
        }
    }

    fn accumulate(&mut self, n: usize, rel: &[Vec3], mass: &[f64]) {
        let mut m = 0.0;
        let mut weighted = Vec3::ZERO;

        let mut b = self.nodes[n].body;
        while b != EMPTY {
            m += mass[b as usize];
            weighted = weighted + rel[b as usize] * mass[b as usize];
            b = self.next_body[b as usize];
        }

        for k in 0..8 {
            let c = self.nodes[n].child[k];
            if c != EMPTY {
                self.accumulate(c as usize, rel, mass);
                m += self.nodes[c as usize].mass;
                weighted = weighted + self.nodes[c as usize].com * self.nodes[c as usize].mass;
            }
        }

        self.nodes[n].mass = m;
        self.nodes[n].com = if m > 0.0 { weighted * (1.0 / m) } else { self.nodes[n].center };
    }

    /// Acceleration on body `i`, in m/s^2.
    ///
    /// `theta_sq` is the squared opening angle. `theta = 0` never approximates
    /// anything and so reproduces the exact pairwise sum.
    ///
    /// A cell that *contains* body `i` is always opened, so a body can never
    /// attract itself: `i` sits inside the cell, so `d < s*sqrt(3)/2`, and the
    /// opening test `s < theta*d` therefore cannot pass while
    /// `theta < 2/sqrt(3) ~ 1.155`. `World` clamps theta to 1.0 for this reason.
    pub fn acceleration(
        &mut self,
        i: usize,
        rel: &[Vec3],
        mass: &[f64],
        theta_sq: f64,
        softening_sq: f64,
    ) -> Vec3 {
        if self.nodes.is_empty() {
            return Vec3::ZERO;
        }

        let p = rel[i];
        let mut a = Vec3::ZERO;
        let mut stack = std::mem::take(&mut self.stack);
        stack.clear();
        stack.push(0);

        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            if node.mass == 0.0 {
                continue;
            }

            if !node.is_internal() {
                let mut b = node.body;
                while b != EMPTY {
                    if b as usize != i {
                        let d = rel[b as usize] - p;
                        let r2 = d.norm_squared() + softening_sq;
                        let inv = 1.0 / r2.sqrt();
                        a = a + d * (G * mass[b as usize] * inv * inv * inv);
                    }
                    b = self.next_body[b as usize];
                }
                continue;
            }

            let d = node.com - p;
            let r2 = d.norm_squared();
            let s = node.half * 2.0;

            // GADGET-2's guard (Springel 2005, eq. 19): open unconditionally
            // when the body lies inside the cell's slightly expanded box,
            // whatever the angle test says. A bare geometric criterion has
            // unbounded worst-case error for a body close to or inside an
            // accepted cell (Salmon & Warren 1994); this removes that whole
            // failure class for a few comparisons.
            let near = 0.6 * s;
            let inside = (node.center.x - p.x).abs() <= near
                && (node.center.y - p.y).abs() <= near
                && (node.center.z - p.z).abs() <= near;

            if !inside && s * s < theta_sq * r2 {
                let inv = 1.0 / (r2 + softening_sq).sqrt();
                a = a + d * (G * node.mass * inv * inv * inv);
            } else {
                for k in 0..8 {
                    let c = node.child[k];
                    if c != EMPTY {
                        stack.push(c);
                    }
                }
            }
        }

        self.stack = stack;
        a
    }
}
