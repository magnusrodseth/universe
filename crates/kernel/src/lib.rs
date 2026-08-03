//! The deterministic heart of the universe.
//!
//! Everything in this crate must produce bit-identical results on every
//! platform we target (native aarch64/x86_64 and `wasm32-unknown-unknown`).
//! That is a hard constraint, not an aspiration, and it forbids:
//!
//! - the libm transcendentals (`sin`, `cos`, `exp`, `powf`, `atan2`, ...),
//!   which differ in their last bits between platform libm implementations.
//!   `sqrt` is exempt: IEEE 754 requires it to be correctly rounded.
//! - `HashMap`/`HashSet` iteration, whose order is randomised per process.
//! - wall-clock time in any form.
//! - non-associative parallel reductions (float `+` is not associative, so a
//!   work-stealing sum gives a different answer run to run).
//!
//! See `ASSUMPTIONS.md` at the repo root for the reasoning behind each.

pub mod rng;

pub mod space;
pub mod consts;
pub mod world;
pub mod scenario;
pub mod golden;
pub mod tree;
