# Assumptions

Running log of every decision made without asking, and why. Each entry is a
thing that could reasonably have gone the other way.

---

## A1. Determinism is the top-priority invariant, above performance and features

Everything else in the design (lazy LOD, save files, replay, the chronicle)
depends on `(seed, tick) -> state` being a function. So when determinism and
speed conflict, determinism wins, and the conflict is resolved in a test.

**Consequence:** the kernel is single-threaded for now. A rayon parallel sum
reassociates float addition and gives different answers run to run.

---

## A2. Randomness is counter-based, not stateful

`rng::stream(seed, entity, tick, purpose) -> u64` rather than an RNG object
with a `next()` method.

**Why:** a stateful stream forces you to simulate the whole universe in a
fixed order to reach any given draw. Counter-based randomness is addressable,
so any point can be computed in isolation. This is the single decision that
makes lazy generation possible at all.

**Verified by:** `stream_is_addressable_not_sequential` in
`crates/kernel/tests/rng.rs`.

---

## A3. SplitMix64 as the mixing function

Not a cryptographic hash, not a cheaper mixer.

**Why:** ~1 ns, no state, published test vectors, and a strong enough
avalanche that folding four coordinates through it does not correlate them.
We do not need cryptographic strength; nobody is attacking the universe.

**Independent oracle:** `scripts/oracle_rng.mjs` implements SplitMix64 in
JS/BigInt from the published definition. `mix(0) == 0xe220a8397b1dcdaf` is the
canonical published vector, which anchors the oracle to the real algorithm.
Rust test expectations are copied from the oracle's output, so the test can
disagree with the implementation.

---

## A4. `unit()` uses the top 53 bits, not a modulo

`(bits >> 11) as f64 / 2^53`.

**Why:** both the integer-to-float conversion and the division by a power of two
are exact in IEEE 754, so this contributes no platform-dependent rounding.
A modulo-based mapping would be biased and would introduce a division that is
not exact.

---

## A5. Sector size is 2^40 metres (~1.1e12 m, ~7.3 AU)

Positions are `{ sector: [i64; 3], local: [f64; 3] }`, local always in
`[0, 2^40)`.

**Why 2^40:** f64 has a 52-bit significand, so worst-case precision within a
sector is 2^40 · 2^-52 = 2^-12 m ≈ 0.24 mm. Fine enough for anything short of
surface detail, and a power of two so that conversions between sector and
local coordinates are exact
rather than rounded.

**Total addressable range:** 2^63 · 2^40 ≈ 1e31 m, against an observable
universe of ~8.8e26 m across. Four orders of headroom.

**Accepted limitation:** displacement between two *far apart* positions still
loses absolute precision, because 1e26 ± 1 genuinely does not fit in one f64.
That is unavoidable and fine. Physics only ever runs on near-neighbours
within a chunk, where full precision holds.

---

## A6. Physics is f64, not fixed-point

**Why:** IEEE 754 `+ - * / sqrt` are correctly rounded and therefore identical
on every platform we target. Fixed-point would also be deterministic but costs
range and readability for no gain, given we ban the transcendentals anyway.

**The real risk is not f64, it is libm.** `sin`/`cos`/`exp`/`powf` are *not*
correctly rounded and differ between the three implementations we actually
compile against: Apple's libm on macOS, glibc on Linux, and the musl-derived
`libm` crate on `wasm32-unknown-unknown`. Rust's own docs warn that precision
"can even differ within the same execution from one invocation to the next".
They are banned from the kernel. If a law later needs one, it must come from
the pure Rust `libm` crate, not from `f64`.

**Exempt, because IEEE 754 specifies them exactly:** `sqrt`, `floor`, `ceil`,
`trunc`, `round`, `abs`, `copysign`, `min`, `max` (clause 5), and `mul_add`
(clause 5.1 `fusedMultiplyAdd`). `mul_add` is a hardware instruction on
aarch64 and a software call on wasm32, so it is a cross-implementation
equivalence rather than a shared instruction; if it is ever used for accuracy,
pin it with a cross-target golden test.

**Enforced, not merely documented.** `tests/no_transcendentals.rs` scans the
kernel sources for the banned method names. `powi` is on the banned list too:
LLVM lowers it to repeated multiplication and is free to choose the
association order.

---

## A7. Time is `u64` ticks, never a float, never wall clock

Physical `dt` is a compile-time constant per LOD band. Tick counts are exact
integers forever, so tick 10^12 is as precise as tick 1. A float clock would
start losing tick boundaries around 2^53 and drift differently per platform.

---

## A8. Gravity lives in the kernel; there is no `Law` plugin system yet

The original sketch had a `laws` crate with a `Law` trait. Not built.

**Why:** there is exactly one law. A plugin system with one plugin is a guess
about the second one. When a second law arrives at a different LOD band, the
trait can be extracted from two real implementations instead of one imagined
interface.

---

## A9. The state hash canonicalises NaN and signed zero

**NaN:** the WebAssembly Core Specification leaves NaN payload bits
nondeterministic. Two NaNs equal as values can carry different bits on wasm
than on native, so hashing raw bits would report a divergence that is not one.
All NaNs fold to `0x7ff8000000000000`.

**Signed zero:** `-0.0 == 0.0` is true but the bit patterns differ, and which
one you land on depends on rounding history. Both fold to `+0`.

Separately, `all_finite()` exists so a run can assert no NaN was ever produced
in the first place, which is the stronger property.

---

## A10. Barnes-Hut is the shipped solver; naive O(n²) stays the oracle

`Solver::Naive` is exact. Every pair is applied equal-and-opposite, so momentum
is conserved structurally. `Solver::BarnesHut` walks the tree once per body,
which breaks Newton's third law by construction, so momentum drifts at the
level of the force error.

**The trade is deliberate.** Naive remains the reference that Barnes-Hut is
tested against (`tests/barnes_hut.rs`), and the momentum-conservation test runs
against Naive only. Measured at 2000 bodies in the browser: **84 fps with
Barnes-Hut against 14 fps naive**, a 6x speedup.

Force error is normalised by the system's RMS acceleration, not per body. The
central star sits near the disc's centre of mass, so the pull on it nearly
cancels and its true acceleration is ~4e-11 m/s² against ~5e-4 for everything
else. A per-body denominator reports a meaningless 15% error for that one body.

---

## A11. Tree construction and traversal order are fixed, not incidental

Bodies are inserted in index order and children are always visited 0..7. Float
addition is not associative, so a different visit order gives different bits.
This is why the octree cannot be parallelised naively and why nothing in it
iterates a hash map.

---

## A12. Barnes-Hut uses GADGET-2's relative opening guard

A cell is opened unconditionally when the body lies inside its slightly
expanded box (`|r_k - c_k| <= 0.6 l` on every axis), whatever the angle test
says.

**Why:** a bare geometric criterion has unbounded worst-case error when a body
is close to or inside an accepted cell (Salmon & Warren 1994). The guard costs
three comparisons and removes the failure class. See `docs/RESEARCH.md` §6.4.

Note also that the analytic error bound for a monopole-only tree at
`theta = 0.5` is vacuous. The 1% figure asserted in the tests is an empirical
measurement against the exact solver, not a theoretical guarantee.

---

## A13. Softening and timestep are coupled, and the shipped disc does not satisfy the relation

**This one is a real defect, found by the literature review and left partly
open. Read before changing scenario parameters.**

Inside the softening radius a Plummer potential is a harmonic oscillator of
angular frequency `sqrt(G·M/eps³)`, and leapfrog is linearly stable on a
harmonic oscillator only while `dt·omega < 2`. So `eps` and `dt` cannot be
chosen independently. `World::leapfrog_stability_ratio()` reports `dt·omega`.

The original `eps = 1e7 m` at `dt = 3600 s` gives a ratio of ~1300 against a
limit of 2. Measured effect on a head-on plunge into a solar mass: **6.9e4
relative energy error**, against 3.0e-4 when the ratio is 0.01. The interaction
is not approximated, it is destroyed.

**Current status.** The disc scenario still runs at a ratio well above 2. It is
safe anyway, but for a reason that is a property of the scenario rather than of
the integrator. No body ever comes near the star. Perihelion stays above
0.21 AU while `eps` is 1.2e8 m, a margin of more than 1000x.
`disc_bodies_stay_far_outside_the_softened_core` pins that reasoning down so it
cannot rot silently.

**What that leaves open.** A scenario that does produce close encounters with a
massive body (a cluster, a merger, anything at higher LOD) must either derive
`eps` from `dt` via `eps >= (G·M_max·(dt/eta)²)^(1/3)` with `eta ~ 0.01`, or
carry per-species softening. Do not simply raise the body count and assume the
current parameters hold.

One more thing is unresolved. Plummer is the weakest of the standard kernels
(Dehnen 2001 measured significantly larger force errors than compact kernels,
and it perturbs the force at *all* radii rather than going exactly Newtonian
outside `eps`). Kept for simplicity. Results within a few `eps` are
known-unreliable. If it is ever swapped for a cubic B-spline kernel, the force
and the potential must change in the same commit or energy conservation breaks.

---

## A14. The disc is sampled by rejection, not by trigonometry

`r·cos(theta), r·sin(theta)` is the obvious way to place bodies on a disc and
it is banned here: `sin`/`cos` route through the platform libm, which is not
correctly rounded and differs between macOS, glibc and the wasm shim. Rejection
sampling in the unit square reaches the same distribution using only multiply,
add and compare, all exact in IEEE 754.

Cost: ~21% of samples rejected. The loop is bounded at 64 attempts with a
deterministic fallback, which is never reached in practice (probability
~1e-42).

---

## A15. Disc orbits are elliptical, not circular

Orbital speed is perturbed by up to ±16% of the circular value, which turns
circles into ellipses of varying eccentricity. Kept well below the escape ratio
`sqrt(2) - 1 ~ 0.414` so every orbit stays bound.

**Why:** perturbing the *speed* rather than the radius keeps every body inside
the requested annulus at t=0, so the annulus invariant still holds exactly. The
differential precession is also what gives the disc visible structure instead
of concentric rings.

---

## A16. Renderer decisions, all made for frame cost

- **Positions are read through a `Float32Array` view over wasm memory.**
  Returning a `Vec<f32>` allocates and copies every frame.
- **Bodies are batched into six spectral buckets**, one `fillStyle` change per
  bucket instead of one per body. Canvas state changes dominate at these counts.
- **Spectral bucket is computed once at spawn**, which keeps a square root out
  of the render loop.
- **`total_energy()` is polled once a second, not per frame.** It is O(n²), the
  same cost as a physics step. Polling it at 60 Hz was roughly a quarter of the
  frame budget.
- **Device pixel ratio is capped at 1.5.** Full retina quadruples the fill cost
  of the trail fade for no visible gain.
- **The AU scale ring lives on a second, static canvas**, so the trail fade
  never smears it and it costs nothing per frame.

---

## A17. The golden file covers both solvers

The interactive viewer runs Barnes-Hut. Proving determinism only for the naive
path would leave the code people actually watch unverified. Both trajectories
are recorded, and the browser check diffs all 22 checkpoints.


---

## A18. Integer overflow is a determinism bug, not just a crash

`Pos::displacement_from` and `normalise_axis` use `wrapping_sub`/`wrapping_add`
on the `i64` sector, never plain `-`/`+`.

**Why:** plain arithmetic panics on overflow in debug and wraps in release.
That is a debug/release behavioural divergence *inside the kernel*, which is
precisely what the pinned release profile in `Cargo.toml` exists to prevent.
The wasm build is always optimised, so the divergence would surface as a
determinism failure rather than as an honest crash.

The displacement between sectors that far apart is numerically meaningless
either way, as A5 already concedes. Meaningless and identical on every target
is acceptable. Meaningless and profile-dependent is not.

Found by the literature review (`docs/RESEARCH.md` §6.8) after the code had
already shipped, which is a good argument for the review having been worth
running.

---

## A19. PCG would have been the wrong choice, and the reason is worth recording

SplitMix64's finalizer used as `mix(counter)` is a genuine stateless bijection,
which is exactly what addressable procedural generation needs. The documented
SplitMix weaknesses all concern `mixGamma` and `split()`, neither of which this
code uses.

**PCG was the trap.** It is stateful. Seeking to an arbitrary coordinate would
need an O(log n) jump-ahead plus an injective tuple-to-index map, which would
have quietly destroyed the addressability property A2 exists to protect.

**Philox** (Salmon et al., SC11) is the credentialed alternative if the
mixer's statistical quality ever needs defending in writing, at roughly 3x the
cost.

One claim to avoid: `mix` is a bijection, so it provably never collides where a
true random source sometimes would. That is inherent to every counter-based
generator and harmless here, but "strong avalanche" must not drift into
"statistically indistinguishable from random".
