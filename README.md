# universe

A deterministic n-body cosmos, running in the browser from Rust compiled to
WebAssembly. Live at [universe.magnusrodseth.com](https://universe.magnusrodseth.com).

## What this is

A proof of concept, and the question behind it matters more than the simulation
does. Could an agent take a vague brief and drive itself all the way to
something that actually runs, using Rust and wasm instead of reaching for
Three.js?

The brief was small. Demo what WebAssembly can do, and put something worth
looking at on the other end. Everything here was built in one session.

The wasm module is 56 KB, 24 KB gzipped, and it carries the whole simulation.
Gravity, a Barnes-Hut octree, conserved quantities, and a 64-bit fingerprint of
the entire world state. JavaScript does nothing but read a `Float32Array` view
straight into wasm memory and draw it. No physics crosses the boundary, and no
frame allocates.

## How the agent drove itself

Four tools, each doing a job that would otherwise have been guesswork.

**`find-docs`** for API surfaces where guessing is expensive. wasm-bindgen's
attribute macros and Vite's asset handling have both changed recently enough
that training data is the wrong source.

**`tdd`** for the loop. Every test here was written failing first, then made to
pass. That discipline is why the tests assert against outside facts rather than
against the implementation. Kepler's third law fixes the orbital period, the
symplectic property fixes the energy behaviour, and a separate JS implementation
of SplitMix64 fixes the RNG. A test that only restates the code cannot catch
anything.

**`playwriter`** to drive a real Chrome. The agent loaded its own page, read the
DOM, checked the console, took screenshots and looked at them. That is how the
first render got caught being too dim to read, and how a layout bug that pushed
the state hash below the fold got found. Shipping a UI without looking at it is
guessing.

**A background research agent** reading primary sources while the build
continued. This one earned its place, for reasons below.

## What the proof of concept actually showed

**The agent shipped bugs, and a second agent caught them.** The literature
review found two defects in code that had already been committed.

1. The softening length and the timestep were chosen independently. Leapfrog is
   stable on a softened core only while `dt <= 2*sqrt(eps^3/GM)`, and the
   original values exceeded that by 655x. Measured cost on a head-on encounter
   was a relative energy error of 6.9e4. The interaction was not approximated,
   it was destroyed.
2. `Pos::displacement_from` subtracted `i64` sector indices with plain
   arithmetic, which panics in debug and wraps in release. That is a
   debug/release divergence inside a kernel whose entire purpose is
   reproducibility, and since the wasm build is always optimised it would have
   surfaced as a determinism failure rather than as an honest crash.

Both are fixed now, each with a failing test written first. Neither would have
been caught by testing alone, because both sat in regions the happy path never
reaches.

**Verification beats assertion.** The determinism claim is not a sentence in
this README. Clone it, run `cargo test`, and the same golden trajectory comes
out of debug, release and wasm32. The deployed page recomputes it live and diffs
all 22 checkpoints in front of you.

**The prose needed its own review pass.** The first round of UI copy was full of
em dashes and emphatic colons. Readable, and recognisably machine written. Code
review and copy review turn out to be separate jobs.

## Running it

```
cargo test                  # 42 tests, native, debug and release
make dev                    # build wasm, then vite
make check                  # everything that must pass before a deploy
```

Headless:

```
cargo run -p universe-runner -- run --seed 42 --bodies 400 --ticks 10000
cargo run -p universe-runner -- golden
```

## The ideas worth stealing

**Randomness is addressable, not sequential.** `rng::stream(seed, entity, tick,
purpose)` is a pure hash, so star 4921 of galaxy 17 computes without having
touched stars 0..4920. No RNG state exists anywhere. Everything else in the
design follows from this one decision.

**Position is an integer sector plus a local f64.** A universe is ~8.8e26 m
across and we want metre-scale detail inside it. One absolute f64 coordinate
silently loses metres at galactic radius, since `1e26 + 1.0 == 1e26`. Splitting
it keeps sub-millimetre precision locally while addressing ~1e31 m globally.

**Leapfrog, not RK4.** RK4 is more accurate per step and wrong for this. It is
not symplectic, so orbits spiral over long runs. Leapfrog's energy error
oscillates within a bound forever, which is what a universe running for 10^12
ticks needs.

**The transcendental ban.** `+ - * / sqrt` are correctly rounded under IEEE 754
and identical on every target. `sin`, `cos`, `exp` and `powf` are not, and
differ between Apple's libm, glibc, and the musl-derived libm that wasm32 uses.
They are banned from the kernel and a test enforces it, which is why the disc is
sampled by rejection rather than by `r*cos(theta), r*sin(theta)`.

## Layout

```
crates/
  kernel/     the deterministic heart. no I/O, no clock, no HashMap
    rng       counter-based randomness (SplitMix64)
    space     Pos (floating origin), Vec3
    world     bodies, leapfrog KDK, conserved quantities, state hash
    tree      Barnes-Hut octree
    scenario  seed-reproducible starting universes
    golden    the canonical reference universe
  wasm/       thin wasm-bindgen bridge, no physics
  runner/     headless CLI
web/          vite + canvas viewer
docs/
  RESEARCH.md literature review against primary sources
ASSUMPTIONS.md every decision made without asking, and why
```

## What is tested, and against what

| Property | Oracle |
|---|---|
| Orbital period | Kepler's third law |
| Energy error bounded, not growing | the symplectic property |
| Angular momentum conserved | central forces, exactly |
| Momentum conserved | Newton's third law |
| RNG output | a separate JS/BigInt implementation of SplitMix64 |
| `mix(0) == 0xe220a8397b1dcdaf` | the published SplitMix64 test vector |
| Barnes-Hut forces | the exact O(n^2) solver |
| Metre precision at 1e26 m | fails by construction with naive f64 |
| No banned float functions | a scan of the kernel sources |
| Cross-platform agreement | a golden file, checked native and in wasm |

Regenerate the golden deliberately with `UPDATE_GOLDEN=1 cargo test`. A diff
means physics changed, which is either a bug or a decision to re-baseline.

## Numbers

- 400 bodies, Barnes-Hut: 120 fps in Chrome
- 2000 bodies: 84 fps Barnes-Hut against 14 fps naive, a 6x speedup
- Energy drift over a typical run: ~1e-7 relative
- Reference universe (65 bodies, 2000 ticks, both solvers) in wasm: ~95 ms
- wasm payload: 56 KB, 24 KB gzipped

## Scope, honestly

This is a single-scale n-body disc, about 1200 lines of Rust. The name promises
more than exists. There is no level-of-detail system and no chronicle, only an
architecture pointed at them.

`ASSUMPTIONS.md` A13 documents a defect that is still open. The softening length
and the timestep are coupled, and the shipped scenario does not satisfy the
stability relation. It is safe because its bodies never approach the star, which
is a property of that scenario rather than of the integrator. Read it before
raising body counts or writing a scenario with close encounters.

Barnes-Hut breaks momentum conservation by construction, so the naive solver
stays the reference. Plummer softening is the weakest of the standard kernels,
and results within a few softening lengths are unreliable.

## Next

A galaxy at LOD 0 is six numbers, and zooming would promote it into stars
derived from its own seed. After that, the chronicle, an append-only log of
significant events. That is the part that makes these projects worth running.
