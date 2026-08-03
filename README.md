# universe

A deterministic n-body cosmos. Rust core, WebAssembly viewer.

The whole project rests on one claim: **a universe is a pure function of its
seed.** Same seed, same tick, same bits, on native aarch64 and in the browser.
The viewer proves it live by recomputing a reference universe in wasm and
diffing the state-hash trajectory against the one `cargo test` recorded
natively.

```
cargo test                       # 38 tests, native
cd web && npm install && npm run dev
```

The viewer needs the wasm module built first:

```
wasm-pack build crates/wasm --target web --out-dir ../../web/src/wasm --release
cp crates/kernel/tests/golden/disc_seed42.txt web/public/golden/
```

Headless:

```
cargo run -p universe-runner -- run --seed 42 --bodies 400 --ticks 10000
cargo run -p universe-runner -- golden
```

## What makes it work

**Randomness is addressable, not sequential.** `rng::stream(seed, entity, tick,
purpose)` is a pure hash, so star 4921 of galaxy 17 can be computed without
having touched stars 0..4920. There is no RNG state anywhere. This is the
decision that makes lazy generation possible at all, and everything else
follows from it.

**Position is an integer sector plus a local f64.** A universe is ~8.8e26 m
across and we want metre-scale detail inside it. One absolute f64 coordinate
silently loses metres at galactic radius (`1e26 + 1.0 == 1e26`). Splitting it
keeps sub-millimetre precision locally while addressing ~1e31 m globally.

**Leapfrog, not RK4.** RK4 is more accurate per step and wrong for this. It is
not symplectic, so orbits spiral over long runs. Leapfrog's energy error
oscillates within a bound forever, which is what a universe running for 10^12
ticks actually needs.

**The transcendental ban.** `+ - * / sqrt` are correctly rounded under IEEE 754
and therefore identical on every target. `sin`, `cos`, `exp`, `powf` are not,
and differ between macOS libm, glibc and the wasm shim. They are banned from
the kernel, which is why the disc is sampled by rejection rather than by
`r·cos(theta), r·sin(theta)`.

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

Tests assert against independent oracles, never against the implementation:

| Property | Oracle |
|---|---|
| Orbital period | Kepler's third law |
| Energy error bounded, not growing | the symplectic property |
| Angular momentum conserved | central forces, exactly |
| Momentum conserved | Newton's third law |
| RNG output | a separate JS/BigInt implementation of SplitMix64 |
| `mix(0) == 0xe220a8397b1dcdaf` | the published SplitMix64 test vector |
| Barnes-Hut forces | the exact O(n²) solver |
| Metre precision at 1e26 m | fails by construction with naive f64 |
| Cross-platform agreement | a golden file, checked native and in wasm |

Regenerate the golden deliberately with `UPDATE_GOLDEN=1 cargo test`. A diff
means physics changed, which is either a bug or a decision to re-baseline.

## Numbers

- 400 bodies, Barnes-Hut: 120 fps in Chrome
- 2000 bodies: 84 fps Barnes-Hut against 14 fps naive, a 6x speedup
- Energy drift over a typical run: ~1e-7 relative
- Reference universe (65 bodies, 2000 ticks, both solvers) in wasm: ~95 ms

## Known limitations

Read `ASSUMPTIONS.md` A13 before raising body counts or writing a scenario with
close encounters. The softening length and the timestep are coupled, and the
shipped disc does not satisfy the stability relation. It is safe because its
bodies never approach the star, which is a property of that scenario rather
than of the integrator.

Barnes-Hut breaks momentum conservation by construction, so the naive solver
remains the reference. Plummer softening is the weakest of the standard
kernels; results within a few softening lengths are unreliable.

## Next

The architecture is aimed at level-of-detail. A galaxy at LOD 0 is six numbers,
and zooming promotes it into stars derived from its own seed. After that, the
chronicle, which is an append-only log of significant events. That is the part
that makes these projects worth running.
