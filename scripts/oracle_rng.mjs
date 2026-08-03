// Independent oracle for the kernel RNG, written in JS/BigInt.
// Deliberately NOT a port of the Rust code: written from the published
// SplitMix64 definition so that agreement between the two is evidence,
// not a tautology.
//
// SplitMix64 finalizer (Steele, Lea, Flood 2014):
//   z = x + 0x9E3779B97F4A7C15
//   z = (z ^ (z >>> 30)) * 0xBF58476D1CE4E5B9
//   z = (z ^ (z >>> 27)) * 0x94D049BB133111EB
//   return z ^ (z >>> 31)

const M = (1n << 64n) - 1n;
const GOLDEN = 0x9e3779b97f4a7c15n;
const MUL1 = 0xbf58476d1ce4e5b9n;
const MUL2 = 0x94d049bb133111ebn;

function mix(x) {
  let z = (x + GOLDEN) & M;
  z = ((z ^ (z >> 30n)) * MUL1) & M;
  z = ((z ^ (z >> 27n)) * MUL2) & M;
  return (z ^ (z >> 31n)) & M;
}

// Counter-based composition: four independent coordinates folded in turn.
function stream(seed, entity, tick, purpose) {
  let h = mix(seed);
  h = mix(h ^ entity);
  h = mix(h ^ tick);
  h = mix(h ^ purpose);
  return h;
}

// unit float in [0, 1): top 53 bits, the standard construction
function unit(bits) {
  return Number(bits >> 11n) / 2 ** 53;
}

const cases = [
  [0n, 0n, 0n, 0n],
  [1n, 0n, 0n, 0n],
  [0n, 1n, 0n, 0n],
  [0n, 0n, 1n, 0n],
  [0n, 0n, 0n, 1n],
  [42n, 7n, 1000n, 3n],
  [0xdeadbeefcafebaben, 999n, 123456789n, 17n],
];

console.log("mix() single-step vectors:");
for (const x of [0n, 1n, 2n, 0xffffffffffffffffn]) {
  console.log(`  mix(0x${x.toString(16)}) = 0x${mix(x).toString(16).padStart(16, "0")}`);
}

console.log("\nstream() vectors:");
for (const [s, e, t, p] of cases) {
  const v = stream(s, e, t, p);
  console.log(
    `  stream(0x${s.toString(16)}, ${e}, ${t}, ${p}) = 0x${v.toString(16).padStart(16, "0")}  unit=${unit(v)}`,
  );
}
