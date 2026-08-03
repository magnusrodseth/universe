//! Seam: the kernel's source text.
//!
//! A6 bans the libm transcendentals from the kernel because they are not
//! correctly rounded and differ between Apple's libm, glibc, and the
//! musl-derived `libm` the wasm target uses. Until now that ban was a
//! comment, which is a convention rather than a guarantee.
//!
//! IEEE 754 clause 5 operations (`sqrt`, `floor`, `ceil`, `trunc`, `round`,
//! `abs`, `copysign`, `min`, `max`) and clause 5.1 `fusedMultiplyAdd`
//! (`mul_add`) are exactly specified and stay allowed.

use std::fs;
use std::path::Path;

/// Not correctly rounded by IEEE 754, so implementation-dependent.
/// `powi` is included: LLVM lowers it to repeated multiplication whose
/// association order it is free to choose.
const BANNED: &[&str] = &[
    ".sin(", ".cos(", ".tan(", ".asin(", ".acos(", ".atan(", ".atan2(",
    ".sinh(", ".cosh(", ".tanh(", ".exp(", ".exp2(", ".exp_m1(",
    ".ln(", ".ln_1p(", ".log(", ".log2(", ".log10(",
    ".powf(", ".powi(", ".cbrt(", ".hypot(", ".to_degrees(", ".to_radians(",
];

#[test]
fn kernel_sources_use_no_implementation_defined_float_functions() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut offences = Vec::new();
    let mut checked = 0;

    for entry in fs::read_dir(&src).expect("kernel src/ should be readable") {
        let path = entry.unwrap().path();
        if path.extension().and_then(|e| e.to_str()) != Some("rs") {
            continue;
        }
        checked += 1;
        let text = fs::read_to_string(&path).unwrap();
        for (n, line) in text.lines().enumerate() {
            // Skip doc comments and comments; they name these functions
            // precisely in order to explain why they are banned.
            let trimmed = line.trim_start();
            if trimmed.starts_with("//") {
                continue;
            }
            for needle in BANNED {
                if line.contains(needle) {
                    offences.push(format!(
                        "{}:{}: {}\n    {}",
                        path.file_name().unwrap().to_string_lossy(),
                        n + 1,
                        needle,
                        trimmed
                    ));
                }
            }
        }
    }

    assert!(checked >= 6, "expected to scan the kernel modules, saw {checked}");
    assert!(
        offences.is_empty(),
        "kernel uses float functions that are not correctly rounded, so \
         native and wasm can disagree in the last bits:\n{}\n\nIf one is \
         genuinely needed, take it from the pure-Rust `libm` crate rather \
         than from `f64`, and record it in ASSUMPTIONS.md A6.",
        offences.join("\n")
    );
}
