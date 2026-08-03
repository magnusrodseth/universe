use universe_kernel::consts::{AU, G, SOLAR_MASS};
use universe_kernel::space::{Pos, Vec3};
use universe_kernel::world::{Body, World};

fn plunge(dt: f64, soft: f64, steps: usize) -> (f64, f64, f64) {
    let mut w = World::new(dt, soft);
    w.spawn(Body { pos: Pos::ORIGIN, vel: Vec3::ZERO, mass: SOLAR_MASS });
    w.spawn(Body { pos: Pos::ORIGIN.offset(Vec3::new(AU, 0.0, 0.0)), vel: Vec3::ZERO, mass: SOLAR_MASS * 1e-9 });
    let e0 = w.total_energy();
    let (mut first, mut second) = (0.0f64, 0.0f64);
    for s in 0..steps {
        w.step();
        let e = ((w.total_energy() - e0) / e0).abs();
        if s < steps / 2 { first = first.max(e) } else { second = second.max(e) }
    }
    let ratio = dt * (G * SOLAR_MASS / (soft * soft * soft)).sqrt();
    (ratio, first, second)
}

fn main() {
    println!("{:>8} {:>11} {:>9} {:>11} {:>11}", "dt", "eps", "ratio", "err_early", "err_late");
    for eta in [0.1f64, 0.03, 0.01, 0.003] {
        let dt = 600.0f64;
        let soft = (G * SOLAR_MASS * (dt / eta).powi(2)).cbrt();
        let (r, a, b) = plunge(dt, soft, 80_000);
        println!("{dt:>8.0} {soft:>11.3e} {r:>9.4} {a:>11.3e} {b:>11.3e}");
    }
    println!("-- undersized softening (the original bug) --");
    let (r, a, b) = plunge(600.0, 1.0e7, 80_000);
    println!("{:>8.0} {:>11.3e} {r:>9.1} {a:>11.3e} {b:>11.3e}", 600.0, 1.0e7);
}
