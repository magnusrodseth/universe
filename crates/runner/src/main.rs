//! Headless runner.
//!
//! Exists so that long runs, golden-file regeneration and cross-checking can
//! happen without a browser. Deliberately dependency-free: a CLI arg parser
//! is not worth pulling into a crate whose whole point is reproducibility.

use std::process::ExitCode;

use universe_kernel::consts::{AU, SOLAR_MASS};
use universe_kernel::world::Solver;
use universe_kernel::{golden, scenario};

const USAGE: &str = "\
universe, a deterministic n-body runner

USAGE:
  universe golden                 print the reference trajectory (both solvers)
  universe run [OPTIONS]          run a universe and print checkpoint hashes

OPTIONS (run):
  --seed <u64>        seed                        [default: 42]
  --bodies <usize>    orbiting bodies             [default: 64]
  --ticks <u64>       ticks to simulate           [default: 2000]
  --every <u64>       ticks between checkpoints   [default: 200]
  --theta <f64>       0 = exact pairwise          [default: 0.5]
";

fn arg<T: std::str::FromStr>(args: &[String], name: &str, fallback: T) -> Result<T, String> {
    match args.iter().position(|a| a == name) {
        None => Ok(fallback),
        Some(i) => args
            .get(i + 1)
            .ok_or_else(|| format!("{name} needs a value"))?
            .parse()
            .map_err(|_| format!("{name}: could not parse value")),
    }
}

fn run(args: &[String]) -> Result<(), String> {
    let seed = arg(args, "--seed", 42u64)?;
    let bodies = arg(args, "--bodies", 64usize)?;
    let ticks = arg(args, "--ticks", 2000u64)?;
    let every = arg(args, "--every", 200u64)?.max(1);
    let theta = arg(args, "--theta", 0.5f64)?;

    let mut w = scenario::disc(seed, bodies, SOLAR_MASS, 0.4 * AU, 5.0 * AU);
    w.set_solver(if theta <= 0.0 {
        Solver::Naive
    } else {
        Solver::BarnesHut { theta }
    });

    let e0 = w.total_energy();
    println!("# seed={seed} bodies={bodies} solver={:?} dt={}s", w.solver(), w.dt());
    println!("{:>10}  {:>16}  {:>12}", "tick", "state_hash", "dE/E");

    for tick in 0..=ticks {
        if tick > 0 {
            w.step();
        }
        if tick % every == 0 {
            let drift = (w.total_energy() - e0) / e0;
            println!("{tick:>10}  {:016x}  {drift:>12.3e}", w.state_hash());
        }
    }

    if !w.all_finite() {
        return Err("simulation produced a non-finite value".into());
    }
    Ok(())
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("golden") => {
            print!("{}", golden::trajectory_text());
            Ok(())
        }
        Some("run") => run(&args),
        _ => {
            eprint!("{USAGE}");
            return ExitCode::from(2);
        }
    };

    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
