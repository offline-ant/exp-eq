use exp_eq::{Solver, Status, independence};
use std::io::IsTerminal;

fn invalid<T>(message: String) -> T {
    eprintln!(
        r"{message}
usage: exp-eq [--difference] 'e^{{\ln(2)}} = 2'
       exp-eq --independence '\ln(2), \ln(3)'"
    );
    std::process::exit(2);
}

fn main() {
    let mut args = std::env::args().skip(1);
    let first = args.next().unwrap_or_default();
    if first == "--independence" {
        let result = independence(&args.next().unwrap_or_default()).unwrap_or_else(invalid);
        println!("{result}");
        return;
    }
    let mut solver = if first == "--difference" {
        Solver::difference(&args.next().unwrap_or_default())
    } else {
        Solver::new(&first)
    }
    .unwrap_or_else(invalid);
    let interactive = std::io::stderr().is_terminal();
    let mut steps = 0u64;
    loop {
        steps += 1;
        let status = solver.step();
        if interactive && (steps.is_multiple_of(10000) || status != Status::Searching) {
            eprint!("\rround {}, {steps} steps", solver.round());
        }
        if status != Status::Searching {
            if interactive {
                eprintln!();
            }
            if let Some(answer) = solver.answer() {
                println!("{answer}");
            } else {
                println!("{status:?}");
            }
            return;
        }
    }
}
