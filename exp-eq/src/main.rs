use exp_eq::{
    Solver, Status, check_law, difference, discover, independence, laws, reduce, relations,
};
use std::io::IsTerminal;

fn invalid<T>(message: String) -> T {
    eprintln!(
        r"{message}
usage: exp-eq [--difference] 'e^{{\ln(2)}} = 2'
       exp-eq --independence '\ln(2), \ln(3)'
       exp-eq --relations 'e^2, e^3, e^5'
       exp-eq --laws '\log_a b, \log_b c, \log_c a' ['x1*x2*x3=1']
       exp-eq --reduce 'e^2, e^3, e^5' 'x1*x2 = x3'
       exp-eq --discover '\ln([1..20]+\sqrt{{5}})' 1"
    );
    std::process::exit(2);
}

fn main() {
    let mut args = std::env::args().skip(1);
    let first = args.next().unwrap_or_default();
    if first.starts_with("--") {
        let input = args.next().unwrap_or_default();
        let result = match first.as_str() {
            "--independence" => independence(&input).map(|r| r.to_string()),
            "--difference" => difference(&input),
            "--laws" => match args.next() {
                Some(p) => check_law(&input, &p),
                None => laws(&input),
            },
            "--relations" => relations(&input),
            "--reduce" => reduce(&input, &args.next().unwrap_or_default()),
            "--discover" => {
                let degree = args
                    .next()
                    .and_then(|d| d.parse().ok())
                    .unwrap_or_else(|| invalid("expected a nonnegative degree".into()));
                discover(&input, degree)
            }
            _ => invalid(format!("unknown option: {first}")),
        };
        if args.next().is_some() {
            invalid::<()>("unexpected argument".into());
        }
        println!("{}", result.unwrap_or_else(invalid));
        return;
    }
    let mut solver = Solver::new(&first).unwrap_or_else(invalid);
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
            println!("{status:?}");
            return;
        }
    }
}
