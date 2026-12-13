use exp_eq::{difference, discover, equality, independence, reduce, relations};

fn invalid<T>(message: String) -> T {
    eprintln!(
        r"{message}
usage: exp-eq 'e^{{\ln(2)}} = 2'
       exp-eq --difference '\ln(6)' or '\ln(6) = \ln(3)'
       exp-eq --independence '\ln(2), \ln(3)'
       exp-eq --relations 'e^2, e^3, e^5'
       exp-eq --reduce 'e^2, e^3, e^5' 'x1*x2 = x3'
       exp-eq --discover '\ln([1..20]+\sqrt{{5}})' 1"
    );
    std::process::exit(2);
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let result = match args.as_slice() {
        [input] if !input.starts_with("--") => equality(input).map(str::to_owned),
        [option, input] => match option.as_str() {
            "--independence" => independence(input).map(|r| r.to_string()),
            "--difference" => difference(input),
            "--relations" => relations(input),
            _ => invalid(format!("unexpected arguments: {option}")),
        },
        [option, input, p] if option == "--reduce" => reduce(input, p),
        [option, input, d] if option == "--discover" => {
            let degree = d
                .parse()
                .unwrap_or_else(|_| invalid("expected a nonnegative degree".into()));
            discover(input, degree)
        }
        _ => invalid("expected an equation or an option with its arguments".into()),
    };
    println!("{}", result.unwrap_or_else(invalid));
}
