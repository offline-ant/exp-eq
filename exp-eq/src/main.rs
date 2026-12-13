use exp_eq::{
    certify, difference, discover, equality, express, generate, independence, reduce, relations,
    verify,
};

fn invalid<T>(message: String) -> T {
    eprintln!(
        r"{message}
usage: exp-eq 'e^{{\ln(2)}} = 2'
       exp-eq --difference '\ln(6)' or '\ln(6) = \ln(3)'
       exp-eq --independence '\ln(2), \ln(3)'
       exp-eq --certify 'e, e^e, e^{{e^e}}'
       exp-eq --verify FILE
       exp-eq --relations 'e^2, e^3, e^5'
       exp-eq --reduce 'e^2, e^3, e^5' 'x1*x2 = x3'
       exp-eq --express 'e^2, e^3' 'e'
       exp-eq --discover '\ln([1..20]+\sqrt{{5}})' 1
       exp-eq --generate '2,3,5' '+,*,/,ln,exp,sqrt' 3 2"
    );
    std::process::exit(2);
}

fn number(value: &str, name: &str) -> usize {
    value
        .parse()
        .unwrap_or_else(|_| invalid(format!("expected a nonnegative {name}")))
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let result = match args.as_slice() {
        [input] if !input.starts_with("--") => equality(input).map(str::to_owned),
        [option, input] => match option.as_str() {
            "--independence" => independence(input).map(|r| r.to_string()),
            "--certify" => certify(input),
            "--verify" => std::fs::read_to_string(input)
                .map_err(|e| format!("{input}: {e}"))
                .and_then(|text| verify(&text)),
            "--difference" => difference(input),
            "--relations" => relations(input),
            _ => invalid(format!("unexpected arguments: {option}")),
        },
        [option, input, p] if option == "--reduce" => reduce(input, p),
        [option, available, target] if option == "--express" => express(available, target),
        [option, input, d] if option == "--discover" => discover(input, number(d, "degree")),
        [option, seeds, ops, depth, degree] if option == "--generate" => {
            generate(seeds, ops, number(depth, "depth"), number(degree, "degree"))
        }
        _ => invalid("expected an equation or an option with its arguments".into()),
    };
    println!("{}", result.unwrap_or_else(invalid));
}
