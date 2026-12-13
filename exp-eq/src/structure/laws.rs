//! Universal identities on the positive orthant. The three blocks of formal
//! variables stand for ln(t), t, exp(t). They are algebraically independent:
//! in one variable the monomials exp(kt) t^m ln(t)^n have distinct growth at
//! infinity (lexicographic in k,m,n). Fix the other variables and induct.
//! Thus each nonzero denominator excludes only a closed set with empty
//! interior, by analyticity. Clearing denominators on the common domain
//! gives exactly the polynomial identities in this rational function field.
use super::{F, Field, Instruction, Poly, normalize, product, tex};

pub(super) fn compile(input: &str) -> Result<(Field, Vec<F>), String> {
    let parsed = tex::parametric(input)?;
    let n = parsed.parameters.len();
    let mut parameters = parsed.parameters.into_iter().enumerate().peekable();
    let mut program = parsed.program.into_iter();
    let mut values = vec![];
    loop {
        if let Some((i, _)) = parameters.next_if(|&(_, slot)| slot == values.len()) {
            values.push(F::variable(n + i));
            continue;
        }
        match program.next() {
            None => break,
            Some(Instruction::Nonzero(p)) => {
                if p.substitute(&values).num.is_zero() {
                    return Err(
                        "Undefined: an expression required to be nonzero vanishes identically"
                            .into(),
                    );
                }
            }
            Some(Instruction::Function { log, arg }) => {
                let a = normalize(arg.substitute(&values));
                values.push(if log {
                    log_product(&a.num, n)?.add(&log_product(&a.den, n)?.neg())
                } else {
                    exp_sum(a, n)?
                });
            }
        }
    }
    let tuple = parsed
        .targets
        .iter()
        .map(|t| normalize(t.substitute(&values)))
        .collect();
    // Distinct primes are multiplicatively independent, so each log slot
    // is free and the differential basis is diagonal. These are formal
    // placeholders, not specializations: never evaluate them or ask for signs.
    let (mut field, _) = Field::build(vec![]).unwrap();
    for p in (2..).filter(|&p| (2..p).all(|d| p % d != 0)).take(3 * n) {
        field.adjoin(true, F::constant(p));
    }
    Ok((field, tuple))
}

fn log_product(p: &Poly, n: usize) -> Result<F, String> {
    let (m, c) = p.0.first_key_value().ok_or("Undefined: log of zero")?;
    if p.0.len() != 1 || *c != 1.into() || m.iter().any(|&i| i < n) {
        return Err("expected a product or quotient of positive parameters and their exponentials inside log".into());
    }
    Ok(m.iter()
        .fold(F::constant(0), |sum, &i| sum.add(&F::variable(i - n))))
}

fn exp_sum(a: F, n: usize) -> Result<F, String> {
    let err = "exp requires an integer linear combination of parameters and their logarithms (no constant term)";
    if a.den.as_integer() != Some(1.into()) {
        return Err(err.into());
    }
    let mut factors = vec![];
    let mut powers = vec![];
    for (m, c) in a.num.0 {
        let [i] = m[..] else {
            return Err(err.into());
        };
        if i >= 2 * n {
            return Err(err.into());
        }
        factors.push(F::variable(i + n));
        powers.push(c);
    }
    Ok(product(&factors, &powers))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure::{ideal, query};

    fn law(input: &str, equation: &str) {
        let (field, tuple) = compile(input).unwrap();
        assert_eq!(field.independent_indices(&tuple).len(), tuple.len() - 1);
        let basis = field.ideal(&tuple);
        assert_eq!(basis.len(), 1);
        let p = query::parse(equation, tuple.len()).unwrap();
        assert!(ideal::normal_form(&p.num, &basis).num.is_zero());
    }

    #[test]
    fn log_cycles_and_rectangles() {
        law(r"\log_a b,\log_b c,\log_c a", "x1*x2*x3=1");
        law(r"\log_a c,\log_a d,\log_b c,\log_b d", "x1*x4=x2*x3");
    }

    #[test]
    fn symmetric_log_law() {
        law(
            r"\log_{a*b} c,\log_{b*c} a,\log_{c*a} b",
            "2*x1*x2*x3+x1*x2+x2*x3+x3*x1=1",
        );
    }

    #[test]
    fn inverse_maps_and_signed_powers() {
        law(
            r"\ln(a^2*b^{-3}*\exp(c)), \log a, \ln b, c",
            "x1=2*x2-3*x3+x4",
        );
        law(r"\exp(2*a-b+\ln c), \exp(a), \exp(b), c", "x1*x3=x2^2*x4");
        law(r"(\ln a-\ln b)^2, \ln(a/b)", "x1=x2^2");
    }

    #[test]
    fn no_specialization_to_constants_or_analytic_derivatives() {
        let (f, t) = compile(r"a, \ln(a), \exp(a), b, \ln(b), \exp(b)").unwrap();
        assert_eq!(f.independent_indices(&t).len(), 6);
        assert!(f.ideal(&t).is_empty());
        let (f, t) = compile(r"\log_a b, \log_b c, \log_c d").unwrap();
        assert_eq!(f.independent_indices(&t).len(), 3);
    }

    #[test]
    fn check_the_common_domain_before_cancellation() {
        law(r"1/(a-b),a,b", "x1*(x2-x3)=1");
        for input in [
            r"\log_{a/a} b",
            r"\ln(0)",
            r"0/(\ln(a*b)-\ln a-\ln b)",
            r"(a-a)^{-1}",
            r"0*(1/(\exp(\ln b)-b))",
        ] {
            assert!(
                matches!(compile(input), Err(s) if s.starts_with("Undefined")),
                "{input}"
            );
        }
        for input in [
            "e",
            r"\exp(1)",
            r"\ln(-a)",
            r"\ln(a+b)",
            r"\ln(\ln a)",
            r"\exp(a*b)",
            r"a^{1/2}",
            "ab",
        ] {
            assert!(compile(input).is_err(), "{input}");
        }
        assert!(tex::tuple("a").is_err());
    }
}
