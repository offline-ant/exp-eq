//! Search for witnesses. The checker validates them before returning a proof.
use super::{Field, Z, modular, normalize, tex};
use crate::verifier::{Goal, jacobian, proof};
use std::fmt::Write;

// Deterministic trial points. A miss can only prevent certification.
pub(super) fn samples() -> impl Iterator<Item = u64> {
    let mut x = 1u64;
    std::iter::from_fn(move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        Some(x)
    })
}

/// Produce a plain-text proof of algebraic independence conditional on
/// Schanuel. Failure to find a certificate is not a dependence test.
pub fn certify(input: &str) -> Result<String, String> {
    let unit = Field::rational_unit(&tex::tuple(input)?.0);
    let (mut field, _) = Field::build(&[]).unwrap();
    let mut samples = samples();
    proof(input, |goal| match goal {
        Goal::Function { log, arg } => {
            let arg = normalize(arg.clone());
            if let Some((c, d)) = field.pair_relation(log, &arg) {
                if !log && d != 1.into() {
                    return Err("unsupported: a dependent exponential requires a root".into());
                }
                let mut hint = format!("rewrite {d}");
                for x in c {
                    write!(hint, " {x}").unwrap();
                }
                return Ok(hint);
            }
            // Share one generator for explicit rational exponents, e.g.
            // t = exp(1/6) for exp(1/2), exp(1/3).
            let mut hint = "extend".to_owned();
            let mut generator = arg.clone();
            if !log {
                let mut scale = Z::from(1);
                if let Some(u) = &unit {
                    let ratio = normalize(arg.mul(&u.clone().inverse()));
                    if ratio.den.as_integer() == Some(1.into())
                        && let Some(n) = ratio.num.as_integer()
                    {
                        scale = n;
                        generator = u.clone();
                    }
                }
                write!(hint, " {scale}").unwrap();
            }
            field.extend(log, generator, None);
            Ok(hint)
        }
        Goal::Characters(ys) => modular::characters(ys),
        Goal::Jacobian(fs, n) => {
            for _ in 0..16 {
                let at: Vec<_> = (0..n)
                    .map(|_| Z::from(samples.next().unwrap() % 101))
                    .collect();
                if jacobian(fs, &at) {
                    let mut hint = "jacobian".to_owned();
                    for x in at {
                        write!(hint, " {x}").unwrap();
                    }
                    return Ok(hint);
                }
            }
            Err("no full-rank Jacobian witness found (possibly dependent tuple)".into())
        }
    })
}
