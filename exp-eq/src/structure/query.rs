//! Polynomials over Q in the original tuple coordinates, before ideal reduction.
use super::{F, Z, normalize};

pub(super) fn parse(text: &str, count: usize) -> Result<F, String> {
    let mut p = Parser { rest: text, count };
    let mut value = p.sum()?;
    if p.eat('=') {
        value = value.add(&p.sum()?.neg());
    }
    if !p.rest.trim().is_empty() {
        return Err(format!("unexpected input: {}", p.rest));
    }
    Ok(normalize(value))
}

struct Parser<'a> {
    rest: &'a str,
    count: usize,
}

impl<'a> Parser<'a> {
    fn eat(&mut self, token: char) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }

    fn digits(&mut self) -> &'a str {
        let n = self.rest.bytes().take_while(u8::is_ascii_digit).count();
        let (digits, rest) = self.rest.split_at(n);
        self.rest = rest;
        digits
    }

    fn sum(&mut self) -> Result<F, String> {
        let mut a = self.product()?;
        loop {
            if self.eat('+') {
                a = a.add(&self.product()?);
            } else if self.eat('-') {
                a = a.add(&self.product()?.neg());
            } else {
                return Ok(a);
            }
        }
    }

    fn product(&mut self) -> Result<F, String> {
        let mut a = self.factor()?;
        loop {
            if self.eat('*') {
                a = a.mul(&self.factor()?);
            } else if self.eat('/') {
                let b = self.factor()?;
                if b.num.is_zero() {
                    return Err("division by zero".into());
                }
                if b.num.as_integer().is_none() {
                    return Err("polynomial division requires a constant divisor".into());
                }
                a = a.mul(&b.inverse());
            } else {
                return Ok(a);
            }
        }
    }

    fn factor(&mut self) -> Result<F, String> {
        let negative = self.eat('-');
        if !negative {
            self.eat('+');
        }
        let mut a = self.atom()?;
        if self.eat('^') {
            let power = normalize(self.atom()?);
            let n = power
                .num
                .as_integer()
                .filter(|_| power.den.as_integer() == Some(1.into()))
                .and_then(|n| usize::try_from(n).ok())
                .ok_or("expected a nonnegative integer exponent")?;
            a = a.power(n);
        }
        Ok(if negative { a.neg() } else { a })
    }

    fn atom(&mut self) -> Result<F, String> {
        if self.eat('x') {
            let i = self
                .digits()
                .parse::<usize>()
                .map_err(|_| "expected an index after x")?;
            if !(1..=self.count).contains(&i) {
                return Err(format!(
                    "x{i} is outside the tuple of length {}",
                    self.count
                ));
            }
            return Ok(F::variable(i - 1));
        }
        let close = if self.eat('(') {
            ')'
        } else if self.eat('{') {
            '}'
        } else {
            return self
                .digits()
                .parse::<Z>()
                .map(F::constant)
                .map_err(|_| format!("expected a polynomial before {:?}", self.rest));
        };
        let a = self.sum()?;
        if !self.eat(close) {
            return Err(format!("expected {close} before {:?}", self.rest));
        }
        Ok(a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equality_preserves_rational_scale_and_original_indices() {
        let p = parse(" -(x1 - x10)^{2}/6 = -x1^2/6 + 1/3*x1*x10 ", 10).unwrap();
        assert_eq!(p.num.0, F::variable(9).power(2).neg().num.0);
        assert_eq!(p.den.as_integer(), Some(6.into()));
        let q = parse("(2*x1*x2-x3)/(-3/2)", 3).unwrap();
        assert_eq!(
            q.num.0,
            [(vec![0, 1], (-4).into()), (vec![2], 2.into())].into()
        );
        assert_eq!(q.den.as_integer(), Some(3.into()));
    }

    #[test]
    fn zero_power_and_large_rational_constants() {
        let q = parse("x1^(0) - 18446744073709551618/4", 1).unwrap();
        assert_eq!(q.num.as_integer(), Some((-9223372036854775807i64).into()));
        assert_eq!(q.den.as_integer(), Some(2.into()));
    }

    #[test]
    fn rejects_invalid_syntax_and_divisors_even_if_they_cancel() {
        for text in [
            "",
            "x0",
            "x3^0",
            "x 1",
            "2x1",
            "x1 x2",
            "x1^2^3",
            "x1^-1",
            "x1^(1/2)",
            "1^x1",
            "x1/x1",
            "0/(x1-x2)",
            "(1/(x1-x1))^0",
            "x1=",
            "1=2=3",
            "(1}",
        ] {
            assert!(parse(text, 2).is_err(), "{text}");
        }
    }
}
