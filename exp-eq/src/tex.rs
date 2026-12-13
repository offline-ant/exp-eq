use crate::algebra::{Fraction as F, Poly};
use num_bigint::BigInt;

pub enum Instruction {
    Nonzero(Poly),
    Function { log: bool, arg: F },
}

pub struct Equation {
    pub program: Vec<Instruction>,
    pub goal: Poly,
}

pub fn parse(input: &str) -> Result<Equation, String> {
    let (program, difference) = difference(input)?;
    Ok(Equation {
        program,
        goal: difference.num,
    })
}

pub fn difference(input: &str) -> Result<(Vec<Instruction>, F), String> {
    compile(input, |p| {
        let lhs = p.sum()?;
        p.expect("=")?;
        Ok(lhs.add(&p.sum()?.neg()))
    })
}

pub fn tuple(input: &str) -> Result<(Vec<Instruction>, Vec<F>), String> {
    compile(input, |p| p.tuple())
}

/// Parameters and function results share slots in order of first use.
pub struct Parametric {
    pub program: Vec<Instruction>,
    pub parameters: Vec<usize>,
    pub targets: Vec<F>,
}

pub fn parametric(input: &str) -> Result<Parametric, String> {
    let (program, (parameters, targets)) = compile(input, |p| {
        p.parameters = Some(vec![]);
        let targets = p.tuple()?;
        let parameters = p
            .parameters
            .take()
            .unwrap()
            .into_iter()
            .map(|(_, i)| i)
            .collect();
        Ok((parameters, targets))
    })?;
    Ok(Parametric {
        program,
        parameters,
        targets,
    })
}

fn compile<T>(
    input: &str,
    parse: impl FnOnce(&mut Parser) -> Result<T, String>,
) -> Result<(Vec<Instruction>, T), String> {
    let input = input
        .replace("\\left(", "(")
        .replace("\\right)", ")")
        .replace("\\,", " ");
    let mut p = Parser {
        rest: &input,
        program: vec![],
        variables: 0,
        parameters: None,
    };
    let result = parse(&mut p)?;
    if !p.rest.trim().is_empty() {
        return Err(format!("unexpected input: {}", p.rest));
    }
    Ok((p.program, result))
}

struct Parser<'a> {
    rest: &'a str,
    program: Vec<Instruction>,
    variables: usize,
    parameters: Option<Vec<(u8, usize)>>,
}

impl Parser<'_> {
    fn eat(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(tail) = self.rest.strip_prefix(token) {
            self.rest = tail;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, token: &str) -> Result<(), String> {
        if self.eat(token) {
            Ok(())
        } else {
            Err(format!("expected {token} before {:?}", self.rest))
        }
    }

    fn function(&mut self, log: bool, arg: F) -> F {
        let var = F::variable(self.variables);
        self.variables += 1;
        self.program.push(Instruction::Function { log, arg });
        var
    }

    fn divide(&mut self, a: F, b: F) -> F {
        self.program.push(Instruction::Nonzero(b.num.clone()));
        a.mul(&b.inverse())
    }

    fn tuple(&mut self) -> Result<Vec<F>, String> {
        let mut values = vec![self.sum()?];
        while self.eat(",") {
            values.push(self.sum()?);
        }
        Ok(values)
    }

    fn sum(&mut self) -> Result<F, String> {
        let mut a = self.product()?;
        loop {
            if self.eat("+") {
                a = a.add(&self.product()?);
            } else if self.eat("-") {
                a = a.add(&self.product()?.neg());
            } else {
                return Ok(a);
            }
        }
    }

    fn product(&mut self) -> Result<F, String> {
        let mut a = self.power()?;
        loop {
            if self.eat("/") {
                let b = self.power()?;
                a = self.divide(a, b);
            } else if self.eat("*")
                || self.eat("\\cdot")
                || self.eat("\\times")
                || self.rest.starts_with(['(', '{', '\\', 'e'])
            {
                a = a.mul(&self.power()?);
            } else {
                return Ok(a);
            }
        }
    }

    fn power(&mut self) -> Result<F, String> {
        if self.eat("-") {
            return Ok(self.power()?.neg());
        }
        if self.eat("e") {
            let x = if self.eat("^") {
                self.power()?
            } else {
                F::constant(1)
            };
            return Ok(self.function(false, x));
        }
        let base = self.atom()?;
        if self.eat("^") {
            let exponent = self.power()?;
            if self.parameters.is_some() {
                // Integer powers here are ring operations, not exp(n ln(x)).
                let n = exponent
                    .num
                    .as_integer()
                    .filter(|_| exponent.den.as_integer() == Some(1.into()))
                    .and_then(|n| isize::try_from(n).ok())
                    .ok_or("expected an integer exponent")?;
                if n <= 0 {
                    self.program.push(Instruction::Nonzero(base.num.clone()));
                }
                return Ok(if n < 0 { base.inverse() } else { base }.power(n.unsigned_abs()));
            }
            let log = self.function(true, base);
            Ok(self.function(false, log.mul(&exponent)))
        } else {
            Ok(base)
        }
    }

    fn group(&mut self) -> Result<F, String> {
        self.expect("{")?;
        let a = self.sum()?;
        self.expect("}")?;
        Ok(a)
    }

    // A group delimits the argument: \ln e^2 and \ln(e)^2 differ.
    fn argument(&mut self) -> Result<F, String> {
        if self.rest.trim_start().starts_with(['(', '{']) {
            self.atom()
        } else {
            self.power()
        }
    }

    fn atom(&mut self) -> Result<F, String> {
        if self.eat("(") {
            let a = self.sum()?;
            self.expect(")")?;
            return Ok(a);
        }
        if self.rest.starts_with('{') {
            return self.group();
        }
        if self.eat("\\frac") {
            let a = self.group()?;
            let b = self.group()?;
            return Ok(self.divide(a, b));
        }
        if self.eat("\\sqrt") {
            let a = self.group()?;
            let log = self.function(true, a);
            return Ok(self.function(false, log.mul(&F::constant(2).inverse())));
        }
        if self.eat("\\exp") {
            let x = self.argument()?;
            return Ok(self.function(false, x));
        }
        if self.eat("\\ln") || self.eat("\\log") {
            let base = if self.eat("_") {
                Some(self.atom()?)
            } else {
                None
            };
            let x = self.argument()?;
            let log = self.function(true, x);
            return Ok(match base {
                Some(b) => {
                    let den = self.function(true, b);
                    self.divide(log, den)
                }
                None => log,
            });
        }
        if self.eat("e") {
            return Ok(self.function(false, F::constant(1)));
        }
        if let Some(parameters) = &mut self.parameters
            && let Some(name @ b'a'..=b'z') = self.rest.bytes().next()
        {
            self.rest = &self.rest[1..];
            if let Some(&(_, i)) = parameters.iter().find(|&&(c, _)| c == name) {
                return Ok(F::variable(i));
            }
            parameters.push((name, self.variables));
            self.variables += 1;
            return Ok(F::variable(self.variables - 1));
        }
        let n = self.rest.bytes().take_while(u8::is_ascii_digit).count();
        if n == 0 {
            return Err(format!("expected a constant before {:?}", self.rest));
        }
        let (digits, rest) = self.rest.split_at(n);
        self.rest = rest;
        Ok(F::constant(digits.parse::<BigInt>().unwrap()))
    }
}
