//! Exact equality of closed real expressions. `Solver::step` does no I/O.
mod algebra;
mod difference;
mod independence;
mod interval;
mod tex;
#[cfg(target_arch = "wasm32")]
mod wasm;

use algebra::{Fraction, Poly, Rule};
pub use independence::{Independence, independence};
use interval::Interval;
use tex::{Equation, Instruction};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Status {
    Searching,
    Equal,
    Different,
    Undefined,
    Found,
}

/// The i-th function application supplies a pair (x,y) with exp(x) = y.
/// Its output is variable i, and its input involves only earlier variables.
struct Pair {
    x: Fraction,
    y: Fraction,
    log: bool,
}

pub struct Solver {
    check: Check,
    difference: Option<difference::Difference>,
}

impl Solver {
    pub fn new(equation: &str) -> Result<Self, String> {
        Ok(Self {
            check: Check::new(equation)?,
            difference: None,
        })
    }

    pub fn round(&self) -> usize {
        self.check.round
    }

    /// Advance the current equality check. Work per step varies.
    pub fn step(&mut self) -> Status {
        match &mut self.difference {
            Some(search) => search.step(&mut self.check),
            None => self.check.step(),
        }
    }
}

struct Check {
    equation: Equation,
    status: Status,
    round: usize,
    pairs: Vec<Pair>,
    rules: Vec<Option<Rule>>,
    values: Vec<Interval>,
    coefficients: Vec<isize>,
    cofactor: Option<Poly>,
    target: Option<(Poly, Status)>,
}

impl Check {
    fn new(equation: &str) -> Result<Self, String> {
        Ok(Self {
            equation: tex::parse(equation)?,
            status: Status::Searching,
            round: 0,
            pairs: vec![],
            rules: vec![],
            values: vec![],
            coefficients: vec![],
            cofactor: None,
            target: None,
        })
    }

    fn step(&mut self) -> Status {
        if self.status == Status::Searching {
            if advance(&mut self.coefficients, self.round) {
                self.try_relation();
            } else {
                self.round += 1;
                self.values.clear();
                self.evaluate(0);
            }
        }
        self.status
    }

    fn evaluate(&mut self, start: usize) {
        let bits = 32 + self.round * 4;
        self.target = None;
        let mut complete = true;
        for op in &self.equation.program[start..] {
            match op {
                Instruction::Nonzero(p) => {
                    if !p.eval(&self.values, bits).excludes_zero() {
                        self.target = Some((p.clone(), Status::Undefined));
                        complete = false;
                        break;
                    }
                }
                Instruction::Function { log, arg } => {
                    let num = arg.num.eval(&self.values, bits);
                    let den = arg.den.eval(&self.values, bits);
                    let Some(input) = num.div(&den) else {
                        complete = false;
                        break;
                    };
                    let value = if *log {
                        if input.negative() {
                            self.status = Status::Undefined;
                            return;
                        }
                        if !input.excludes_zero() {
                            self.target = Some((arg.num.clone(), Status::Undefined));
                            complete = false;
                            break;
                        }
                        input.ln()
                    } else if let Some(value) = input.exp() {
                        value
                    } else {
                        complete = false;
                        break;
                    };
                    let i = self.values.len();
                    if i == self.pairs.len() {
                        let var = Fraction::variable(i);
                        let (x, y) = if *log {
                            (var, arg.clone())
                        } else {
                            (arg.clone(), var)
                        };
                        self.pairs.push(Pair { x, y, log: *log });
                        self.rules.push(None);
                    }
                    self.values.push(value);
                }
            }
        }
        if complete {
            let goal = &self.equation.goal;
            if goal.eval(&self.values, bits).excludes_zero() {
                self.status = Status::Different;
                return;
            }
            self.target = Some((goal.clone(), Status::Equal));
        }
        let n = self.values.len();
        self.coefficients = vec![0; n];
        let h = Poly::cofactor(self.round, n);
        self.cofactor = h.eval(&self.values, bits).excludes_zero().then_some(h);
        self.check_target();
    }

    fn zero(&self, p: &Poly) -> bool {
        let rules = &self.rules[..self.values.len()];
        p.clone().reduces_to_zero(rules)
            || (rules.iter().flatten().any(|r| r.degree > 1)
                && self
                    .cofactor
                    .as_ref()
                    .is_some_and(|h| p.mul(h).reduces_to_zero(rules)))
    }

    fn check_target(&mut self) {
        if let Some((p, result)) = &self.target
            && self.zero(p)
        {
            self.status = *result;
        }
    }

    fn try_relation(&mut self) {
        let k = &self.coefficients;
        let i = k.iter().rposition(|&a| a != 0).unwrap();
        if k[i] < 0
            || self.rules[i]
                .as_ref()
                .is_some_and(|rule| rule.degree <= k[i] as usize)
        {
            return;
        }
        // k[i] x_i = sum_{j<i} k[j] x_j  iff  y_i^k[i] = product y_j^k[j].
        // Prove the side involving only inputs, then record the other side.
        let mut sum = Fraction::constant(0);
        let mut product = Fraction::constant(1);
        for (&a, pair) in k[..i].iter().zip(&self.pairs) {
            if a == 0 {
                continue;
            }
            sum = sum.add(&pair.x.mul(&Fraction::constant(a)));
            let factor = if a < 0 {
                pair.y.clone().inverse()
            } else {
                pair.y.clone()
            };
            product = product.mul(&factor.power(a.unsigned_abs()));
        }
        let pair = &self.pairs[i];
        let degree = k[i] as usize;
        let d = Fraction::constant(degree);
        let (test, rule) = if pair.log {
            let power = pair.y.power(degree);
            (
                power.add(&product.neg()),
                Rule {
                    degree: 1,
                    value: sum.mul(&d.inverse()),
                },
            )
        } else {
            (
                pair.x.mul(&d).add(&sum.neg()),
                Rule {
                    degree,
                    value: product,
                },
            )
        };
        if self.zero(&test.num) {
            self.rules[i] = Some(rule);
            self.check_target();
        }
    }
}

/// Enumerate nonzero signed vectors of L1 norm at most `limit`, in place.
fn advance(k: &mut [isize], limit: usize) -> bool {
    let mut used: usize = k.iter().map(|a| a.unsigned_abs()).sum();
    for a in k.iter_mut().rev() {
        if *a > 0 {
            *a = -*a;
            return true;
        }
        if used < limit {
            *a = 1 - *a;
            return true;
        }
        used -= a.unsigned_abs();
        *a = 0;
    }
    false
}
