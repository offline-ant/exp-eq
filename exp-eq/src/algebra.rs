use crate::interval::Interval;
use num_bigint::BigInt as Z;
use std::collections::BTreeMap;

// A monomial is a sorted list of variable indices, with repetition.
#[derive(Clone, Debug, Default)]
pub struct Poly(pub BTreeMap<Vec<usize>, Z>);

impl Poly {
    fn term(&mut self, vars: Vec<usize>, coeff: Z) {
        let entry = self.0.entry(vars).or_default();
        *entry += coeff;
    }

    fn clean(mut self) -> Self {
        self.0.retain(|_, c| c != &Z::ZERO);
        self
    }

    pub fn integer(n: Z) -> Self {
        Self(BTreeMap::from([(vec![], n)])).clean()
    }

    fn add(mut self, rhs: &Self) -> Self {
        for (m, c) in &rhs.0 {
            self.term(m.clone(), c.clone());
        }
        self.clean()
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let mut result = Self::default();
        for (a, x) in &self.0 {
            for (b, y) in &rhs.0 {
                let mut m = [a.as_slice(), b].concat();
                m.sort_unstable();
                result.term(m, x * y);
            }
        }
        result.clean()
    }

    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    pub fn as_integer(&self) -> Option<Z> {
        match self.0.last_key_value() {
            None => Some(Z::ZERO),
            Some((m, n)) if m.is_empty() => Some(n.clone()),
            _ => None,
        }
    }

    pub fn sub(self, rhs: &Self) -> Self {
        self.add(&rhs.mul(&Self::integer((-1).into())))
    }

    pub fn derivative(&self, variable: usize) -> Self {
        let mut result = Self::default();
        for (m, c) in &self.0 {
            if let Ok(i) = m.binary_search(&variable) {
                let mut term = m.clone();
                term.remove(i);
                result.term(term, c * m.iter().filter(|&&v| v == variable).count());
            }
        }
        result
    }

    pub fn substitute(&self, values: &[Fraction]) -> Fraction {
        // A single denominator ∏ den_i^deg_i suffices for the whole sum.
        // Multiplying denominators across terms explodes on log identities.
        let mut degrees = vec![0; values.len()];
        for m in self.0.keys() {
            for group in m.chunk_by(|x, y| x == y) {
                let d = &mut degrees[group[0]];
                *d = (*d).max(group.len());
            }
        }
        let mut den = Self::integer(1.into());
        let mut factors = vec![];
        for (i, d) in degrees.into_iter().enumerate() {
            if d > 0 && values[i].den.as_integer() != Some(1.into()) {
                factors.push((i, d));
                for _ in 0..d {
                    den = den.mul(&values[i].den);
                }
            }
        }
        let mut num = Self::default();
        for (m, c) in &self.0 {
            let mut term = Self::integer(c.clone());
            for &i in m {
                term = term.mul(&values[i].num);
            }
            for &(i, d) in &factors {
                for _ in m.iter().filter(|&&j| i == j).count()..d {
                    term = term.mul(&values[i].den);
                }
            }
            num = num.add(&term);
        }
        Fraction { num, den }
    }

    pub fn eval(&self, values: &[Interval], bits: usize) -> Interval {
        let mut sum = Interval::integer(&Z::ZERO, bits);
        for (m, c) in &self.0 {
            let mut term = Interval::integer(c, bits);
            for &i in m {
                term = term.mul(&values[i]);
            }
            sum = sum.add(&term);
        }
        sum
    }

    /// Reduce from the newest variable down. Each pass substitutes X^d = A/B
    /// and clears B (known nonzero); A and B use only earlier variables.
    pub fn reduces_to_zero(self, rules: &[Option<Rule>]) -> bool {
        self.reduce(rules).is_zero()
    }

    pub fn reduce(mut self, rules: &[Option<Rule>]) -> Self {
        for (i, rule) in rules.iter().enumerate().rev() {
            let Some(Rule { degree, value }) = rule else {
                continue;
            };
            loop {
                let mut low = Self::default();
                let mut high = Self::default();
                for (mut m, c) in self.0 {
                    let start = m.partition_point(|&v| v < i);
                    if m.get(start + degree - 1) == Some(&i) {
                        m.drain(start..start + degree);
                        high.term(m, c);
                    } else {
                        low.term(m, c);
                    }
                }
                if high.0.is_empty() {
                    self = low;
                    break;
                }
                self = low.mul(&value.den).add(&high.mul(&value.num));
            }
        }
        self
    }

    /// Enumerate integer polynomials. Digits 0 and 1 end a monomial with
    /// sign + or -, other digits are variables. The final term is positive.
    pub fn cofactor(mut code: usize, variables: usize) -> Self {
        let base = variables + 2;
        let mut p = Self::default();
        let mut m = vec![];
        while code != 0 {
            let digit = code % base;
            code /= base;
            match digit {
                0 | 1 => {
                    m.sort_unstable();
                    p.term(
                        std::mem::take(&mut m),
                        if digit == 0 { 1.into() } else { (-1).into() },
                    );
                }
                _ => m.push(digit - 2),
            }
        }
        m.sort_unstable();
        p.term(m, 1.into());
        p.clean()
    }
}

#[derive(Clone, Debug)]
pub struct Fraction {
    pub num: Poly,
    pub den: Poly,
}

impl Fraction {
    pub fn constant(n: impl Into<Z>) -> Self {
        Self {
            num: Poly::integer(n.into()),
            den: Poly::integer(1.into()),
        }
    }

    pub fn variable(i: usize) -> Self {
        Self {
            num: Poly(BTreeMap::from([(vec![i], 1.into())])),
            den: Poly::integer(1.into()),
        }
    }

    pub fn substitute(&self, values: &[Self]) -> Self {
        self.num
            .substitute(values)
            .mul(&self.den.substitute(values).inverse())
    }

    pub fn inverse(self) -> Self {
        Self {
            num: self.den,
            den: self.num,
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        Self {
            num: self.num.mul(&rhs.den).add(&rhs.num.mul(&self.den)),
            den: self.den.mul(&rhs.den),
        }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        Self {
            num: self.num.mul(&rhs.num),
            den: self.den.mul(&rhs.den),
        }
    }

    pub fn power(&self, n: usize) -> Self {
        (0..n).fold(Self::constant(1), |p, _| p.mul(self))
    }

    pub fn neg(&self) -> Self {
        self.mul(&Self::constant(-1))
    }
}

#[derive(Debug)]
pub struct Rule {
    pub degree: usize,
    pub value: Fraction,
}
